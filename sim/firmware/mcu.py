"""STM32F401 with everything around it that the scanner's firmware talks to, so that the real firmware file can run in CI.

The processor is Unicorn's Cortex-M4 (GPL-2.0, used as a test tool only, never shipped). The peripherals are our own models,
written from ST RM0368 rev. 4 (section numbers in the classes), not from the firmware. What the models assume is therefore
also what this test cannot find: see "What the simulation cannot show" in docs/electronics/firmware.md.

Time is counted in ticks of the 84 MHz clock. An instruction is taken as 1.3 ticks (assumed), so processor load and USB rate
are estimates; everything the timers do is exact.
"""
from __future__ import annotations

import heapq
import itertools

from elftools.elf.elffile import ELFFile
from unicorn import UC_ARCH_ARM, UC_HOOK_CODE, UC_MODE_MCLASS, UC_MODE_THUMB, Uc
from unicorn import arm_const as A

MHZ = 84
MS = 84_000
CPI = 1.3
SLICE = 150                    # most instructions between two looks at the interrupts
STOP = 0x1FFE_0000             # return address of interrupt handlers
OPEN, HIGH, LOW = None, 1, 0
IRQ = {"DMA2_STREAM0": 56, "TIM2": 28, "OTG_FS": 67}
SYSTICK = -1


class Reset(Exception):
    """The firmware asked for a restart, or the watchdog did."""


class Regs:
    """Register block that remembers what was written; subclasses add behaviour."""

    def __init__(self, m):
        self.m, self.r = m, {}

    def read(self, off):
        return self.r.get(off, 0)

    def write(self, off, v):
        self.r[off] = v


class Rcc(Regs):
    """Section 6: oscillators and PLL are ready at once."""

    def read(self, off):
        v = self.r.get(off, 0x83 if off == 0 else 0)
        if off == 0x00:
            for on in (0, 16, 24, 26):
                v = v & ~(2 << on) | (v >> on & 1) << (on + 1)
        if off == 0x08:
            v = v & ~0xC | (v & 3) << 2
        return v

    def clocks(self):
        """(SYSCLK, USB clock, APB1, APB2) in MHz with a 25 MHz crystal."""
        p, cfg = self.r[0x04], self.r[0x08]
        assert cfg & 3 == 2 and p >> 22 & 1, "not running from PLL and crystal"
        vco = 25 / (p & 63) * (p >> 6 & 511)
        s = vco / (2 * ((p >> 16 & 3) + 1))
        div = lambda x: 1 if x < 4 else 2 << (x - 4)
        return s, vco / (p >> 24 & 15), s / div(cfg >> 10 & 7), s / div(cfg >> 13 & 7)


class Gpio(Regs):
    """Section 8. Pins read what the outside world drives, then the pull resistors, then low."""

    def __init__(self, m, port):
        super().__init__(m)
        self.port = port
        # Reset values as printed in section 8.4. The manual's value for port A's modes looks like a misprint (the debug pins
        # must start as alternate functions), so the firmware must not rely on it.
        self.r.update({"A": {0: 0x0C00_0000, 0x0C: 0x6400_0000}, "B": {0: 0x280, 0x0C: 0x100}}.get(port, {}))
        self.outside = {}              # pin -> function returning 1, 0 or None (open)

    def mode(self, n):
        return self.r.get(0, 0) >> 2 * n & 3

    def af(self, n):
        return self.r.get(0x20 + 4 * (n // 8), 0) >> 4 * (n % 8) & 15

    def drives(self, n):
        """Level the chip drives as a plain output, None when it lets go."""
        if self.mode(n) != 1:
            return OPEN
        v = self.r.get(0x14, 0) >> n & 1
        return OPEN if v and self.r.get(0x04, 0) >> n & 1 else v

    def level(self, n):
        own, ext = self.drives(n), self.outside.get(n, lambda: OPEN)()
        for v in (own, ext):
            if v == LOW:
                return LOW
        if own == HIGH or ext == HIGH:
            return HIGH
        return int(self.r.get(0x0C, 0) >> 2 * n & 3 == 1)

    def read(self, off):
        if off == 0x10:
            return sum(self.level(n) << n for n in range(16))
        return super().read(off)

    def write(self, off, v):
        if off == 0x18:
            self.r[0x14] = self.r.get(0x14, 0) & ~(v >> 16) | v & 0xFFFF
        else:
            self.r[off] = v
        if off in (0x00, 0x14, 0x18):
            self.m.pins_changed(self.port)


CR1, CR2, SMCR, DIER, SR, EGR, CCMR1, CCMR2, CCER, CNT, PSC, ARR = range(0, 0x30, 4)
CCR = {1: 0x34, 2: 0x38, 3: 0x3C, 4: 0x40}


class FrameTimer(Regs):
    """TIM2 as used here (section 13): counts up, outputs in forced, toggle and PWM mode 2, DMA requests and interrupt on
    compare matches, trigger output from an OCxREF signal, start by a trigger (slave mode 6)."""

    def __init__(self, m):
        super().__init__(m)
        self.ref = {c: 0 for c in CCR}
        self.t0 = None                 # time at which CNT was 0
        self.run = 0

    def cnt(self):
        return self.r.get(CNT, 0) if self.t0 is None else (self.m.now - self.t0) % (self.r[ARR] + 1)

    def read(self, off):
        return self.cnt() if off == CNT else super().read(off)

    def write(self, off, v):
        if off == SR:
            self.r[SR] = self.r.get(SR, 0) & v
            return
        if off == CR1 and not v & 1 and self.t0 is not None:
            self.r[CNT], self.t0 = self.cnt(), None
            self.run += 1
        assert not (off == CR1 and v & 1), "TIM2 is started by TIM3"
        if off == SMCR and (v ^ self.r.get(SMCR, 0)) & 0x70:
            assert self.r.get(SMCR, 0) & 7 == 0, "TS changed while SMS is not 0"
        self.r[off] = v
        self.outputs()
        if self.t0 is not None and off in (CCR[1], CCR[2], CCR[3], CCR[4], ARR):
            self.plan()

    def trigger(self, source):
        s = self.r.get(SMCR, 0)
        if s & 7 == 6 and {0: "TIM1", 2: "TIM3", 3: "TIM4"}.get(s >> 4 & 7) == source and self.t0 is None:
            self.t0 = self.m.now - self.r.get(CNT, 0)
            self.r[CR1] = self.r.get(CR1, 0) | 1
            self.plan()

    def mode(self, c):
        return self.r.get(CCMR1 if c < 3 else CCMR2, 0) >> (4 if c % 2 else 12) & 7

    def outputs(self, match=()):
        for c in CCR:
            old, mode = self.ref[c], self.mode(c)
            if mode == 4:
                self.ref[c] = 0
            elif mode == 3:
                self.ref[c] ^= int(c in match)
            elif mode == 7:
                self.ref[c] = int(self.cnt() >= self.r.get(CCR[c], 0))
            en = self.r.get(CCER, 0) >> 4 * (c - 1)
            self.m.wire(f"TIM2_CH{c}", self.ref[c] ^ (en >> 1 & 1) if en & 1 else OPEN)
            if c == (self.r.get(CR2, 0) >> 4 & 7) - 3 and self.ref[c] > old:
                self.m.midpoint()

    def plan(self):
        self.run += 1
        run, n, top = self.run, self.cnt(), self.r[ARR] + 1
        nxt = min([x for x in (self.r.get(CCR[c], 0) for c in CCR) if n < x < top] + [top])
        self.m.at(self.m.now + nxt - n, lambda: self.step(run))

    def step(self, run):
        if run != self.run:
            return
        n = self.cnt()
        match = [c for c in CCR if self.r.get(CCR[c], 0) == n]
        self.outputs(match)
        for c in match:
            self.r[SR] = self.r.get(SR, 0) | 1 << c
            if self.r.get(DIER, 0) >> 8 + c & 1:
                # DMA answers a few clocks later (assumed 20 ticks).
                self.m.at(self.m.now + 20, lambda c=c: self.m.dma1.request(f"TIM2_CH{c}"))
        self.plan()

    def irq(self):
        return self.r.get(SR, 0) & self.r.get(DIER, 0) & 0xFF


class ClockTimer(Regs):
    """TIM3 and TIM5: plain periodic counters. TIM3's enable is its trigger output (section 13.3.15)."""

    def __init__(self, m, name):
        super().__init__(m)
        self.name, self.t0, self.run = name, None, 0

    def start(self):
        self.t0 = self.m.now - self.r.get(CNT, 0)
        self.run += 1
        if self.name == "TIM5":
            assert self.r[CCMR1] >> 4 & 7 == 7 and self.r[CCER] & 1
            self.tick(self.run, self.m.now + (self.r[CCR[1]] - self.r.get(CNT, 0)) % (self.r[ARR] + 1))

    def tick(self, run, t):
        def go():
            if run == self.run:
                self.m.adc.regular_trigger("TIM5_CH1")
                self.tick(run, t + self.r[ARR] + 1)
        self.m.at(t, go)

    def trigger(self, source):
        s = self.r.get(SMCR, 0)
        if s & 7 == 6 and {0: "TIM2", 1: "TIM3", 2: "TIM4"}.get(s >> 4 & 7) == source and self.t0 is None:
            self.start()

    def write(self, off, v):
        old = self.r.get(CR1, 0)
        self.r[off] = v
        if off == CR1:
            if v & 1 and self.t0 is None:
                self.start()
                if self.r.get(CR2, 0) >> 4 & 7 == 1:
                    for t in (self.m.tim2, self.m.tim5):
                        t.trigger(self.name)
            elif not v & 1 and (old & 1 or self.t0 is not None):
                self.t0 = None
                self.run += 1

    def level(self, t):
        """Pin of CH1, PWM mode 1."""
        assert self.r[CCMR1] >> 4 & 7 == 6 and self.r[CCER] & 1
        ref = (t - self.t0) % (self.r[ARR] + 1) < self.r[CCR[1]]
        return int(ref) ^ (self.r[CCER] >> 1 & 1)


class Encoder(Regs):
    """TIM1 and TIM4 as encoder counters (sections 12.3.16, 13.3.12). CH3 copies the count at the index, CH4 on the internal
    trigger: needs CC4S = 11, a trigger chosen in TS, and CC4E."""

    def __init__(self, m, axis):
        super().__init__(m)
        self.axis, self.base = axis, 0

    def count(self, t=None):
        on = self.r.get(CR1, 0) & 1 and self.r.get(SMCR, 0) & 7 == 3 and self.r.get(CCMR1, 0) & 0x0303 == 0x0101
        return self.axis.position(self.m.now if t is None else t) - self.base & 0xFFFF if on else 0

    def read(self, off):
        if off == CNT:
            return self.count()
        if off == CCR[3]:
            self.r[SR] = self.r.get(SR, 0) & ~8
        return super().read(off)

    def write(self, off, v):
        if off == SMCR and (v ^ self.r.get(SMCR, 0)) & 0x70:
            assert self.r.get(SMCR, 0) & 7 == 0, "TS changed while SMS is not 0"
        if off == CR1 and v & 1 and not self.r.get(CR1, 0) & 1:
            self.base = self.axis.position(self.m.now)
        self.r[off] = self.r.get(SR, 0) & v if off == SR else v

    def capture(self, c):
        if not self.r.get(CCER, 0) >> 4 * (c - 1) & 1:
            return
        sel = self.r.get(CCMR2, 0) >> (0 if c == 3 else 8) & 3
        if sel == {3: 1, 4: 3}[c] and (c == 3 or self.r.get(SMCR, 0) >> 4 & 7 == 1):
            self.r[CCR[c]] = self.count()
            self.r[SR] = self.r.get(SR, 0) | 1 << c


class Axis:
    """Something with an encoder that moves at constant speed. While its drive is `off` (from, to: ticks), the lines stand
    still: neither counts nor index pulses."""

    def __init__(self, start=0, counts_per_s=0.0, index_every=0):
        self.start, self.v, self.every = start, counts_per_s / (MHZ * 1e6), index_every
        self.off = (float("inf"), float("inf"))

    def position(self, t):
        """Where the counts say it is."""
        a, b = self.off
        return int((self.start + self.v * (t - max(0, min(t, b) - a))) // 1)

    def plan(self, m, tim, k=None):
        """Index pulses at multiples of `index_every`; only for positive speeds."""
        if not self.every or self.v <= 0:
            return
        k = -(-self.start // self.every) if k is None else k
        t = -int(-(k * self.every - self.start) / self.v // 1)

        def go():
            if not self.off[0] <= t < self.off[1]:
                tim.capture(3)
            self.plan(m, tim, k + 1)
        m.at(t, go)


SMP = (3, 15, 28, 56, 84, 112, 144, 480)


class Adc(Regs):
    """Section 11. One conversion at a time: a regular trigger during a regular conversion is lost, one during an injected
    conversion waits; an injected trigger stops a regular conversion, which starts again afterwards."""

    def __init__(self, m):
        super().__init__(m)
        self.busy, self.waiting, self.run, self.lost = None, False, 0, 0

    def write(self, off, v):
        if off == 0:
            v &= self.r.get(0, 0)
        if off == 0x08 and not v & 1:
            self.busy, self.waiting, self.run = None, False, self.run + 1
        self.r[off] = v

    def read(self, off):
        if off == 0x4C:
            self.r[0] = self.r.get(0, 0) & ~2
        return super().read(off)

    def begin(self, kind):
        self.run += 1
        self.busy, run = kind, self.run
        ch = self.r.get(0x34, 0) & 31 if kind == "regular" else self.r.get(0x38, 0) >> 15 & 31
        assert ch < 10 and self.r.get(0x2C, 0) == 0 and self.r.get(0x38, 0) >> 20 & 3 == 0
        cyc = {0: 2, 1: 4, 2: 6, 3: 8}[self.m.adc_common.read(4) >> 16 & 3]
        assert MHZ / cyc <= 36, "converter clock too fast (F401 datasheet)"
        a = self.m.now + 2 * cyc                                      # trigger latency, 2 to 3 converter clocks
        b = a + SMP[self.r.get(0x10, 0) >> 3 * ch & 7] * cyc
        self.m.at(b + 12 * cyc, lambda: self.finish(run, kind, ch, a, b))

    def finish(self, run, kind, ch, a, b):
        if run != self.run:
            return
        v = self.m.world.voltage_code(ch, a, b)
        self.busy = None
        if kind == "injected":
            self.r[0x3C] = v
            self.r[0] = self.r.get(0, 0) | 4
        else:
            if self.r.get(0, 0) & 2 and self.r[0x08] >> 8 & 1:
                self.r[0] |= 1 << 5                                   # overrun: DMA requests end
            self.r[0x4C] = v
            self.r[0] = self.r.get(0, 0) | 2
            if self.r[0x08] >> 8 & 1 and not self.r[0] >> 5 & 1:
                self.m.dma2.request("ADC1")
        if self.waiting:
            self.waiting = False
            self.begin("regular")

    def regular_trigger(self, source):
        cr2 = self.r.get(0x08, 0)
        if not cr2 & 1 or cr2 >> 28 & 3 != 1 or cr2 >> 24 & 15 != {"TIM5_CH1": 0b1010}[source]:
            return
        if self.busy == "injected":
            self.lost += self.waiting
            self.waiting = True
        elif self.busy:
            self.lost += 1
        else:
            self.begin("regular")

    def injected_trigger(self, source):
        cr2 = self.r.get(0x08, 0)
        if not cr2 & 1 or cr2 >> 20 & 3 != 1 or cr2 >> 16 & 15 != {"TIM2_TRGO": 0b0011}[source]:
            return
        self.waiting = self.busy == "regular"
        self.begin("injected")


class Dma(Regs):
    """Section 9: direct mode, circular and double buffer. `table` is the request mapping (tables 28 and 29)."""

    def __init__(self, m, table):
        super().__init__(m)
        self.table, self.left, self.size = table, {}, {}
        self.isr = 0

    def bit(self, s):
        return (0, 6, 16, 22)[s % 4] + 32 * (s // 4)

    def read(self, off):
        if off in (0, 4):
            return self.isr >> 8 * off & 0xFFFFFFFF
        s, o = divmod(off - 0x10, 0x18)
        return self.left.get(s, 0) if o == 4 else super().read(off)

    def write(self, off, v):
        if off in (8, 12):
            self.isr &= ~(v << 8 * (off - 8))
            return
        s, o = divmod(off - 0x10, 0x18)
        old = self.r.get(off, 0)
        if o == 0 and v & 1 and not old & 1:
            self.size[s] = self.left[s]
        if o == 0 and v & 1 and old & 1:
            assert v | 1 == old, "stream changed while enabled"
        if o == 4:
            self.left[s] = v & 0xFFFF
        self.r[off] = v

    def request(self, source):
        for s, ch in self.table[source]:
            base = 0x10 + 0x18 * s
            cr = self.r.get(base, 0)
            if not cr & 1 or cr >> 25 & 7 != ch:
                continue
            width = 1 << (cr >> 13 & 3)
            mem = self.r[base + (0x10 if cr >> 19 & 1 else 0x0C)] + width * (self.size[s] - self.left[s])
            par = self.r[base + 8]
            if cr >> 6 & 3 == 0:
                self.m.uc.mem_write(mem, (self.m.bus_read(par) & (1 << 8 * width) - 1).to_bytes(width, "little"))
            else:
                self.m.bus_write(par, int.from_bytes(self.m.uc.mem_read(mem, width), "little"))
            self.left[s] -= 1
            if self.left[s] == 0:
                self.isr |= 0x20 << self.bit(s)
                assert cr >> 8 & 1, "only circular streams are used"
                self.left[s] = self.size[s]
                if cr >> 18 & 1:
                    self.r[base] = cr ^ 1 << 19
            return

    def irq(self, s):
        return self.isr >> self.bit(s) + 5 & 1 and self.r.get(0x10 + 0x18 * s, 0) >> 4 & 1


class Scs(Regs):
    """NVIC, SysTick and system control block (ARMv7-M architecture manual, chapter B3)."""

    def __init__(self, m):
        super().__init__(m)
        self.enabled, self.pending, self.tick_run = set(), set(), 0

    @staticmethod
    def bits(off, base, v):
        return {8 * (off - base) + k for k in range(32) if v >> k & 1}

    def write(self, off, v):
        if 0x100 <= off < 0x120:
            self.enabled |= self.bits(off, 0x100, v)
        elif 0x180 <= off < 0x1A0:
            self.enabled -= self.bits(off, 0x180, v)
        elif 0x200 <= off < 0x220:
            self.pending |= self.bits(off, 0x200, v)
            self.m.pended = True                  # must be answered at once: the firmware relies on it
            self.m.uc.emu_stop()
        elif 0x280 <= off < 0x2A0:
            self.pending -= self.bits(off, 0x280, v)
        elif off == 0xD0C and v >> 16 == 0x5FA and v & 4:
            self.m.fault = Reset("requested")
            self.m.uc.emu_stop()
        else:
            self.r[off] = v
            if off == 0x10:
                self.tick_run += 1
                if v & 3 == 3:
                    self.tick(self.tick_run)

    def tick(self, run):
        def go():
            if run == self.tick_run:
                self.pending.add(SYSTICK)
                self.tick(run)
        self.m.at(self.m.now + self.r[0x14] + 1, go)

    def priority(self, n):
        off = 0xD23 if n == SYSTICK else 0x400 + n
        return self.r.get(off & ~3, 0) >> 8 * (off & 3) & 0xFF if off & ~3 in self.r else self.r.get(off, 0)


class Watchdog(Regs):
    """Section 15: must be fed within (RLR + 1) x prescaler / 32 kHz."""

    def __init__(self, m):
        super().__init__(m)
        self.fed = None

    def write(self, off, v):
        self.r[off] = v
        if off == 0 and v == 0xCCCC or off == 0 and v == 0xAAAA and self.fed is not None:
            self.fed = self.m.now

    def check(self):
        if self.fed is not None:
            limit = (self.r.get(8, 0xFFF) + 1) * (4 << self.r.get(4, 0)) / 32_000 * 1000 * MS
            if self.m.now - self.fed > limit:
                raise Reset("watchdog")


class Machine:
    def __init__(self, elf, world, usb, ram=None):
        self.now, self.fault, self.asleep, self.pended = 0, None, False, False
        self.heap, self.seq = [], itertools.count()
        self.busy_ticks = 0
        self.stack = []                 # priorities of the running handlers
        self.world = world
        uc = self.uc = Uc(UC_ARCH_ARM, UC_MODE_THUMB | UC_MODE_MCLASS)
        uc.ctl_set_cpu_model(A.UC_CPU_ARM_CORTEX_M4)
        uc.mem_map(0x0800_0000, 256 * 1024)
        uc.mem_map(0x2000_0000, 64 * 1024)
        uc.mem_map(STOP, 0x1000)
        uc.mem_write(STOP, b"\x00\xbf" * 16)
        # What was in the memory before a start is unknown.
        # `ram`: what an earlier machine left, for a restart without power loss.
        uc.mem_write(0x2000_0000, ram or b"\xA5" * 65536)
        # System memory with ST's bootloader (AN2606): its stack and its entry, which only waits.
        uc.mem_map(0x1FFF_0000, 0x1000)
        uc.mem_write(0x1FFF_0000, (0x2000_2000).to_bytes(4, "little") + (0x1FFF_0101).to_bytes(4, "little"))
        uc.mem_write(0x1FFF_0100, b"\xfe\xe7")          # b .
        with open(elf, "rb") as f:
            e = ELFFile(f)
            for s in e.iter_segments():
                if s["p_type"] == "PT_LOAD" and s["p_filesz"]:
                    uc.mem_write(s["p_paddr"], s.data())
            text = e.get_section_by_name(".text")
            code, base = text.data(), text["sh_addr"]
            self.symbols = {s.name: s["st_value"] for s in e.get_section_by_name(".symtab").iter_symbols()}
        for i in range(0, len(code) - 1, 2):
            if code[i:i + 2] == b"\x30\xbf":
                uc.hook_add(UC_HOOK_CODE, self._wfi, begin=base + i, end=base + i)

        self.rcc, self.iwdg, self.scs = Rcc(self), Watchdog(self), Scs(self)
        self.gpio = {p: Gpio(self, p) for p in "ABC"}
        self.tim2, self.tim3, self.tim5 = FrameTimer(self), ClockTimer(self, "TIM3"), ClockTimer(self, "TIM5")
        self.tim1, self.tim4 = Encoder(self, world.spindle), Encoder(self, world.z)
        self.adc, self.adc_common = Adc(self), Regs(self)
        self.dma1 = Dma(self, {"TIM2_CH3": [(1, 3)], "TIM2_CH4": [(6, 3), (7, 3)]})
        self.dma2 = Dma(self, {"ADC1": [(0, 0), (4, 0)]})
        self.usb = usb
        usb.m = self
        blocks = {0x4000_0000: self.tim2, 0x4000_0400: self.tim3, 0x4000_0800: self.tim4, 0x4000_0C00: self.tim5,
                  0x4000_3000: self.iwdg, 0x4001_0000: self.tim1, 0x4001_2000: self.adc, 0x4001_2300: self.adc_common,
                  0x4002_0000: self.gpio["A"], 0x4002_0400: self.gpio["B"], 0x4002_0800: self.gpio["C"],
                  0x4002_3800: self.rcc, 0x4002_6000: self.dma1, 0x4002_6400: self.dma2, 0xE000_E000: self.scs,
                  0x4000_7000: Regs(self), 0x4002_3C00: Regs(self), 0x4001_3800: Regs(self)}
        self.blocks = blocks
        uc.mmio_map(0x4000_0000, 0x8_0000, self._mmio(0x4000_0000), None, self._mmio_w(0x4000_0000), None)
        uc.mmio_map(0x4200_0000, 0x100_0000, self._bitband_r, None, self._bitband_w, None)
        uc.mmio_map(0x5000_0000, 0x4_0000, lambda u, o, s, d: usb.read(o), None, lambda u, o, s, v, d: usb.write(o, v), None)
        uc.mmio_map(0xE000_E000, 0x1000, self._mmio(0xE000_E000), None, self._mmio_w(0xE000_E000), None)
        world.attach(self)
        sp, pc = (int.from_bytes(uc.mem_read(0x0800_0000 + k, 4), "little") for k in (0, 4))
        uc.reg_write(A.UC_ARM_REG_SP, sp)
        self.pc = pc

    def ram(self):
        return bytes(self.uc.mem_read(0x2000_0000, 65536))

    # ---- buses
    def block(self, addr):
        if addr >= 0xE000_E000:
            return self.scs, addr - 0xE000_E000
        for size in (0x400, 0x100):
            b = self.blocks.get(addr & ~(size - 1))
            if b is not None and not (size == 0x400 and addr & ~0xFF in self.blocks):
                return b, addr & (size - 1)
        raise KeyError(f"no model for {addr:#x}")

    def bus_read(self, addr):
        b, off = self.block(addr)
        return b.read(off) & 0xFFFFFFFF

    def bus_write(self, addr, v):
        b, off = self.block(addr)
        b.write(off, v)

    def _guard(self, f, *a):
        try:
            return f(*a)
        except Exception as e:                    # an exception must not cross Unicorn's C code
            self.fault = self.fault or e
            self.uc.emu_stop()
            return 0

    def _mmio(self, base):
        return lambda u, off, size, d: self._guard(self.bus_read, base + off)

    def _mmio_w(self, base):
        return lambda u, off, size, v, d: self._guard(self.bus_write, base + off, v)

    def _bitband_r(self, u, off, size, d):
        return self._guard(self.bus_read, 0x4000_0000 + (off >> 5 & ~3)) >> (off >> 2 & 31) & 1

    def _bitband_w(self, u, off, size, v, d):
        a, k = 0x4000_0000 + (off >> 5 & ~3), off >> 2 & 31
        self._guard(self.bus_write, a, self._guard(self.bus_read, a) & ~(1 << k) | (v & 1) << k)

    # ---- signals between the blocks
    def at(self, t, f):
        heapq.heappush(self.heap, (t, next(self.seq), f))

    def midpoint(self):
        """TIM2's trigger output rises."""
        self.tim1.capture(4)
        self.tim4.capture(4)
        self.adc.injected_trigger("TIM2_TRGO")
        self.world.midpoint(self.now)

    def wire(self, signal, level):
        self.world.wire(signal, level, self.now)

    def pins_changed(self, port):
        self.world.pins_changed(port)

    # ---- processor
    def _wfi(self, u, addr, size, d):
        self.asleep = True
        u.emu_stop()

    def _next_irq(self):
        lines = {IRQ["TIM2"]: self.tim2.irq(), IRQ["DMA2_STREAM0"]: self.dma2.irq(0), IRQ["OTG_FS"]: self.usb.irq()}
        ready = {n for n, on in lines.items() if on} | self.scs.pending
        ready = {n for n in ready if n in self.scs.enabled or n == SYSTICK}
        return min(((self.scs.priority(n), n) for n in ready), default=None)

    def _enter(self, prio, n):
        uc = self.uc
        self.scs.pending.discard(n)
        regs = [A.UC_ARM_REG_R0, A.UC_ARM_REG_R1, A.UC_ARM_REG_R2, A.UC_ARM_REG_R3, A.UC_ARM_REG_R12, A.UC_ARM_REG_LR,
                A.UC_ARM_REG_XPSR, A.UC_ARM_REG_SP]
        self.stack.append((prio, [(r, uc.reg_read(r)) for r in regs], self.pc))
        uc.reg_write(A.UC_ARM_REG_SP, (uc.reg_read(A.UC_ARM_REG_SP) - 32) & ~7)
        uc.reg_write(A.UC_ARM_REG_LR, STOP | 1)
        self.pc = int.from_bytes(uc.mem_read(0x0800_0000 + 4 * (n + 16), 4), "little")
        self.now += 12

    def _leave(self):
        _, regs, self.pc = self.stack.pop()
        for r, v in regs:
            self.uc.reg_write(r, v)
        self.now += 12

    def run(self, ms=None, until=None):
        """Go on for `ms` milliseconds or until `until()` is true (checked at least once per millisecond)."""
        end = self.now + int((ms if ms is not None else 10_000) * MS)
        check = self.now
        while self.now < end:
            if until and self.now >= check:
                if until():
                    return
                check = self.now + MS // 10
            while self.heap and self.heap[0][0] <= self.now:
                t, _, f = heapq.heappop(self.heap)
                late, self.now = self.now, t               # the event sees its own time
                f()
                self.now = late
            if self.fault:
                raise self.fault
            self.iwdg.check()
            irq = self._next_irq()
            # WFI wakes for a pending interrupt even when PRIMASK holds it back.
            if irq and not (self.stack and irq[0] >= self.stack[-1][0]):
                self.asleep = False
                if not self.uc.reg_read(A.UC_ARM_REG_PRIMASK) & 1:
                    self._enter(*irq)
            nxt = min(self.heap[0][0] if self.heap else end, end)
            if self.asleep:
                self.now = max(nxt, self.now + 1)
                continue
            n = max(1, min(SLICE, int((nxt - self.now) / CPI)))
            self.uc.emu_start(self.pc | 1, STOP, count=n)
            self.pc = self.uc.reg_read(A.UC_ARM_REG_PC)
            ticks = max(1, int(n * CPI))
            self.now += ticks
            self.busy_ticks += ticks
            if self.asleep:
                self.pc += 2 if self.uc.mem_read(self.pc, 2) == b"\x30\xbf" else 0
            if self.pended:
                # Unicorn stops in front of the store it has just done: step over it.
                self.pended = False
                self.pc += 4 if self.uc.mem_read(self.pc, 2)[1] >> 3 in (0b11101, 0b11110, 0b11111) else 2
            if self.pc & ~1 == STOP:
                self._leave()
        if until:
            raise TimeoutError("nothing happened")
