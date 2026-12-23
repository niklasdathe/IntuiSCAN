"""What the controller's pins are connected to on the carrier board: line sensor, LED, encoders, thermometer, computer.

Line sensor: a behavioural model of the TCD1304DG with the timing rules of Toshiba's datasheet, rev. 1.3 of 2019-01-08
(charts on pages 6 and 7, requirements t1 to t4 on page 8). It keeps a list of everything that breaks a rule.
"""
from __future__ import annotations

from .mcu import HIGH, LOW, MHZ, OPEN, Axis

ELEMENTS, DUMMY, ACTIVE = 3694, 32, 3648
FM = 42                                      # ticks of one φM period at 2 MHz
DARK, PER_US, FULL = 300, 12.0, 4095         # converter codes of the amplified output: dark, light per µs of flash (assumed)
LED_CODE = round(0.3497 * 5.99 / 3.3 * 4096)  # carrier-board.md: 0.350 A, 5.99 V/A
V5_CODE = round(2.5 / 3.3 * 4096)


def ns(ticks):
    return ticks * 1000 / MHZ


class Tmp117:
    """I²C slave at 0x48 with one register (TI SNOSD82D), bit by bit."""

    def __init__(self, value):
        self.value, self.scl, self.sda, self.pull = value, 1, 1, OPEN
        self.state, self.bits, self.reads, self.out = "idle", [], 0, []

    def lines(self, scl, sda):
        if scl and self.scl and sda != self.sda:
            self.state, self.bits, self.pull = ("address", [], OPEN) if not sda else ("idle", [], OPEN)
        elif scl and not self.scl:
            self.bits.append(sda)
        elif not scl and self.scl and self.state != "idle":
            self.fall()
        self.scl, self.sda = scl, sda

    def fall(self):
        """SCL fell: `bits` holds what was on the line at the rising edges so far, the ninth is the acknowledge."""
        n = len(self.bits)
        if self.state == "read":
            if n == 9:
                acked = self.bits[8] == 0
                self.bits = []
                self.out = self.out[8:] if acked else []
                n = 0
            self.pull = OPEN if n == 8 or not self.out else (LOW if not self.out[n] else OPEN)
            return
        if n == 8:
            v = int("".join(map(str, self.bits)), 2)
            if self.state == "address":
                ok = v >> 1 == 0x48
                self.next = "read" if v & 1 else "write"
            else:
                ok, self.next = v == 0, "write"                  # register pointer 0
            self.pull = LOW if ok else OPEN
            if not ok:
                self.state = "idle"
        elif n == 9:
            self.state, self.bits, self.pull = self.next, [], OPEN
            if self.state == "read":
                self.reads += 1
                self.out = [self.value >> k & 1 for k in range(15, -1, -1)]
                self.pull = LOW if not self.out[0] else OPEN


class World:
    """`bare`: only the module on a USB cable, nothing on its pins."""

    def __init__(self, bare=False, spindle=None, z=None, temperature=22.125, edge=lambda flash: 2000, vbus=True, noise=None):
        self.bare = bare
        self.spindle, self.z = spindle or Axis(), z or Axis()
        self.thermometer = None if bare else Tmp117(round(temperature * 128) & 0xFFFF)
        self.edge, self.vbus = edge, vbus
        self.broken = []                 # rules that were broken
        self.log = []                    # (time, signal, level) at the sensor and the LED
        self.icg, self.sh, self.led = 1, 0, 0
        self.t = dict.fromkeys(("icg_fall", "icg_rise", "sh_rise", "sh_fall", "led_on"))
        self.light = 0.0                 # µs of flash since the last SH pulse
        self.flashes = 0
        self.charge = (0.0, 0)           # light and flash number in the shift register
        self.caught = (0.0, 0)
        self.midpoints = []              # (time, spindle, z) at every trigger from TIM2
        self.flash_mid = []              # true middle of every flash
        self.icg_seen = False

    def attach(self, m):
        self.m = m
        a, b = m.gpio["A"], m.gpio["B"]
        if self.bare:
            return
        b.outside[10] = lambda: b.drives(10) if b.drives(10) is not OPEN else HIGH       # 4.7 kΩ to 3.3 V
        b.outside[3] = lambda: LOW if self.thermometer.pull == LOW else HIGH
        b.outside[12] = lambda: HIGH if self.vbus else LOW                              # divider on the carrier board
        self.spindle.plan(m, m.tim1)
        self.z.plan(m, m.tim4)
        del a

    def pins_changed(self, port):
        if port == "B" and self.thermometer:
            b = self.m.gpio["B"]
            self.thermometer.lines(b.level(10), b.level(3))

    def midpoint(self, t):
        self.midpoints.append((t, self.spindle.position(t) - self.m.tim1.base, self.z.position(t) - self.m.tim4.base))

    def rule(self, ok, text):
        if not ok:
            self.broken.append(f"{text} at {self.m.now / 84e3:.4f} ms")

    def reading(self, t):
        rise = self.t["icg_rise"]
        return self.icg and rise is not None and t < rise + ELEMENTS * 4 * FM

    def wire(self, signal, level, t):
        """Pin levels of TIM2. The sensor board inverts ICG, SH and φM; LED_OFF is active low for light."""
        name = {"TIM2_CH1": "led", "TIM2_CH3": "icg", "TIM2_CH4": "sh"}.get(signal)
        pin = {"TIM2_CH1": 15, "TIM2_CH3": 2, "TIM2_CH4": 3}.get(signal)
        if name is None or level is OPEN:
            return
        a = self.m.gpio["A"]
        if a.mode(pin) != 2 or a.af(pin) != 1:
            return
        v = 1 - level
        if v == getattr(self, name):
            return
        setattr(self, name, v)
        self.log.append((t, name, v))
        T = self.t
        if name == "led":
            self.rule(not self.reading(t), "LED switched during readout")
            if v:
                T["led_on"] = t
                self.flashes += 1
            else:
                self.light += (t - T["led_on"]) / MHZ
                self.flash_mid.append((t + T["led_on"]) / 2)
        elif name == "icg":
            T["icg_fall" if not v else "icg_rise"] = t
            if v:
                self.rule(self.caught is not None and T["sh_fall"] and T["sh_fall"] > T["icg_fall"], "ICG pulse without SH pulse")
                self.rule(ns(t - (T["sh_fall"] or 0)) >= 1000, "ICG rose less than 1 us after SH fell")
                self.rule(1 - self.m.tim3.level(t) == 1, "clock low while ICG rose")
                self.charge = self.caught
        elif v:
            T["sh_rise"] = t
            self.rule(not self.icg and 100 <= ns(t - T["icg_fall"]) <= 1000, "SH rose outside 100..1000 ns after ICG fell")
            self.rule(not self.led, "SH pulse while the LED is on")
        else:
            T["sh_fall"] = t
            self.rule(ns(t - T["sh_rise"]) >= 1000, "SH pulse shorter than 1 us")
            self.caught = (self.light, self.flashes)
            self.light = 0.0

    def element(self, n):
        """Code of element n of the line in the shift register."""
        light, flash = self.charge
        lit = DUMMY <= n < DUMMY + ACTIVE and n - DUMMY < self.edge(flash - 1)
        return min(FULL, round(DARK + n % 7 + (PER_US * light if lit else 0)))

    def voltage_code(self, ch, a, b):
        """Converter result for channel `ch`, sampled from a to b."""
        if self.bare:
            return 2048
        if ch == 8:
            return LED_CODE if self.led else 30
        if ch == 9:
            return V5_CODE
        if not self.reading(b) or self.t["icg_rise"] > a:
            return DARK
        n, start = divmod(b - self.t["icg_rise"], 4 * FM)
        # The amplifier needs most of the element to settle: sampling must end in its last fifth
        # (sensor-board.md: up to 2 us at 300 pF, 1.5 us at 150 pF).
        self.rule(start >= 0.8 * 4 * FM and (a - self.t["icg_rise"]) // (4 * FM) == n, "sampled outside the settled part of an element")
        v = self.element(n)
        return v if ch == 0 else FULL - v // 4
