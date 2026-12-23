"""USB controller of the STM32F401 (OTG_FS as a device, ST RM0368 section 22) and the computer at the other end.

The computer enumerates a serial port as an operating system does (USB 2.0 chapter 9, CDC PSTN subclass 1.2) and then reads
without a pause. A full-speed bulk transaction of 64 bytes takes 1/19 ms (USB 2.0 table 5-9, unverified); after a NAK it asks
again 5 us later (assumed; real host controllers differ).
"""
from __future__ import annotations

from .mcu import MS

PACKET_TIME, NAK_TIME = MS // 19, 5 * 84


class UsbHost:
    def __init__(self, enumerate=True):
        self.r, self.m = {0x03C: 0x1100}, None
        self.ints, self.rx, self.rx_data, self.tx = 0, [], [], {k: [] for k in range(4)}
        self.enumerate = enumerate
        self.connected = self.configured = False
        self.steps, self.wait_in = [], None
        self.descriptors = {}
        self.received = bytearray()
        self.arrivals = []                     # (time, bytes so far)
        self.bulk_in = self.bulk_out = None
        self.out = []
        self.reading = True
        self.bulk_busy = False

    # ---- registers (section 22.16)
    def irq(self):
        return bool(self.r.get(0x008, 0) & 1 and self.gintsts() & self.r.get(0x018, 0))

    def gintsts(self):
        v = self.ints | (1 << 4 if self.rx else 0)
        for n in range(4):
            if self.r.get(0x908 + 0x20 * n, 0) & self.r.get(0x810, 0) and self.r.get(0x81C, 0) >> n & 1:
                v |= 1 << 18
        return v

    def read(self, off):
        if 0x1000 <= off < 0x5000:
            return self.rx_data.pop(0) if self.rx_data else 0
        if off == 0x010:
            return 1 << 31
        if off == 0x014:
            return self.gintsts()
        if off in (0x01C, 0x020):
            if not self.rx:
                return 0
            v, data = self.rx[0]
            if off == 0x020:
                self.rx.pop(0)
                self.rx_data = [int.from_bytes(data[i:i + 4].ljust(4, b"\0"), "little") for i in range(0, len(data), 4)]
                self.m.at(self.m.now, self.next_out)
            return v
        if 0x918 <= off < 0x980 and off & 0x1F == 0x18:
            n = (off - 0x918) // 0x20
            return self.depth(n) - len(self.tx[n])
        return self.r.get(off, 0)

    def depth(self, n):
        return self.r.get(0x028 if n == 0 else 0x100 + 4 * n, 0) >> 16

    def write(self, off, v):
        if 0x1000 <= off < 0x5000:
            n = off // 0x1000 - 1
            self.tx[n].append(v)
            assert len(self.tx[n]) <= self.depth(n), "transmit FIFO overrun"
            self.ready(n)
        elif off == 0x010:
            if v & 1 << 5:
                for n in (self.tx if v >> 6 & 31 == 16 else [v >> 6 & 31]):
                    self.tx[n] = []
        elif off == 0x014:
            self.ints &= ~v
        elif off == 0x804:
            self.r[off] = v
            if not v & 2 and not self.connected and self.r.get(0x038, 0) >> 16 & 1:
                self.connected = True
                if self.enumerate:
                    self.m.at(self.m.now + MS, self.bus_reset)
        elif 0x900 <= off < 0x980 and off & 0x1F == 8:
            self.r[off] = self.r.get(off, 0) & ~v
        elif 0x900 <= off < 0x980 and off & 0x1F == 0:
            n = (off - 0x900) // 0x20
            if v & 1 << 30:
                v &= ~(1 << 31 | 1 << 30)
            self.r[off] = v & ~(1 << 26 | 1 << 27)
            if v & 1 << 21 and n == 0:
                raise AssertionError(f"request refused: {self.steps[0][0].hex() if self.steps else ''}")
            self.ready(n)
        else:
            self.r[off] = v

    # ---- device to computer
    def packet(self, n):
        """The packet that waits in IN endpoint n, or None."""
        base = 0x900 + 0x20 * n
        if not self.r.get(base, 0) >> 31 & 1:
            return None
        size = self.r.get(base + 0x10, 0) & 0x7FFFF
        if len(self.tx[n]) * 4 < size:
            return None
        return b"".join(w.to_bytes(4, "little") for w in self.tx[n][:(size + 3) // 4])[:size]

    def taken(self, n):
        base = 0x900 + 0x20 * n
        size = self.r.get(base + 0x10, 0) & 0x7FFFF
        self.tx[n] = self.tx[n][(size + 3) // 4:]
        self.r[base] &= ~(1 << 31)
        self.r[base + 0x10] = 0
        self.r[base + 8] = self.r.get(base + 8, 0) | 1

    def ready(self, n):
        if n == 0 and self.packet(0) is not None:
            self.m.at(self.m.now + 20 * 84, self.control_in)
        if n == self.bulk_in and not self.bulk_busy and self.reading and self.packet(n) is not None:
            self.bulk_busy = True
            # The computer asked without success until now; its next try comes within one NAK time.
            self.m.at(self.m.now + NAK_TIME, self.bulk)

    def bulk(self):
        p = self.packet(self.bulk_in) if self.reading else None
        self.bulk_busy = p is not None
        if p is None:
            return

        def done():
            self.received += p
            self.arrivals.append((self.m.now, len(self.received)))
            self.taken(self.bulk_in)
            self.m.at(self.m.now + NAK_TIME, self.bulk)      # first try after a packet: at once, then every NAK time
        self.m.at(self.m.now + PACKET_TIME, done)

    def resume(self):
        self.reading = True
        self.ready(self.bulk_in)

    # ---- computer to device
    def push(self, ep, status, data=b""):
        self.rx.append((status << 17 | len(data) << 4 | ep, data))

    def send(self, data):
        """Bulk OUT."""
        self.out += [data[i:i + 64] for i in range(0, len(data), 64)]
        self.m.at(self.m.now + PACKET_TIME, self.next_out)

    def next_out(self):
        if self.out and not self.rx and self.configured:
            self.push(self.bulk_out, 2, self.out.pop(0))
            self.push(self.bulk_out, 3)

    def bus_reset(self):
        self.ints |= 1 << 12

        def speed():
            self.r[0x808] = 3 << 1
            self.ints |= 1 << 13
            self.m.at(self.m.now + MS, self.start_enumeration)
        self.m.at(self.m.now + 10 * MS, speed)

    def start_enumeration(self):
        get = lambda kind, n: bytes([0x80, 6, 0, kind, 0, 0, n & 255, n >> 8])
        self.steps = [(get(1, 18), b"", "device"), (bytes([0, 5, 7, 0, 0, 0, 0, 0]), b"", None), (get(2, 9), b"", "short"),
                      (get(2, 255), b"", "config"), (bytes([0x80, 6, 2, 3, 9, 4, 255, 0]), b"", "product"),
                      (bytes([0, 9, 1, 0, 0, 0, 0, 0]), b"", None),
                      (bytes([0x21, 0x20, 0, 0, 0, 0, 7, 0]), (115200).to_bytes(4, "little") + b"\0\0\x08", None)]
        self.open_port()

    def open_port(self, on=True):
        """The operating system raises DTR when a program opens the port."""
        self.steps.append((bytes([0x21, 0x22, 3 if on else 0, 0, 0, 0, 0, 0]), b"", "dtr" if on else None))
        if len(self.steps) == 1 or self.wait_in is None:
            self.setup()

    def setup(self):
        s, out, _ = self.steps[0]
        self.wait_in = bytearray()
        self.push(0, 6, s)
        self.push(0, 4)
        if out:
            self.m.at(self.m.now + MS // 10, lambda: (self.push(0, 2, out), self.push(0, 3)))

    def control_in(self):
        p = self.packet(0)
        if p is None or self.wait_in is None:
            return
        s, _, name = self.steps[0]
        self.taken(0)
        self.wait_in += p
        want = int.from_bytes(s[6:8], "little")
        if s[0] & 0x80 and len(p) == 8 and len(self.wait_in) < want:
            return                                            # more follows (endpoint 0 takes 8 bytes)
        if s[0] & 0x80:                                       # status stage
            self.push(0, 2)
            self.push(0, 3)
        self.finish(name, bytes(self.wait_in))

    def finish(self, name, data):
        if name in ("device", "config", "product"):
            self.descriptors[name] = data
        if name == "config":
            i = 0
            while i < len(data):
                if data[i + 1] == 5 and data[i + 3] & 3 == 2:   # bulk endpoint
                    if data[i + 2] & 0x80:
                        self.bulk_in = data[i + 2] & 15
                    else:
                        self.bulk_out = data[i + 2]
                i += data[i]
        if name == "dtr":
            self.configured = True
        self.steps.pop(0)
        self.wait_in = None
        if self.steps:
            self.m.at(self.m.now + MS // 5, self.setup)
