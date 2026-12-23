"""The firmware on its simulated bench: start it, talk to it, take its packets apart, or give it a serial port."""
from __future__ import annotations

import os
import struct
import zlib

from .mcu import MS, Machine, Reset
from .usb_host import UsbHost
from .world import World

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
ELF = os.environ.get("INTUISCAN_FIRMWARE",
                     os.path.join(ROOT, "firmware", "target", "thumbv7em-none-eabi", "release", "intuiscan-firmware"))
STOP, START, LINK_TEST, BOOTLOADER = range(4)
LED, UNITY = 1, 2


def command(op, flags=0, buffer=0, buffers=0, exposure_us=0, frames=0):
    """docs/formats/scan-stream-v1.md, written a second time here so that both sides are not the same code."""
    b = b"ISCC" + struct.pack("<BBHHHII", op, flags, buffer, buffers, 0, exposure_us, frames)
    return b + struct.pack("<I", zlib.crc32(b))


def packets(data):
    """Every packet as a dictionary; the stream must hold nothing else (the last packet may be cut)."""
    out, i = [], 0
    while i + 8 <= len(data):
        assert data[i:i + 4] == b"ISC1", f"no packet at byte {i}"
        kind, flags, body = struct.unpack_from("<BBH", data, i + 4)
        end = i + 8 + body
        if end + 4 > len(data):
            break
        assert zlib.crc32(data[i:end]) == struct.unpack_from("<I", data, end)[0], f"checksum at byte {i}"
        if kind == 1:
            names = "frame z spindle index z_index led v5 temp dropped count".split()
            p = dict(zip(names, struct.unpack_from("<IiiiiHHhHH", data, i + 8)), flags=flags)
            b = data[i + 40:i + 40 + p["count"] * 3 // 2]
            p["pixels"] = [v for k in range(0, len(b), 3) for v in (b[k] | (b[k + 1] & 15) << 8, b[k + 1] >> 4 | b[k + 2] << 4)]
        else:
            names = "version error running major minor patch buffer buffers".split()
            p = dict(zip(names, struct.unpack_from("<6BHH", data, i + 8)))
            p["exposure_us"], p["dropped"] = struct.unpack_from("<II", data, i + 20)
        out.append(p)
        i = end + 4
    return out


class Bench:
    def __init__(self, world=None, ram=None, enumerate=True):
        self.world, self.usb = world or World(), UsbHost(enumerate)
        self.m = Machine(ELF, self.world, self.usb, ram)

    def boot(self):
        self.m.run(100, until=lambda: self.usb.configured)
        self.m.run(1)
        return self

    def send(self, *a, **k):
        self.usb.send(command(*a, **k))

    def packets(self):
        return packets(bytes(self.usb.received))

    def frames(self):
        return [p for p in self.packets() if "frame" in p]

    def serve(self, master, stop):
        """Connect the simulated USB port to a pseudo-terminal until `stop()`."""
        os.set_blocking(master, False)
        sent = 0
        while not stop():
            self.m.run(0.5)
            try:
                data = os.read(master, 4096)
                if data:
                    self.usb.send(data)
            except (BlockingIOError, OSError):        # nothing there, or nobody has the port open
                pass
            while sent < len(self.usb.received):
                try:
                    sent += os.write(master, self.usb.received[sent:sent + 4096])
                except BlockingIOError:
                    break
            # A full pipe stops the computer's reads, as a slow program would.
            self.usb.reading = len(self.usb.received) - sent < 65536
            if self.usb.reading:
                self.usb.resume()


__all__ = ["Bench", "World", "Reset", "MS", "command", "packets"]
