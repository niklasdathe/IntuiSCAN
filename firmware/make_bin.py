"""Write the flat file that dfu-util loads from the built firmware: python3 firmware/make_bin.py [out.bin]"""
import os
import sys

from elftools.elf.elffile import ELFFile

HERE = os.path.dirname(os.path.abspath(__file__))
FLASH = 0x0800_0000


def image(elf):
    out = bytearray()
    for s in ELFFile(elf).iter_segments():
        if s["p_type"] == "PT_LOAD" and s["p_filesz"]:
            at = s["p_paddr"] - FLASH
            out.extend(b"\xff" * (at + s["p_filesz"] - len(out)))
            out[at:at + s["p_filesz"]] = s.data()
    return bytes(out)


if __name__ == "__main__":
    target = os.path.join(HERE, "target", "thumbv7em-none-eabi", "release", "intuiscan-firmware")
    out = sys.argv[1] if len(sys.argv) > 1 else target + ".bin"
    with open(target, "rb") as f:
        data = image(f)
    with open(out, "wb") as f:
        f.write(data)
    print(f"{out}: {len(data)} bytes")
