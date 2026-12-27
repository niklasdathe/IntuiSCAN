#!/usr/bin/env python3
"""Draw the block and wiring diagram of the scanner's electronics (docs/electronics/wiring.svg + .png).
Drawing only; no numbers here are inputs to anything else."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

HERE = os.path.dirname(os.path.abspath(__file__))
plt.rcParams["svg.hashsalt"] = "wiring"          # same file for the same drawing
fig = plt.figure(figsize=(14, 8), dpi=120)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 140)
ax.set_ylim(0, 80)
ax.axis("off")


def area(x, y, w, h, title):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4", fc="#f7f7f7", ec="#999", lw=1.0, ls="--"))
    ax.text(x + 1, y + h - 1, title, ha="left", va="top", fontsize=9.5, color="#555", style="italic")


def box(x, y, w, h, title, lines, fc):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4", fc=fc, ec="#223", lw=1.0))
    ax.text(x + w / 2, y + h - 1, title, ha="center", va="top", fontsize=9.5, weight="bold")
    for i, t in enumerate(lines):
        ax.text(x + 1, y + h - 5.2 - i * 2.7, t, ha="left", va="top", fontsize=8)


def wire(points, label, at, ha="center", both=False):
    x, y = zip(*points)
    ax.plot(x, y, color="#333", lw=1.4, solid_capstyle="butt")
    ends = [(points[-2], points[-1])] + ([(points[1], points[0])] if both else [])
    for p, q in ends:
        ax.annotate("", xy=q, xytext=p, arrowprops=dict(arrowstyle="-|>", color="#333", lw=1.4, shrinkA=0, shrinkB=0))
    ax.text(*at, label, fontsize=8, color="#333", ha=ha, va="center")


ax.text(70, 77.5, "Electronics of the IntuiSCAN scanner (designed, nothing built yet)", ha="center", va="center",
        fontsize=13, weight="bold")

area(2, 32, 32, 41, "Receiver")
box(4, 50, 28, 18, "Sensor board", ["TCD1304DG, 3694 outputs", "clock drivers at 4 V", "output × 4.02 and × 1"], "#e8f1fb")
box(4, 34, 28, 11, "Temperature board", ["TMP117 on the optics plate"], "#e8fbf6")

area(2, 5, 32, 21, "Illuminator")
box(4, 7, 28, 13, "Green LED", ["SST-10-G, 527 nm, 1 mm²", "0.35 A, only while it flashes"], "#e9f7dc")

area(56, 5, 32, 68, "Box on the scanner post")
box(58, 7, 28, 61, "Carrier board", [
    "Black Pill, STM32F401:", "  clocks the sensor, 2 MHz", "  12-bit converter, 125 frames/s", "  flashes the LED",
    "  counts spindle and Z", "  copies both counts in the", "  middle of the flash", "  reads the thermometer",
    "", "LED driver:", "  linear current sink, 0.35 A", "", "Monitors:", "  LED current, 5 V supply", "",
    "Encoder inputs:", "  filter and 74LVC14A"], "#eef7e8")

area(108, 5, 30, 68, "Cabinet of the lathe")
box(110, 55, 26, 13, "Computer", ["intuiscan record", "→ raw-v1 capture"], "#ffffff")
box(110, 30, 26, 18, "Lathe board", ["Z: differential → 5 V", "spindle: buffered copy", "5 V supply, fused"], "#fde8e8")
box(110, 7, 26, 16, "Encoders", ["spindle: 600 lines + index", "Z servo drive: 5000 counts", "  per turn (1 µm) + index"], "#efe8fb")

wire([(32.4, 62), (57.6, 62)], "", (0, 0), both=True)
ax.text(45, 64.8, "clocks ICG, SH, φM", fontsize=8, color="#333", ha="center", va="center")
ax.text(45, 59.2, "pixels, analogue", fontsize=8, color="#333", ha="center", va="center")
ax.text(45, 50, "one cable, 14 cores", fontsize=8, color="#777", ha="center", va="center", style="italic")
wire([(32.4, 39), (57.6, 39)], "I²C, 100 kHz", (45, 41), both=True)
wire([(57.6, 13), (32.4, 13)], "LED current", (45, 15))
wire([(86.4, 62), (109.6, 62)], "USB: scan-stream-v1", (98, 64.8), both=True)
ax.text(98, 59.2, "5588 bytes a frame", fontsize=8, color="#333", ha="center", va="center")
wire([(109.6, 39), (86.4, 39)], "spindle A, B, Z", (98, 44.4))
ax.text(98, 41.5, "Z axis A, B, Z", fontsize=8, color="#333", ha="center", va="center")
ax.text(98, 36.5, "5 V", fontsize=8, color="#333", ha="center", va="center")
wire([(123, 23.4), (123, 29.6)], "", (0, 0))

fig.savefig(os.path.join(HERE, "wiring.svg"), metadata={"Date": None})
fig.savefig(os.path.join(HERE, "wiring.png"))
