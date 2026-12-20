#!/usr/bin/env python3
"""Draw the TLS-1 electronics block / wiring diagram (docs/electronics/wiring.svg + .png).
Drawing only; no numbers here are inputs to anything else."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

HERE = os.path.dirname(os.path.abspath(__file__))
fig, ax = plt.subplots(figsize=(14, 8.4), dpi=120)
ax.set_xlim(0, 140); ax.set_ylim(0, 84); ax.axis("off")

def box(x, y, w, h, title, lines, fc):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4", fc=fc, ec="#223", lw=1.0))
    ax.text(x + w / 2, y + h - 2.2, title, ha="center", va="top", fontsize=9.5, weight="bold")
    for i, t in enumerate(lines):
        ax.text(x + 1.2, y + h - 6.0 - i * 2.5, t, ha="left", va="top", fontsize=7.4)

def wire(p, q, label="", color="#333", style="-", lx=None, ly=None, ha="center"):
    ax.annotate("", xy=q, xytext=p, arrowprops=dict(arrowstyle="->", color=color, lw=1.2, ls=style))
    if label:
        mx = (p[0] + q[0]) / 2 if lx is None else lx
        my = (p[1] + q[1]) / 2 + 1.0 if ly is None else ly
        ax.text(mx, my, label, fontsize=6.8, color=color, ha=ha)

box(2, 52, 30, 28, "TCD1304DG + buffer", ["Rossel breakout (BSD) or own", "OS -> emitter follower -> ADC",
    "fM, SH, ICG via 74HC04 (4 V)", "VDD = VAD = 4.0-5 V", "PD 25 mW typ / 75 mW max", "3694 elements, 8 um pitch"], "#e8f1fb")
box(44, 52, 32, 28, "CCD MCU: STM32F401", ["WeAct 'black pill', Rossel FW", "fM = 2.0 MHz, pixel = fM/4",
    "12-bit internal ADC + DMA", "SH = ICG period (t_int = frame)", "USB-FS CDC -> host", "frame = 3694 x u16"], "#eef7e8")
box(88, 52, 32, 28, "Sync MCU: Pico 2 (RP2350)", ["inputs: ICG, SH (3.3 V side)", "PIO quadrature: spindle, Z",
    "strobe window -> LED driver", "latch theta, Z at strobe mid", "I2C: 3x TMP117", "USB CDC -> host (aux rows)"], "#fbf3e3")
box(122, 30, 16, 50, "Host PC", ["Rust runtime", "merges frames", "+ aux by", "frame counter", "-> raw-v1", "(frames.u16,", " aux.csv)"], "#f0f0f0")
box(88, 14, 32, 26, "LED driver (linear CC sink)", ["op-amp + logic MOSFET +", "1 ohm sense, I_set 350 mA", "EN/strobe in, rise ~us (pred.)",
    "supply 5-12 V (not USB bus)", "LED: SST-10-G 527 nm, 1 mm2"], "#fde8e8")
box(44, 14, 32, 26, "Machine signals (proposals)", ["spindle: E6B2-CWZ6C 600 P/R", "  NPN OC, A/B/Z, 5-24 V",
    "Z: Sino KA300 1 um TTL A/B/Z", "  (or RS422 -> receiver IC)", "level shift / opto to 3.3 V"], "#efe8fb")
box(2, 14, 30, 26, "Sensors / heat", ["TMP117 x2 on L1, L2 mounts", "TMP117 x1 ambient / head", "optional: PI heater film +",
    "MOSFET, PWM from Pico", "(closed loop on lens temp)"], "#e8fbf6")
box(2, 1, 118, 9, "Power", ["USB 5 V: CCD MCU + CCD (<0.5 W) and Pico; separate 12 V 2 A adapter: LED driver, heaters, encoder, scale (5 V buck)"], "#ffffff")

wire((44, 72), (32, 72), "fM, SH, ICG")
wire((32, 62), (44, 62), "OS (analog)")
wire((76, 70), (88, 70), "ICG, SH (tap)")
wire((72, 52), (122, 44), "USB: frames (7.4 Mbit/s at 125 Hz, u16)", lx=100, ly=44.5)
wire((120, 74), (122, 74), "")
ax.text(121.5, 76.0, "USB: aux", fontsize=6.8, ha="center")
wire((104, 52), (104, 40), "STROBE / EN", lx=105, ly=46, ha="left")
wire((76, 30), (88, 56), "A/B/Z x2", lx=80, ly=44)
wire((32, 27), (88, 64), "I2C", lx=60, ly=48.5)
ax.text(70, 82.5, "IntuiSCAN TLS-1 electronics, functional bench / lathe prototype (proposal; nothing built yet)",
        ha="center", fontsize=11, weight="bold")
fig.savefig(os.path.join(HERE, "wiring.svg"))
fig.savefig(os.path.join(HERE, "wiring.png"))
