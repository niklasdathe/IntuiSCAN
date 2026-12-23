"""Picture of one frame on the simulated bench: python3 -m sim.firmware.figure -> docs/figures/electronics/firmware_frame.png"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt                       # noqa: E402

from .bench import LED, ROOT, START, Bench            # noqa: E402
from .mcu import Axis                                 # noqa: E402
from .world import World                              # noqa: E402

INK, MUTED, GRID, SURFACE = "#191919", "#666666", "#e4e4e4", "#ffffff"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
PERIOD = 4000 * 168


def steps(log, name, t0, t1, start):
    x, y, v = [t0], [start], start
    for t, n, level in log:
        if n == name and t <= t1:
            if t > t0:
                x += [t, t]
                y += [v, level]
            else:
                y[0] = level
            v = level
    return x + [t1], y + [v]


def main():
    edges = lambda f: 900 + 700 * (f - 1)
    w = World(spindle=Axis(700, 60_000, 2400), z=Axis(0, 20_000), edge=edges)
    b = Bench(w).boot()
    b.send(START, LED, 4000, 1, 200)
    b.m.run(55)
    frames = b.frames()[:3]
    plt.rcParams.update({"font.size": 10, "axes.edgecolor": GRID, "text.color": INK, "axes.labelcolor": MUTED,
                         "xtick.color": MUTED, "ytick.color": MUTED, "font.family": "DejaVu Sans"})
    fig = plt.figure(figsize=(11, 7.4), facecolor=SURFACE)
    g = fig.add_gridspec(2, 2, height_ratios=[1, 1.15], hspace=0.5, wspace=0.12, left=0.13, right=0.97, top=0.86, bottom=0.08)
    fig.text(0.02, 0.965, "The scanner's firmware on a simulated controller", size=14, weight="bold")
    fig.text(0.02, 0.93, "Simulated, not measured: the real firmware file runs, the chip, line sensor and encoders around it are models.",
             color=MUTED)
    t0 = next(t for t, n, v in w.log if n == "icg" and not v and t > w.flash_mid[0]) - 840      # frame start
    rows = [("LED", "led", 1), ("sensor SH", "sh", 0), ("sensor ICG", "icg", 1)]
    for col, (a, e, unit, title) in enumerate([(t0 - 0.02 * PERIOD, t0 + 1.02 * PERIOD, 84e3, "One frame, 8 ms"),
                                               (t0 - 250 * 84, t0 + 30 * 84, 84, "Around the flash")]):
        ax = fig.add_subplot(g[0, col], facecolor=SURFACE)
        for k, (label, name, _) in enumerate(rows):
            y0 = 2.6 - 1.3 * k
            x, y = steps(w.log, name, a, e, 1 if name == "icg" else 0)
            ax.plot([(v - t0) / unit for v in x], [y0 + 0.8 * v for v in y], color=BLUE, lw=2, solid_joinstyle="miter")
            if col == 0:
                ax.text(-0.02, y0 + 0.4, label, transform=ax.get_yaxis_transform(), ha="right", va="center")
        ax.set(ylim=(-0.3, 4.5), yticks=[], xlabel="ms" if col == 0 else "µs from the end of the flash", xlim=((a - t0) / unit, (e - t0) / unit))
        ax.set_title(title, loc="left", size=11)
        ax.spines[["left", "right", "top"]].set_visible(False)
        if col == 0:
            r = 1447 / 84e3
            ax.annotate("", (r + 7.388, 3.95), (r, 3.95), arrowprops=dict(arrowstyle="<->", color=MUTED))
            ax.text(3.7, 4.1, "3694 pixels are read, LED off", ha="center", color=MUTED)
        else:
            ax.axvline(-100, color=MUTED, lw=1, ymax=0.9)
            ax.text(-105, 4.02, "spindle, Z and LED current\nlatched at the middle", ha="right", va="center", color=MUTED, size=9)
            ax.set_ylim(-0.3, 4.5)
    ax = fig.add_subplot(g[1, :], facecolor=SURFACE)
    for p, c in zip(frames, (BLUE, ORANGE, AQUA)):
        ax.plot(range(3694), p["pixels"], color=c, lw=2, label=f"frame {p['frame']}")
        end = 32 + edges(1 + p["frame"])
        angle = f"{(p['spindle'] - p['index']) % 2400 * 360 / 2400:.1f}°" if p["flags"] & 1 else "no index yet"
        ax.text(end - 20, 2790, f"frame {p['frame']}: angle {angle}\nZ {p['z'] / 1000:.3f} mm\nLED {p['led'] * 3300 / 4096 / 5.99:.0f} mA, "
                f"{p['temp'] / 128:.1f} °C", ha="right", va="bottom", size=9)
    ax.set(xlim=(0, 3694), ylim=(0, 3650), xlabel="pixel", ylabel="converter code")
    ax.set_title("Three frames as they arrive over USB, each with its own angle, Z, LED current and temperature", loc="left", size=11)
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.spines[["left", "right", "top"]].set_visible(False)
    ax.legend(frameon=False, loc="lower right", bbox_to_anchor=(1, 0.12))
    out = os.path.join(ROOT, "docs", "figures", "electronics", "firmware_frame.png")
    fig.savefig(out, dpi=160, facecolor=SURFACE)
    print(out)


if __name__ == "__main__":
    main()
