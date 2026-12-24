"""Bring-up test of the sensor board (docs/bench/sensor-board.md, issue #135): its limits, its figure, and the
check of the first dark frames.

    python3 electronics/sensor_board/bringup.py check CAPTURE_DIR     read a raw-v1 capture of kind dark
    python3 electronics/sensor_board/bringup.py figure                redraw the picture of the test points

Limits come from design.py and from Toshiba's TCD1304DG datasheet (rev. 1.5, 2026-05-20; pages in the comments).
Nothing here has been measured.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import design as D  # noqa: E402

V_LSB = 3.3 / 4096                  # 12 bits over the 3.3 V of the Black Pill
CLK_LOW = 0.44                      # V, highest low level of the CCD's clock inputs, p. 5
CLK_HIGH_BELOW_VDD = 0.5            # V, the high level may be this much below VDD, p. 5
OS_DARK = (1.5, 3.5)                # V, output level in the dark, p. 3
DARK_SIGNAL_MAX = 5e-3              # V, largest dark signal of a pixel at 10 ms, p. 3
SHIELDED, ACTIVE = slice(16, 28), slice(32, 3680)       # elements, p. 1
PIXELS = 3694
V_DARK_OUT = 0.3                    # V, dark level that RV1 sets on J1 pin 8
NOISE_MAX = 3e-3                    # V rms at the CCD: upper end of params/tls2.yaml dark_noise_mV_rms, assumed


def divider(low, v=None):
    """Level of the test divider: 1 kohm from the 4 V supply to the output pin of the empty socket, low to ground."""
    return (D.v_ccd() if v is None else v) * low / (1e3 + low)


def check(frames, unity=False):
    """[(what, value, limit, unit, passed)] for dark frames (N, 3694) in counts. unity: J1 pin 7 instead of 8."""
    f = np.asarray(frames, float)
    gain = 1.0 if unity else D.gain()
    n = f.shape[1] if f.ndim == 2 else 0
    out = [("values per frame", n, f"{PIXELS}", "", n == PIXELS)]
    if n != PIXELS:
        return out
    if len(f) < 50:
        raise SystemExit(f"{len(f)} frames: record at least 50")
    mean, a = f.mean(0), f[:, ACTIVE]
    level = float(np.median(mean[SHIELDED])) * V_LSB
    lo, hi = OS_DARK if unity else (V_DARK_OUT - 0.1, V_DARK_OUT + 0.1)
    out.append(("dark level", level, f"{lo:.1f} to {hi:.1f}", "V", lo <= level <= hi))
    noise = float(np.median(a.std(0, ddof=1))) * V_LSB / gain
    out.append(("noise of a pixel, at the CCD", noise * 1e3, f"0.05 to {NOISE_MAX * 1e3:.1f}", "mV rms", 5e-5 <= noise <= NOISE_MAX))
    d = (mean[ACTIVE] - np.median(mean[SHIELDED])) * V_LSB / gain * (-1 if unity else 1)
    worst = float(d[np.argmax(np.abs(d))])
    out.append(("pixel farthest from the shielded ones", worst * 1e3, f"within {DARK_SIGNAL_MAX * 1e3:.0f}", "mV",
                abs(worst) <= DARK_SIGNAL_MAX))
    clip = float(np.mean((f <= 0) | (f >= 4095)))
    out.append(("values at the end of the range", clip * 100, "0", "%", clip == 0))
    return out


def load(path):
    with open(os.path.join(path, "meta.json"), encoding="utf8") as f:
        m = json.load(f)
    if m.get("kind") != "dark":
        raise SystemExit(f"{path}: kind {m.get('kind', 'measure')!r}, this check needs a dark capture")
    raw = np.fromfile(os.path.join(path, "frames.u16"), "<u2")
    if raw.size == 0 or raw.size % m["pixels"]:
        raise SystemExit(f"{path}: frames.u16 does not hold whole frames")
    return raw.reshape(-1, m["pixels"]), m["polarity"] == "inverted", m.get("source")


def figure(path):
    """The front of the board without the CCD, with the numbered test points of the procedure."""
    sys.path.insert(0, os.path.join(HERE, "..", ".."))
    from sim.e2e.figstyle import C, TEXT2, plt
    size = {"U2": (6.4, 5.0), "U3": (2.8, 2.9), "U4": (6.2, 5.0), "J1": (4.2, 13.5), "RV1": (4.5, 4.8), "D1": (2.6, 2.9),
            "D2": (2.6, 2.9), "JP1": (4.0, 1.6)}
    fig, ax = plt.subplots(figsize=(8.6, 7.6))
    ax.add_patch(plt.Rectangle((-D.BOARD_W / 2, -D.BOARD_H / 2), D.BOARD_W, D.BOARD_H, fc="#f4f6f5", ec=TEXT2))
    for r, p in D.PARTS.items():
        if r == "U1":
            continue
        w, h = size.get(r, (2.4, 1.3))
        x, z = p["at"][:2]
        ax.add_patch(plt.Rectangle((x - w / 2, z - h / 2), w, h, fc="#ffffff", ec="#b0b0b0", lw=0.8))
        if r in size:
            ax.text(x, z, r, ha="center", va="center", fontsize=8, color=TEXT2)
    for x, z in D.HOLES:
        ax.add_patch(plt.Circle((x, z), D.HOLE_D / 2, fc="white", ec=TEXT2))
    used = {1: "4 V supply", 3: "ICG", 4: "φM", 5: "SH", 21: "OS", 22: "GND"}
    for n in range(1, 23):
        x, z = D.ccd_pin(n)
        ax.plot(x, z, "o", ms=8, mfc=C[0] if n in used else "white", mec=C[0], mew=1)
        ax.text(x + (1.0 if n <= 11 else -1.0), z, str(n), ha="left" if n <= 11 else "right", va="center", fontsize=7)

    def note(xy, y, right, text, color):
        ax.annotate(text, xy, (17 if right else -17, y), ha="left" if right else "right", va="center", fontsize=8.5,
                    color="#191919", arrowprops=dict(arrowstyle="-", color=color, lw=1.1))
    dv = D.v_ccd() - CLK_HIGH_BELOW_VDD
    note(D.ccd_pin(1), 20, False, "B1  socket pin 1\n3.90 to 4.15 V", C[1])
    note(D.ccd_pin(3), 9.5, False, f"B3  socket pins 3, 4, 5\nJ1 pins open: {dv:.2f} V or more\nat 3.3 V: {CLK_LOW} V or less", C[1])
    note(D.PARTS["JP1"]["at"][:2], 2.0, False, "JP1  as delivered: inverting", TEXT2)
    note((-11, -2), -6, False, "J1  pin 7: OS,  pin 8: OS × 4", C[1])
    note(D.ccd_pin(21), 20, True, "B2, B4  socket pin 21 (OS)\nB2: test voltage in\nB4: 1.5 to 3.5 V in the dark", C[1])
    note(D.PARTS["RV1"]["at"][:2], -4.7, True, "RV1  sets J1 pin 8\nto 0.30 V in the dark", C[1])
    note(D.PARTS["D1"]["at"][:2], -13, True, "B1  D1 pin 1, or C10\n2.97 to 3.03 V", C[1])
    ax.set(xlim=(-34, 36), ylim=(-26.5, 27.5), aspect="equal")
    ax.axis("off")
    ax.set_title("sensor board from the front, CCD not fitted: where to measure")
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def main(argv):
    if argv[:1] == ["figure"]:
        figure(os.path.join(HERE, "..", "..", "docs", "figures", "electronics", "sensor_board_test_points.png"))
        return 0
    if len(argv) != 2 or argv[0] != "check":
        print(__doc__)
        return 2
    frames, unity, source = load(argv[1])
    if source != "sensor":
        print("not a measurement: the capture is simulated or does not say")
    rows = check(frames, unity)
    for what, v, limit, unit, ok in rows:
        print(f"{'pass' if ok else 'FAIL'}  {what}: {v:.4g} {unit}  (limit: {limit} {unit})".replace(" )", ")"))
    return 0 if all(r[-1] for r in rows) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
