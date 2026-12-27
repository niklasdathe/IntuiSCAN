"""Which spindle speeds let a hexagon read as round (issue #153).  Calculated, no scan.

Edges of a 17 mm hexagon in a scan at 125 frames/s and one turn per 0.1 mm go through the
Rust CLI (`intuiscan profile`), once per spindle speed.  The silhouette of a regular hexagon
with corners at R is R cos(phi), phi from the nearest corner (closed form).

    cargo build --release -p intuiscan-cli && python3 -m sim.e2e.study_angles
"""
from __future__ import annotations

import json
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from .figstyle import C, REPO, TEXT2, plt

CLI = REPO / "target" / "release" / "intuiscan"
FPS, DZ, AF = 125.0, 0.1, 17.0
COARSE = 64                     # flags::COARSE_ANGLES
FIG = REPO / "docs" / "figures" / "profile" / "same_angles.png"


def radius(t, corner=np.radians(15)):
    phi = (t - corner + np.pi / 6) % (np.pi / 3) - np.pi / 6
    return 0.5 * AF / np.cos(np.pi / 6) * np.cos(phi)


def profile(rpm, tmp, n=600):
    at = np.arange(n) * rpm / 60 / FPS          # turns
    t = 2 * np.pi * at
    x = radius(t)
    rows = [f"{i},0,{-6 + DZ * at[i]:.6f},{t[i]:.9f},2000,{x[i]:.6f},0.5,1,fit,0,nan,nan,nan" for i in range(n)]
    e, o = Path(tmp) / f"{rpm}.csv", Path(tmp) / f"{rpm}.json"
    e.write_text("# source=sim\nframe,t_us,z_mm,theta_rad,u_px,x_mm,sigma_um,polarity,method,flags,sigma_px,width_px,contrast\n" + "\n".join(rows) + "\n")
    subprocess.run([CLI, "profile", e, "--out", o], check=True, capture_output=True)
    return json.loads(o.read_text())["samples"]


def main():
    speeds = np.arange(200, 901, 1)
    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(4) as ex:
        got = list(ex.map(lambda r: profile(int(r), tmp), speeds))
    # height that shows in the middle of the scan, and whether the samples there are flagged
    mid = [s[len(s) // 4: 3 * len(s) // 4] for s in got]
    flagged = np.array([any(q["flags"] & COARSE for q in s) for s in mid])
    swing = np.array([max(q["r_max"] for q in s) - min(q["r_min"] for q in s) for s in mid])
    assert (swing[~flagged] > 0.5 * swing.max() * 0.99).all(), "a hexagon got through"

    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), width_ratios=[1, 1.7])
    c = np.radians(15 + 60 * np.arange(7))
    R = 0.5 * AF / np.cos(np.pi / 6)
    ax[0].plot(R * np.cos(c), R * np.sin(c), color=C[0])
    w = np.linspace(0, 2 * np.pi, 200)
    r0 = radius(0.0)
    ax[0].plot(r0 * np.cos(w), r0 * np.sin(w), "--", color=C[1], lw=1.2)
    t = 2 * np.pi * np.arange(12) / 12
    ax[0].plot(r0 * np.cos(t), r0 * np.sin(t), "o", ms=5, color=C[1])
    ax[0].set(aspect="equal", xlabel="mm", ylabel="mm",
              title=f"625 rpm: the same 12 angles every turn.\nThe hexagon (blue) reads Ø{2 * r0:.2f} from each (orange)")
    ax[0].title.set_fontsize(9)
    ax[1].plot(speeds, swing, color=C[0], lw=1.0, label="difference between largest and smallest radius seen")
    ax[1].plot(speeds[flagged], swing[flagged], "o", ms=4, color=C[1], label="samples now flagged “coarse angles”")
    ax[1].axhline(swing.max(), color=TEXT2, lw=0.8, ls="--")
    ax[1].text(202, swing.max() + 0.02, "true difference between corner and flat", fontsize=7, color=TEXT2)
    ax[1].set(ylim=(0, 1.65), xlabel="spindle speed (rpm), 125 frames/s", ylabel="mm",
              title="how much of the hexagon shows at each speed")
    ax[1].legend(fontsize=8, loc="upper left")
    fig.text(0.995, 0.005, "calculated, not measured", ha="right", va="bottom", fontsize=7, color=TEXT2)
    fig.tight_layout()
    fig.savefig(FIG, dpi=160)
    bad = speeds[flagged]
    runs = np.split(bad, np.flatnonzero(np.diff(bad) > 1) + 1)
    print("flagged speeds:", ", ".join(f"{r[0]}-{r[-1]}" for r in runs if len(r)))
    print("least shown without a flag, mm:", round(float(swing[~flagged].min()), 3), "of", round(float(swing.max()), 3))


if __name__ == "__main__":
    main()
