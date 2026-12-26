"""Roundness of a part with and without the spindle's error motion (issue #213): one section
of a simulated part, read with the part turned in the chuck, through the ACTUAL Rust runtime.
All results are predictions.

    python3 -m sim.e2e.study_roundness

Reference: the form given to the part and the error motion given to the spindle (closed-form
Fourier sums, below); model m = P(theta - alpha) + S(theta) + eccentricity.
"""
from __future__ import annotations

import json
import subprocess
from pathlib import Path

import numpy as np

from . import campaign as K
from . import params as P
from . import pipeline as PL
from . import scenes as S
from .figstyle import C, OUT, TEXT2, plt, save

ROOT = Path("/tmp/e2e/roundness")
R = 10.0
N, RPM = 375, 60.0           # three turns at 125 frames/s
SETS = {"0,20,320": (0, 20, 320), "0,180": (0, 180)}
ECC_UM = {0: 8.0, 20: 15.0, 320: 5.0, 180: 11.0}      # every clamping off centre by another amount


def form(t):                 # part, um: oval and three lobes
    return 1.5 * np.cos(2 * t + 0.3) + 0.8 * np.sin(3 * t) + 0.3 * np.cos(8 * t - 1)


def motion(t):               # spindle, um, repeated every turn
    return 0.9 * np.cos(2 * t - 1.2) + 0.5 * np.cos(3 * t + 2) + 0.2 * np.sin(5 * t)


class Part(S.Part):
    """Round part with the form above, turned by `alpha`, in a spindle with the motion above."""
    alpha = 0.0

    def support(self, theta, z, side=1):
        t = theta + (0 if side > 0 else np.pi)
        return R + 1e-3 * form(t - self.alpha)

    def centre_offset(self, theta, z=0.0):
        return 1e-3 * (motion(theta) + self.ecc_mm * 1e3 * np.cos(theta))


def pv(y):
    return float(np.ptp(y))


def main():
    p = P.load()
    b = K.standard_build(p, 1)
    m = K.cal_machine(seed=1)
    rng = np.random.default_rng(213)
    cal = ROOT / "cal"
    if not (cal / "calib.json").exists():
        K.write_cal_set(b, m, cal, rng, n=63)
        K.calibrate(cal)
    S.write_dark_flat(b, ROOT, rng, n=64)
    m.rpm, m.runout_sync_um = RPM, 0.0      # the spindle's repeating motion is `motion`
    for a, e in ECC_UM.items():
        pt = Part("cylinder", D=2 * R, ecc_mm=1e-3 * e)
        pt.alpha = np.radians(a)
        S.capture(b, m, pt, S.Shot(n=N, z0=-20.0), ROOT / f"turned{a}", rng)
    t = np.radians(np.arange(0, 360, 0.5))
    res = {}
    for name, angles in SETS.items():
        out = ROOT / "out.json"
        subprocess.run([PL.CLI, "roundness", *(ROOT / f"turned{a}" for a in angles), "--turned", name,
                        "--calib", cal / "calib.json", "--out", out], check=True)
        res[name] = json.loads(out.read_text())

    def curve(s):
        k = np.arange(1, len(s["cos_mm"]) + 1)[:, None]
        return 1e3 * (np.array(s["cos_mm"]) @ np.cos(k * t) + np.array(s["sin_mm"]) @ np.sin(k * t))

    good = res["0,20,320"]
    true = dict(part_um=pv(form(t)), spindle_um=pv(motion(t)))
    summary = dict(true={k: round(v, 2) for k, v in true.items()},
                   found={n: {k: (np.round(r[k], 2).tolist() if r.get(k) is not None else None)
                              for k in ("part_um", "spindle_um", "reading_um", "u_part_um", "misfit_um", "not_separated")}
                          for n, r in res.items()},
                   part_error_rms_um=round(float(np.sqrt(np.mean((curve(good["part"]) - form(t)) ** 2))), 3),
                   part_error_max_um=round(float(np.max(np.abs(curve(good["part"]) - form(t)))), 3))
    (OUT / "roundness_tls2.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary, indent=1))

    fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.2), sharey=True)
    d = np.degrees(t)
    for a, key, f, title in ((ax[0], "part", form, "Part"), (ax[1], "spindle", motion, "Spindle error")):
        a.plot(d, f(t), color=TEXT2, lw=3.5, alpha=0.35, label="given to the simulation")
        a.plot(d, curve(good[key]), color=C[0], lw=1.4, label="found, turned by 0°, 20°, 320°")
        a.plot(d, curve(res["0,180"][key]), color=C[1], lw=1.2, ls="--", label="found, turned by 0°, 180°")
        a.set_title(title, loc="left")
        a.set_xticks(range(0, 361, 90))
        a.set_xlabel("angle (°)")
    ax[0].set_ylabel("deviation from a circle (µm)")
    ax[0].set_ylim(-3.2, 4.6)
    ax[0].legend(loc="upper left", fontsize=7.5)
    save(fig, "roundness_tls2.png")


if __name__ == "__main__":
    main()
