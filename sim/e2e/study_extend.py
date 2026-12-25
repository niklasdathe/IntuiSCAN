"""IntuiLATHE issue #164: a 200 mm shaft that stays in the chuck. The scanner sees 151 mm from
its normal place; then it is pushed 49.5 mm nearer to the tools and sees the rest. At the
second stop it sits 0.03 mm higher and 0.05 mm off. Joined by the ACTUAL Rust CLI (replay ->
profile -> extend), once with the slide's straightness mapped and once without.
Predictions only.   python3 -m sim.e2e.study_extend
"""
from __future__ import annotations

import json
import shutil
import time
from pathlib import Path

import numpy as np

from . import campaign as K
from . import params as P
from . import scenes as S
from . import study_join as J
from .figstyle import C, OUT, TAG, TEXT2, plt, save

ROOT = Path("/tmp/e2e/extend")
L, SHIFT, PAST = 200.0, 49.5, 0.6                # mm out of the jaws; way between the stops
LIFT, STOP = 0.03, 0.05                          # mm: how badly the scanner comes back (assumed)
STEPS = ((0.0, 25.0, 14.0), (25.0, 70.0, 20.0), (70.0, L, 24.0))     # from the front face
SEEN = {"back": (-L, -L + 150.5), "front": (-L + 110.0, PAST)}       # z from the front face


class Pushed(S.Machine):
    """The slide stands `behind` mm further from the free end than in the normal place, and the scanner sits `lift` higher."""
    behind = lift = 0.0

    def straightness(self, z):
        return super().straightness(z - self.behind) + self.lift


def true_r(z):
    s = -np.asarray(z)
    return np.select([s < STEPS[0][1], s < STEPS[1][1]], [STEPS[0][2] / 2, STEPS[1][2] / 2], STEPS[2][2] / 2)


def one(b, straight_um, calp, rng, t0):
    part = S.Part("shaft", D=STEPS[0][2], steps=tuple((-b_, -a, D) for a, b_, D in STEPS), ecc_mm=0.008, ecc_phase=0.4)
    table = J.LongTable.build(b, part, 0.0, [-a for a, _, _ in STEPS if a > 0])
    out = []
    for i, (which, (lo, hi)) in enumerate(SEEN.items()):
        base = K.cal_machine(seed=1, straight_um_per_300=straight_um, rpm=J.RPM, vz=J.VZ)
        m = Pushed(**{f: getattr(base, f) for f in base.__dataclass_fields__})
        if which == "front":
            m.behind, m.lift = SHIFT, LIFT
        shot = S.Shot(n=int((hi - lo) / J.VZ * b.frame_rate), z0=lo, theta0=rng.uniform(0, 6.28), t0_s=300.0 * i)
        J.capture(b, m, part, shot, ROOT / which, rng.integers(1 << 30), table)
        p = K.profile(ROOT / which, calp, "tpl")
        if which == "front":                     # the slide's own Z: the beam is SHIFT + STOP further out
            for s in p["samples"] + p["shoulders"]:
                s["z"] -= SHIFT + STOP
        (ROOT / f"{which}.json").write_text(json.dumps(p))
        shutil.rmtree(ROOT / which)
        out.append(ROOT / f"{which}.json")
        print(f"  {which} place ({time.time() - t0:.0f} s)", flush=True)
    print(J.cli("extend", *out, "--shift", SHIFT, "--out", ROOT / "whole.json"))
    p = json.loads((ROOT / "whole.json").read_text())
    z, r, fl = (np.array([s[k] for s in p["samples"]]) for k in ("z", "r_mean", "flags"))
    far = np.all([np.abs(z + s) > 0.25 for s in (0, STEPS[0][1], STEPS[1][1], L)], axis=0)
    e = 2e3 * (r - true_r(z))
    ok = (fl == 0) & far
    return {"straightness_um_per_300mm": straight_um, "extend": p["extend"], "seen_mm": [float(z.min()), float(z.max())],
            "stop_error_um": 1e3 * (p["extend"]["shift_mm"] - SHIFT - STOP),
            "D_err_rms_um": float(np.sqrt(np.mean(e[ok] ** 2))), "D_err_max_um": float(np.abs(e[ok]).max()),
            "warnings": p["warnings"], "z": z.tolist(), "r": r.tolist(), "D_err_um": e.tolist(), "flags": fl.tolist()}


def main():
    t0 = time.time()
    ROOT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(164)
    b = K.standard_build(P.load(), 1)
    J.cache_optics(b)
    cal = ROOT / "cal"
    K.write_cal_set(b, K.cal_machine(seed=1, straight_um_per_300=0.0), cal, rng)
    K.calibrate(cal)
    S.write_dark_flat(b, ROOT, rng, n=64)
    res = {n: one(b, um, cal / "calib.json", rng, t0) for n, um in (("slide mapped", 0.0), ("slide not mapped, 10 µm/300 mm", 10.0))}
    keep = {n: {k: v for k, v in d.items() if k not in ("z", "r", "D_err_um", "flags")} for n, d in res.items()}
    print(json.dumps(keep, indent=1))
    (OUT / f"extend{TAG}.json").write_text(json.dumps(keep, indent=1))
    figure(res)


def figure(res):
    d = res["slide mapped"]
    seam = d["extend"]["seam_z"]
    fig, ax = plt.subplots(2, 1, figsize=(9, 5.6), sharex=True, height_ratios=(1, 1.3))
    z, r = np.array(d["z"]), np.array(d["r"])
    for q, col, t in ((z < seam, C[0], "scanner in its normal place"), (z >= seam, C[1], "pushed 49.5 mm nearer to the tools")):
        ax[0].fill_between(z[q], -r[q], r[q], color=col, alpha=.3, lw=0, label=t)
        ax[0].plot(z[q], r[q], color=col), ax[0].plot(z[q], -r[q], color=col)
    ax[0].set(ylim=(-15, 21), ylabel="r (mm)"), ax[0].legend(fontsize=8, ncols=2, loc="upper left")
    ax[0].set_title("200 mm shaft, one clamping, two places of the scanner", loc="left")
    for (n, q), col in zip(res.items(), (C[2], C[4])):
        z, e, fl = (np.array(q[k]) for k in ("z", "D_err_um", "flags"))
        ax[1].plot(z[fl == 0], e[fl == 0], ".", ms=2.5, color=col, label=f"{n}: {q['D_err_rms_um']:.2f} µm rms")
    ax[1].axhspan(-3, 3, color=C[2], alpha=.1, lw=0), ax[1].text(-L, 3.1, "target ±3 µm", fontsize=7, color=TEXT2, va="bottom")
    ax[1].legend(fontsize=8, markerscale=4), ax[1].set(ylabel="diameter error (µm)", xlabel="z from the front face (mm)")
    ax[1].set_title("Diameter against the true shaft, unflagged samples (simulated)", loc="left")
    for a in ax:
        a.axvline(seam, color=TEXT2, ls="--", lw=1)
    save(fig, f"extend{TAG}.png")


if __name__ == "__main__":
    main()
