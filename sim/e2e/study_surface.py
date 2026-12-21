"""Issue #15: what the scanner reads on polished, matte and turned surfaces.

Full chain on one TLS-2e build: calibration set A on polished pins, calibrated and
measured by the ACTUAL Rust runtime; then Ø20 parts with other surfaces.  The error is
against the peak envelope, which a micrometer touches.  Predictions only.

    python -m sim.e2e.study_surface [--seed 1]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from . import campaign as K
from . import params as P
from . import scenes as S
from .figstyle import C, OUT, plt, save

ROOT = Path("/tmp/e2e/surface")
CASES = (("polished", "steel"), ("matte", "steel"), ("polished", "aluminium"),
         ("turned:0.4", "steel"), ("turned:0.8", "steel"), ("turned:1.6", "steel"))
D = 20.0
CONTACT_PER_RA = 3 * np.sqrt(3)     # on D: 2 (3 sqrt(3)/2) Ra, profile-v1 `surface`


def main():
    a = argparse.ArgumentParser()
    a.add_argument("--seed", type=int, default=1)
    a = a.parse_args()
    b = K.standard_build(P.load(), a.seed)
    rng = np.random.default_rng([15, a.seed])
    sizes = (1.0, 3.0, 6.0, 10.0, 16.0, 25.0, 40.0, 60.0, 80.0, 100.0)
    K.write_cal_set(b, K.cal_machine(seed=a.seed), ROOT / "cal", rng, sizes=sizes)
    K.calibrate(ROOT / "cal", sizes)
    S.write_dark_flat(b, ROOT / "t", rng, n=64)
    err = {}
    for surf, mat in CASES:
        r = K.measure(b, K.cal_machine(seed=a.seed, rpm=120.0),
                      S.Part("pin", D=D, surface=surf, material=mat),
                      S.Shot(n=63, z0=-10.0, theta0=rng.uniform(0, 6.28)),
                      ROOT / "t" / surf.replace(":", "_"), rng, ROOT / "cal" / "calib.json")
        err[f"{surf} {mat}"] = (r.D_one - r.D_true) * 1e3
        print(surf, mat, f"{err[f'{surf} {mat}']:+.2f} um", flush=True)
    (OUT / "surface.json").write_text(json.dumps(
        dict(note="simulation (prediction)", params=P.PARAMS_PATH.stem, seed=a.seed, D_mm=D, err_um=err), indent=1))
    plot(err)


def plot(err):
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    Ra, rn = 1.6, 0.4
    f = S.feed_for_Ra(Ra, rn)
    z = np.linspace(0, 3 * f, 1500)
    h = (S.feed_mark_profile(z, 0.0, f, rn)) * 1e3
    ax[0].fill_between(z, h, -9, color="#d9dde3")
    ax[0].plot(z, h, color="#555", lw=1.2)
    ax[0].axhline(0, color=C[1], lw=1.4, label="peaks: micrometer")
    ax[0].axhline(h.mean(), color=C[0], lw=1.4, label="mean line: scanner")
    ax[0].set(title=f"turned surface, Ra {Ra} µm (kinematic profile)", xlabel="z (mm)",
              ylabel="height (µm, radius)", ylim=(-9, 3))
    ax[0].legend(loc="upper right", fontsize=8, ncol=2)
    names = {"polished steel": "polished steel", "matte steel": "matte steel", "polished aluminium": "polished aluminium",
             "turned:0.4 steel": "turned Ra 0.4", "turned:0.8 steel": "turned Ra 0.8", "turned:1.6 steel": "turned Ra 1.6"}
    y = np.arange(len(err))[::-1]
    ax[1].barh(y, list(err.values()), color=C[0], height=0.55, label="read by the scanner")
    for yi, k in zip(y, err):
        if k.startswith("turned"):
            ra = float(k.split(":")[1].split()[0])
            v = err[k] + CONTACT_PER_RA * ra
            ax[1].plot(v, yi, "D", color=C[1], ms=6, label="with the --surface-ra offset" if ra == 0.4 else None)
    ax[1].axvspan(-3, 3, color="0.93", zorder=0)
    ax[1].set_yticks(y, [names[k] for k in err])
    ax[1].set(title="Ø20, calibrated on polished pins", xlabel="error on D against the peak envelope (µm)")
    ax[1].legend(fontsize=8, loc="center left")
    save(fig, "surface")


if __name__ == "__main__":
    main()
