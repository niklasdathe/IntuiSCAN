"""Issue #5: is the Ø100 master inside the field, and are sizes up to Ø98 calibrated?

Per parameter set (TLS-1 record, TLS-2e build design): distance of the Ø100 edge (X = 50)
from the upper field end over many toleranced builds (ray trace only), then for a few
builds the full chain: calibration set A rendered to raw frames, calibrated by the ACTUAL
Rust runtime, unseen Ø90 / Ø95 / Ø98 measured.  Predictions only.

    python -m sim.e2e.study_field_end [--builds 30] [--full 3] [--jobs 4]
"""
from __future__ import annotations

import argparse
import json
import multiprocessing as mp
from pathlib import Path

import numpy as np

from . import campaign as K
from . import params as P
from . import pipeline as PL
from . import scenes as S
from .figstyle import C, OUT, plt, save
from .optics_model import Receiver

ROOT = Path("/tmp/e2e/field_end")
SETS = ("tls1", "tls2")
TESTS = (70.0, 90.0, 95.0, 98.0)
GUARD_PX = 8        # runtime: an edge closer to the field end is flagged (edges-v1 bit 3)


def load(tag):
    return P.load(P.REPO / "params" / f"{tag}.yaml")


def margin(job):
    """Pixels between the X = 50 edge and the nearer field end."""
    tag, seed = job
    p = load(tag)
    u = float(Receiver.build(p, seed=seed, model="trace").u_px(np.array([50.0]))[0])
    return min(u, P.v(p, "sensor.pixels_active") - 1 - u)


def full(job):
    tag, seed = job
    root = ROOT / f"{tag}_b{seed}"
    rng = np.random.default_rng([5, seed])
    b = K.standard_build(load(tag), seed)
    K.write_cal_set(b, K.cal_machine(seed=seed), root / "cal", rng)
    cj = K.calibrate(root / "cal")
    kept = any(o["capture"] == "pin100" for o in cj["maps"]["fit"]["observations"])
    S.write_dark_flat(b, root / "t", rng, n=64)
    errs = []
    for D in TESTS:
        r = K.measure(b, K.cal_machine(seed=seed, rpm=120.0), S.Part("pin", D=D),
                      S.Shot(n=63, z0=-10.0, theta0=rng.uniform(0, 6.28)),
                      root / "t" / f"D{D:g}", rng, root / "cal" / "calib.json")
        errs.append((r.D_one - r.D_true) * 1e3)
    return dict(params=tag, seed=seed, master100_kept=kept, D=TESTS, err_um=errs)


def main():
    a = argparse.ArgumentParser()
    a.add_argument("--builds", type=int, default=30)
    a.add_argument("--full", type=int, default=3)
    a.add_argument("--jobs", type=int, default=4)
    a = a.parse_args()
    with mp.get_context("fork").Pool(a.jobs) as pool:
        m = {t: pool.map(margin, [(t, s) for s in range(1, a.builds + 1)]) for t in SETS}
        f = pool.map(full, [(t, s) for t in SETS for s in range(1, a.full + 1)], chunksize=1)
    res = dict(note="simulation (prediction)", guard_px=GUARD_PX, margin_px=m, full=f)
    (OUT / "field_end.json").write_text(json.dumps(res, indent=1, default=float))
    for t in SETS:
        v = np.array(m[t])
        print(t, f"margin px min {v.min():.0f} median {np.median(v):.0f}; inside {np.mean(v >= GUARD_PX):.0%}")
    for r in f:
        print(r)

    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    names = {"tls1": "TLS-1 (record)", "tls2": "TLS-2e (build design)"}
    cols = {"tls1": C[1], "tls2": C[0]}
    for t in SETS:
        ax[0].plot(np.sort(m[t]), np.arange(1, a.builds + 1) / a.builds, "o-", ms=3, color=cols[t], label=names[t])
        for i, r in enumerate(x for x in f if x["params"] == t):
            ax[1].plot(TESTS, r["err_um"], "o-", ms=4, color=cols[t], label=names[t] if i == 0 else None)
    ax[0].axvline(GUARD_PX, color="k", lw=1, ls="--")
    ax[0].set(xlabel="Ø100 edge to field end (px); left of the dashed line it is dropped",
              ylabel="fraction of builds", title=f"{a.builds} toleranced builds")
    ax[1].axhspan(-3, 3, color="0.9")
    ax[1].set(xlabel="diameter (mm), not in the calibration", ylabel="error on D (µm)",
              title=f"full chain, {a.full} builds each", yscale="symlog")
    ticks = [-30, -10, -3, -1, 0, 1, 3]
    ax[1].set_yticks(ticks, [str(t) for t in ticks])
    ax[0].legend()
    fig.suptitle("Upper end of the field, simulation (prediction)")
    save(fig, "field_end")


if __name__ == "__main__":
    main()
