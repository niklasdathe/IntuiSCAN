"""What it costs when the spindle axis is nearer to or farther from the scanner than at
calibration, over 30 toleranced builds (issue #205).  All results are predictions.

    python3 -m sim.e2e.study_depth [--full 4] [--jobs 2]

The edge at height X moves by s(X) dY when the part moves by dY along the beam; s is the angle
of the chief ray in object space (1 mrad = 1 um/mm).  It comes from the ray trace of every
build, and is checked on a few builds with rendered frames through the ACTUAL Rust runtime.
Three readings:
  one edge, centerline from the calibration:       D error = 2 s(X) dY
  one edge, centerline read again on the band:     D error = 2 (s(X) - s(X_band)) dY
  a 50 mm block, both edges:                       width change = s(top) - s(bottom) per mm
The last one does not depend on the direction in which the stage moves, so it can set the stop
(bench procedure A5).

References: telecentric null, slope = h dy / f^2 for a stop dy away from the focus (paraxial
optics; tests/test_depth.py); true diameters in truth.json.
"""
from __future__ import annotations

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from . import campaign as K
from . import params as P
from . import scenes as S
from .figstyle import C, OUT, TEXT2, plt, save
from .optics_model import Receiver

ROOT = Path("/tmp/e2e/depth")
X = np.round(np.arange(1.0, 50.01, 0.5), 2)   # edge heights, mm: diameters 2 to 100
X_BAND = 49.8                                 # chuck band, D99.6 (docs/optics/reference-ring.md)
BLOCK = (-1.5, 48.5)                          # edges of a 50 mm block in the middle of the field
PIN = 10.0                                    # V3 pin
DY = (-0.5, 0.5)


def slope(u_px, x, d=0.5):
    """Edge movement in um of X per mm of depth."""
    x = np.asarray(x, float)
    k = (u_px(x + 0.05, 0 * x) - u_px(x - 0.05, 0 * x)) / 0.1
    return (u_px(x, 0 * x + d) - u_px(x, 0 * x - d)) / (2 * d) / k * 1e3


def rays(seed):
    r = Receiver.build(P.load(), seed=seed, model="trace")
    a, b = slope(r.u_px, BLOCK)
    return dict(seed=seed, slope=list(slope(r.u_px, X)), band=float(slope(r.u_px, [X_BAND])[0]),
                block=float(b - a))


def full(seed):
    """V3 as on the bench: D10 at dY = +-0.5 mm with a frozen calibration."""
    p, rng, root = P.load(), np.random.default_rng([205, seed]), ROOT / f"b{seed}"
    b, m = K.standard_build(p, seed), K.cal_machine(seed, rpm=120.0)
    K.write_cal_set(b, m, root, rng, n=63)
    K.calibrate(root)
    err = [K.measure(b, m, S.Part("pin", D=PIN), S.Shot(n=63, Y=y, theta0=1.0), root / f"y{i}", rng,
                     root / "calib.json") for i, y in enumerate((DY[0], 0.0, DY[1]))]
    e = [(r.D_one - r.D_true) * 1e3 for r in err]
    return dict(seed=seed, err_um=e)


def q(v):
    v = np.abs(np.asarray(v, float))
    return dict(median=float(np.median(v)), p95=float(np.percentile(v, 95)), max=float(v.max()))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--builds", type=int, default=30)
    ap.add_argument("--full", type=int, default=4)
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--plot-only", action="store_true")
    a = ap.parse_args(argv)
    f = OUT / "depth_tls2.json"
    if a.plot_only:
        return figure(json.loads(f.read_text()))
    with ProcessPoolExecutor(a.jobs) as ex:
        ray = list(ex.map(rays, range(1, a.builds + 1)))
        chain = list(ex.map(full, range(1, a.full + 1)))
    s, band = np.array([r["slope"] for r in ray]), np.array([[r["band"]] for r in ray])
    pin = s[:, list(X).index(PIN / 2)]
    res = dict(X_mm=list(X), rays=ray, chain=chain, summary=dict(
        D_um_per_mm_frozen_centerline=q(2 * np.abs(s).max(1)),
        D_um_per_mm_band_centerline=q(2 * np.abs(s - band).max(1)),
        v3_D10_um_at_half_mm=q(pin),            # 2 s x 0.5 mm
        block=dict(mean=float(np.mean([r["block"] for r in ray])), sd=float(np.std([r["block"] for r in ray], ddof=1)))))
    f.write_text(json.dumps(res, indent=1))
    print(json.dumps(res["summary"], indent=1))
    for c in chain:
        print(c["seed"], np.round(c["err_um"], 2), "rays", round(float(pin[c["seed"] - 1]), 2))
    figure(res)


def figure(res):
    x = np.array(res["X_mm"])
    s = np.array([r["slope"] for r in res["rays"]])
    band = np.array([[r["band"]] for r in res["rays"]])
    fig, ax = plt.subplots(1, 3, figsize=(12.5, 3.9))
    for a, v, t in ((ax[0], s, "centerline kept from the calibration"), (ax[1], s - band, "centerline read again on the chuck band")):
        a.plot(2 * x, (2 * 0.5 * v).T, color=C[0], lw=0.6, alpha=0.5)
        a.plot(2 * x, 2 * 0.5 * v.mean(0), color=C[1], lw=2, label="mean of 30 builds")
        a.axhline(0, color=TEXT2, lw=0.8)
        a.set(title=f"spindle axis 0.5 mm farther,\n{t}", xlabel="diameter (mm)", ylabel="D error (µm)", ylim=(-10, 10))
        a.legend(fontsize=8)
    ray = s[:, list(x).index(PIN / 2)]
    c = res["chain"]
    a = ax[2]
    k = np.arange(len(c))
    a.bar(k - 0.18, [ray[r["seed"] - 1] for r in c], 0.34, color=C[0], label="ray trace")
    a.bar(k + 0.18, [(r["err_um"][2] - r["err_um"][0]) / 2 for r in c], 0.34, color=C[1], label="rendered frames, Rust runtime")
    a.axhline(0, color=TEXT2, lw=0.8)
    a.set_xticks(k, [f"build {r['seed']}" for r in c])
    a.set(title="test V3: Ø10 pin 0.5 mm farther,\none edge", ylabel="D error (µm)")
    a.legend(fontsize=8)
    save(fig, "depth_tls2.png")


if __name__ == "__main__":
    main()
