"""Does every built receiver see the required field once it is centred? (issue #148)

python -m sim.optics.studies.field_fit [--n 240]

The Monte Carlo of cheap_lenses.py leaves 3 % of the builds with today's lenses short of
-4 ... 51 mm, with the sensor where the drawing puts it.  The alignment procedure
(docs/cad/tls2v3_alignment.md, step 4) centres the field on the pixel line anyway: the sensor
board slides +-1.5 mm in its slots.  Here the same builds (same seeds, same errors) are centred
that way, and those still short get a smaller L2 gap, which trims the magnification |m| = f2 / f1
(Hecht, Optics, 5th ed., sec. 6.1-6.2).  Every number is a prediction of the ray-trace model.
"""
from __future__ import annotations

import argparse
import copy
from functools import lru_cache
from multiprocessing import Pool

import numpy as np

from .common import C, plt, save_json, savefig
from . import cheap_lenses as ch
from . import compact as cp
from . import short_path as sp
from .. import designs as dz
from .. import mc_builds as mcb
from ..receiver import TOLERANCE_SETS, sample_perturbation

LENSES = "2 L1 double-convex f200 + plano f150"      # params/tls2.yaml 1.2.0
SLOT_MM = 1.5                                        # way of the sensor board, tls2v3_alignment.md
NEED = cp.REQUIRED_FIELD                             # -4 ... 51 mm
LEAST = (-3.5, 50.5)                                 # a D100 part with 0.5 mm to spare, both edges of a D7 pin
GAPS = (16.0, 15.0, 14.0, 13.0)                      # L2 gaps tried, nearest to the nominal 17 first


@lru_cache
def cfg(gap2=None):
    """Today's receiver, or the same with another L2 gap, stop and sensor in their places for it."""
    if gap2 is None:
        return ch.option_cfg(ch.OPTIONS[LENSES])[0]
    l1, gap1, l2 = ch.OPTIONS[LENSES]
    e1, e1_today, e2_today = ch.efl(l1, gap1), ch.efl(*ch.OPTIONS[ch.TODAY][:2]), ch.efl(ch.L2_TODAY, 18.0)
    return cp.make_cfg(dict(L1=("train", 100.0 * e1 / e1_today, 72.0, 8.5), L1_extra=dict(elements=l1, gaps=[gap1]),
                            L2=("train", 40.0 * ch.efl(l2, gap2) / e2_today, 36.0, 7.0),
                            L2_extra=dict(elements=l2, gaps=[gap2]), Xa=23.5))


def covers(field, need):
    return field[0] <= need[0] and field[1] >= need[1]


def centred(c, pert, need=NEED):
    """The build with its sensor moved until the field stands centred on `need`: (receiver, field, way of the sensor)."""
    p, way = copy.deepcopy(pert), 0.0
    for _ in range(4):                                  # the map is almost linear, so this settles at once
        S = dz.TracedReceiver(None, p, cfg=c)
        f = mcb.build_field(S)
        off = (f[0] + f[1] - need[0] - need[1]) / 2
        if abs(off) < 0.01:
            break
        d = -off * 0.476                                # sensor mm per object mm, traced: 0.3 mm moves the field 0.63 mm
        way += d
        p["sensor"]["dx"] = p["sensor"].get("dx", 0.0) + d
    return S, f, way


def error(S, seed, field):
    """Largest error of D after calibration (um), as cheap_lenses.py."""
    A = dict(mcb.ASSUMPTIONS, cal_refs=cp.CAL_SETS[sp.CAL_B])
    rng = np.random.default_rng(10_000_000 + seed)
    g, _ = mcb.calibrate(S, rng, field, A=A)
    ev = mcb.evaluate(S, g, rng, (max(field[0], NEED[0]), min(field[1], NEED[1])), A=A)
    return 2 * float(np.max(np.abs(ev["eps_um"])))


def build(seed):
    pert = sample_perturbation(seed, copy.deepcopy(TOLERANCE_SETS["cheap_k9"]))
    before = mcb.build_field(dz.TracedReceiver(None, pert, cfg=cfg()))
    S, field, way = centred(cfg(), pert)
    r = dict(seed=seed, as_drawn=before, centred=field, sensor_way_mm=way, gap2=None)
    if not covers(field, NEED):
        r["dD_centred_um"] = error(S, seed, field)
        for g in GAPS:
            S, f, w = centred(cfg(g), pert)
            if covers(f, NEED):
                r.update(gap2=g, trimmed=f, sensor_way_mm=w, dD_trimmed_um=error(S, seed, f))
                break
    return r


def fig(rows):
    f, ax = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
    order = sorted(rows, key=lambda r: r["centred"][1] - r["centred"][0])
    for a, k, title in ((ax[0], "as_drawn", "sensor where the drawing puts it"), (ax[1], "centred", "sensor centred, as the procedure asks")):
        for i, r in enumerate(order):
            a.plot(r[k], [i, i], lw=1.4, color=C["sky"] if covers(r[k], NEED) else C["orange"] if covers(r[k], LEAST) else C["red"])
        for x in NEED:
            a.axvline(x, color="k", lw=0.9, ls="--")
        for x in LEAST:
            a.axvline(x, color=C["green"], lw=0.9, ls=":")
        n = sum(covers(r[k], NEED) for r in rows)
        a.set(xlabel="field seen by the sensor, X (mm)", title=f"{title}\n{n} of {len(rows)} builds see -4 to 51 mm")
    ax[0].set_ylabel("build, narrowest field first")
    ax[1].text(23.5, len(rows) * 0.93, "orange: misses -4 ... 51 (dashed)\nbut sees -3.5 ... 50.5 (dotted)", ha="center", va="top", fontsize=8,
               bbox=dict(fc="w", ec="none", alpha=0.85))
    savefig(f, "field_fit.png")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=240)
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args(argv)
    with Pool(a.jobs) as p:
        rows = p.map(build, range(a.n))
    short = [r for r in rows if not covers(r["centred"], NEED)]
    out = dict(label="prediction of the ray-trace model", lenses=LENSES, n=a.n,
               as_drawn_ok=float(np.mean([covers(r["as_drawn"], NEED) for r in rows])),
               centred_ok=float(np.mean([covers(r["centred"], NEED) for r in rows])),
               centred_ok_least=float(np.mean([covers(r["centred"], LEAST) for r in rows])),
               narrowest_mm=min(r["centred"][1] - r["centred"][0] for r in rows),
               largest_sensor_way_mm=max(abs(r["sensor_way_mm"]) for r in rows), sensor_slot_mm=SLOT_MM,
               still_short=short)
    save_json(out, "field_fit.json")
    fig(rows)
    print({k: v for k, v in out.items() if k != "still_short"})
    for r in short:
        print(r)


if __name__ == "__main__":
    main()
