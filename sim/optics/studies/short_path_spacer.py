"""TLS-2 2e: can a different L2 spacer recover the 8 % of builds that miss the field?

python -m sim.optics.studies.short_path_spacer [--n 60]

short_path.py found that 8 % of 60 simulated 2e builds (cheap K9 tolerances) miss the
required field -4 ... 51 mm with the nominal spacers (L1 gap 14, L2 gap 18), and left the
spacer correction un-simulated. In a bi-telecentric relay |m| = f2 / f1, and the L2 pair
EFL follows the Gullstrand formula f = f_a f_b / (f_a + f_b - t) (Hecht, Optics, 5th ed.,
sec. 6.2): the vertex gap t trims f2 and so the field (compact.md sec. 2 traced the trend
in 2d). The direction that helps a given build depends on whether it misses at one end
(offset) or both (scale), so every spacer is tried, nearest first.

For each failing build this tries the printed spacers in SPACERS (nearest first). The stop
and sensor go to the nominal positions for that spacer (the assembler refocuses the sensor
on its slots anyway), the same perturbation (lens and mount errors) is kept, and the build
is calibrated and evaluated exactly as compact.mc does. Every number is a prediction of the
ray-trace model.
"""
from __future__ import annotations

import argparse
import copy

import numpy as np

from .common import save_json
from .. import designs as dz
from .. import mc_builds as mcb
from ..receiver import sample_perturbation, TOLERANCE_SETS
from . import compact as cp
from . import short_path as sp

SPACERS = (16.0, 20.0, 14.0, 22.0, 12.0, 24.0, 10.0, 26.0, 28.0, 30.0)


def cfg_for_gap(spec, g):
    s = dict(spec)
    s["gap2"] = g
    return cp.make_cfg(s)


def one(c, s, cal, tol="cheap_k9"):
    A = dict(mcb.ASSUMPTIONS)
    A["cal_refs"] = cal
    pert = sample_perturbation(s, copy.deepcopy(TOLERANCE_SETS[tol]))
    S = dz.TracedReceiver(None, pert, cfg=c)
    field = mcb.build_field(S)
    rng = np.random.default_rng(10_000_000 + s)
    g, _ = mcb.calibrate(S, rng, field, A=A)
    fe = (max(field[0], cp.REQUIRED_FIELD[0]), min(field[1], cp.REQUIRED_FIELD[1]))
    ev = mcb.evaluate(S, g, rng, fe, A=A)
    ok = field[0] <= cp.REQUIRED_FIELD[0] and field[1] >= cp.REQUIRED_FIELD[1]
    return ok, [float(field[0]), float(field[1])], 2 * float(np.max(np.abs(ev["eps_um"])))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=60)
    a = ap.parse_args(argv)
    spec = sp.CANDIDATES[sp.PROPOSED]
    cal = cp.CAL_SETS[sp.CAL_B]
    c0 = cp.make_cfg(spec)
    cfgs = {}
    rows = []
    for s in range(a.n):
        ok, fld, dD = one(c0, s, cal)
        row = dict(seed=s, field=fld, dD_um=dD, ok=ok, gap2=spec["gap2"])
        if not ok:
            for g in SPACERS:
                if g not in cfgs:
                    cfgs[g] = cfg_for_gap(spec, g)
                ok2, fld2, dD2 = one(cfgs[g], s, cal)
                if ok2:
                    row.update(fixed_gap2=g, fixed_field=fld2, fixed_dD_um=dD2)
                    break
        rows.append(row)
        print(row, flush=True)
    dD_after = np.array([r.get("fixed_dD_um", r["dD_um"]) for r in rows])
    ok_after = np.array([r["ok"] or "fixed_gap2" in r for r in rows])
    nom = {g: cp.nominal_metrics(c) for g, c in cfgs.items()}
    out = dict(
        note="prediction of the ray-trace model; 2e, cheap K9 tolerances, calibration set B",
        n=a.n, field_ok_nominal=float(np.mean([r["ok"] for r in rows])),
        field_ok_with_spacer=float(np.mean(ok_after)),
        dD_p50_um=float(np.percentile(dD_after, 50)), dD_p95_um=float(np.percentile(dD_after, 95)),
        pass_1um=float(np.mean(dD_after <= 1.0)), spacers_used=sorted({r["fixed_gap2"] for r in rows if "fixed_gap2" in r}),
        nominal_for_gap={str(g): dict(field_mm=m["field_mm"], magnification=m.get("magnification"),
                                      object_to_sensor_mm=m["object_to_sensor_mm"]) for g, m in nom.items()},
        builds=rows)
    save_json(out, "short_path_spacer.json")
    return out


if __name__ == "__main__":
    main()
