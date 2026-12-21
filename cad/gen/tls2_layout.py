#!/usr/bin/env python3
"""Optical surface positions for the TLS-2 CAD, traced with the simulation model.

python3 cad/gen/tls2_layout.py      (writes cad/reports/tls2_layout.json)

TLS-2 is the compact study design (docs/optics/compact.md, candidate 2a) with the receiver
L2 taken from `cad_params.yaml` `tls2.L2` (2 x D40 f80 K9 PCX, 30 mm vertex gap: the lens
the sibling optics work moves to, because no D40 f100 PCX listing was found). The stop and
sensor positions are re-optimised for that L2 by `designs.compute_nominal` (minimax
telecentric stop, best-focus sensor), exactly as `studies/compact.make_cfg` does for the
study candidates. The transmitter (2 x biconvex D75 f200, 1 mm gap) source distance is
matched to this receiver by `studies/compact.transmitter_metrics`.

Positions are along the unfolded optical path Y (mm), object plane Y = 0. The CAD reads the
JSON, so the build does not need the ray tracer. Every value here is a prediction of the
ray-trace model, not a measurement.
"""
from __future__ import annotations

import json
import os
import sys

import yaml

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUT = os.path.join(ROOT, "cad", "reports", "tls2_layout.json")


def _v(n):
    return n["value"] if isinstance(n, dict) else n


def trace():
    sys.path.insert(0, ROOT)
    from sim.optics import designs as dz
    from sim.optics import transmitter as txm
    from sim.optics.studies import compact as cp

    cad = yaml.safe_load(open(os.path.join(ROOT, "cad", "gen", "cad_params.yaml")))["tls2"]
    l2 = cad["L2"]
    spec = dict(cp.CANDIDATES[cp.CHOSEN])
    # pcx_pair: f is the pair EFL in the thin-lens limit; one element has focal 2f
    spec["L2"] = ("pcx_pair", _v(l2["f_element_mm"]) / 2, _v(l2["clear_aperture_mm"]), _v(l2["center_thickness_mm"]))
    c = cp.make_cfg(spec)
    c["L2"]["pair_gap"] = _v(l2["vertex_gap_mm"])
    c["stop"]["shift"] = c["sensor"]["shift"] = None
    c["stop"]["shift"], c["sensor"]["shift"] = dz.compute_nominal(c, n=15)
    S = dz.TracedReceiver(None, cfg=c)
    rx = [dict(name=s.name, y=float(s.origin[1])) for s in S.sys.surfaces]
    met = cp.nominal_metrics(c)
    col = cad["collimator"]
    kind, f, tc = "bcx_pair", _v(col["f_pair_mm"]), _v(col["center_thickness_mm"])
    txr = cp.transmitter_metrics(c, kind, f, tc)
    # collimator surfaces in the object frame (transmitter traced mirror-symmetric, +Y = toward the source)
    import copy
    t = copy.deepcopy(txm.TX_DESIGN)
    t["X_axis"], t["lam_um"] = c["X_axis"], c["lam_um"]
    t["collimator"].update(kind=kind, f=f, tc=tc, y=70.0, pair_gap=_v(col["vertex_gap_mm"]))
    T = txm.Transmitter(t)
    tx = [dict(name=s.name, y=-abs(float(s.origin[1]))) for s in T.sys.surfaces if s.name.startswith("CL.")]
    out = dict(
        note="prediction of the ray-trace model (sim/optics); Y along the unfolded path, object plane 0",
        L2=dict(element_focal_mm=_v(l2["f_element_mm"]), vertex_gap_mm=_v(l2["vertex_gap_mm"]),
                center_thickness_mm=_v(l2["center_thickness_mm"])),
        receiver=rx, collimator=tx, source_y=-txr["source_to_object_mm"],
        source_aperture_x_mm=txr["source_aperture_x_mm"], tx_mismatch_mrad=txr["mismatch_mrad"],
        X_axis=c["X_axis"], NA=c["NA"], stop_mm=c["stop_x"],
        metrics={k: (float(v) if not isinstance(v, list) else [float(x) for x in v]) for k, v in met.items()},
    )
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=1)
    return out


if __name__ == "__main__":
    o = trace()
    for s in o["receiver"] + o["collimator"]:
        print(f"{s['name']:14s} {s['y']:8.2f}")
    print("source", round(o["source_y"], 2), "metrics", o["metrics"])
