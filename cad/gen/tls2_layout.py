#!/usr/bin/env python3
"""Optical surface positions for the TLS-2 CAD, traced with the simulation model.

python3 cad/gen/tls2_layout.py      (writes cad/reports/tls2_layout.json)

TLS-2e (owner's go-ahead 2026-12-21): the shorter receiver of docs/optics/short-path.md, since
parameter version 1.2.0 with the collimator's double-convex D75 f200 as the first lens
(docs/optics/cheap-lenses.md option 2). Lenses, stop and sensor position are read from
params/tls2.yaml, the one parameter set. The transmitter (2 x biconvex D75 f200, 1 mm gap) source distance is
matched to this receiver by `studies/compact.transmitter_metrics`; the slit size is the one in
params/tls2.yaml.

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
    par = yaml.safe_load(open(os.path.join(ROOT, "params", "tls2.yaml")))
    c = dz._cfg_from_params(par, "bitelecentric")
    lens = lambda el: dict(elements=[list(e) for e in c[el]["elements"]], vertex_gap_mm=c[el]["pair_gap"]) \
        if c[el]["kind"] == "train" else \
        dict(element_focal_mm=2 * c[el]["f"], vertex_gap_mm=c[el]["pair_gap"], center_thickness_mm=c[el]["tc"])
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
        design=f"{_v(par['design'])}, parameters {par['version']}",
        L1=lens("L1"), L2=lens("L2"),
        receiver=rx, collimator=tx, source_y=-txr["source_to_object_mm"],
        # the slit is a choice, made in the parameter set (issue #129); the trace says what it needs
        source_aperture_x_mm=_v(par["source"]["aperture_x_mm"]), source_aperture_z_mm=_v(par["source"]["aperture_z_mm"]),
        slit_needed_mm=[txr["slit_needed_x_mm"], txr["slit_needed_z_mm"]], tx_mismatch_mrad=txr["mismatch_mrad"],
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
