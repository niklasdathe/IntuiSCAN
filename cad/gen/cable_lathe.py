#!/usr/bin/env python3
"""The scanner's glands, cables and electronics box inside the IntuiLATHE model (issues #126, #128).

    INTUILATHE=/path/to/intuilathe python3 cad/gen/cable_lathe.py [--no-render]

Needs a checkout of github.com/niklasdathe/IntuiLATHE and its Python packages (gmsh, manifold3d). Builds the lathe
in each of its poses, takes out the lathe's own copy of the head, puts the outside cable runs of cad/gen/tls2v3.py (as cylinders of the largest cable
diameter along the rounded path), the glands, both module envelopes and the box envelope into it, and
asks SolidCraft for overlaps. The space that the turning turret
sweeps (IntuiLATHE design/fit.py) is compared as meshes. Writes cad/reports/cable_lathe.json and docs/figures/cad/tls2v3_lathe_cables.png.

Frame: the head stands on the lathe as it is built, arms back beside the headstock:
machine X = x, machine Y = z, machine Z = beam plane - y. That is a rotation (determinant +1). The way of the
two outgoing cables to the cable chain is the lathe's (its mechanics/params/scanner_head.yaml).
"""
from __future__ import annotations

import json
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import saddle_box as SX             # noqa: E402
import tls2v3 as V3                 # noqa: E402

LATHE = os.environ.get("INTUILATHE", os.path.join(V3.ROOT, "..", "intuilathe"))
FRAME = np.array([[1.0, 0, 0], [0, 0, 1.0], [0, -1.0, 0]])     # head -> machine, without the beam plane's Z
KEPT = ("scan_foot", "scan_cable_arm", "scan_pocket")       # lathe parts named scan_* that are not the head
BOX = SX.ENVELOPE                                            # electronics box (issue #128), head frame


def lathe():
    sys.path.insert(0, os.path.join(LATHE, "mechanics"))
    sys.modules.pop("design", None)                    # the sensor board module has the same name
    from design import enclosure
    from intuilathe import scene
    global load
    from intuilathe.params import load
    return enclosure, scene


def of_head(n):
    return n.startswith("scan_") and n not in KEPT


def bodies(E, L):
    """[(name, Part in the machine frame with the beam plane at Z = 0)]"""
    f = lambda p: list(FRAME @ np.asarray(p, float))
    out = []

    def box(n, lo, hi, col, op=1.0):
        P = E.M.Part(n, kind="bought", color=col, opacity=op)
        a, b = np.array(f(lo)), np.array(f(hi))
        P.box(np.minimum(a, b), np.maximum(a, b))
        out.append((n, P))

    def cyl(n, a, b, d, col):
        a, b = np.array(f(a)), np.array(f(b))
        P = E.M.Part(n, kind="bought", color=col)
        P.cyl(list(a), list((b - a) / np.linalg.norm(b - a)), d, float(np.linalg.norm(b - a)))
        out.append((n, P))
    for s, m in ((1, "rx"), (-1, "tx")):
        a, b, y0, y1 = V3.ext(L, s)
        e = V3.GASKET_T + V3.CAP_T
        box(f"head_{m}", (a, y0 - e, V3.ZB), (b, y1 + e, V3.ZB + V3.TUBE[1]), "#2f6db3" if m == "rx" else "#2a8f6a")
        g, (y, z), x = (V3.GLAND_M16, V3.RX_GLAND, b) if s > 0 else (V3.GLAND_M12, V3.TX_GLAND, a)
        cyl(f"gland_{m}", (x + s * 0.05, y, z), (x + s * (g["length"] - g["thread"]), y, z), g["af"] / np.cos(np.pi / 6), "#222222")
        d, pts = V3.cable_runs(L)[m]
        q = V3.rounded(pts, 9)
        for i, (u, v) in enumerate(zip(q[:-1], q[1:])):
            if np.linalg.norm(v - u) > 0.05:
                cyl(f"cable_{m}.{i}", u, v, d, "#3b82d6" if m == "rx" else "#e08a1e")
    box("electronics_box", *BOX, "#e3d24b")
    lathe_runs = load("scanner_head")["cables"]
    for n, g, s, z, d, _ in SX.GLANDS:                 # its glands; the outgoing cables on the lathe's way to its chain
        y = SX.Y1 if s > 0 else SX.Y1 - SX.WID
        tip = y + s * (g["length"] - g["thread"])
        cyl(f"box_gland_{n}", (SX.AX, y + s * 0.05, z), (SX.AX, tip, z), g["af"] / np.cos(np.pi / 6), "#222222")
        if n in ("chain", "usb"):
            way = [[(p[0], -p[2], p[1]), r] for p, r in lathe_runs[f"scan_cable_{n}"]["path"]]       # machine -> head
            way[0][0], way[1][0] = (SX.AX, tip, z), (SX.AX, way[1][0][1], z)                         # from our gland
            q = V3.rounded([(p, r or None) for p, r in way], 9)
            for i, (u, v) in enumerate(zip(q[:-1], q[1:])):
                if np.linalg.norm(v - u) > 0.05:
                    cyl(f"chain_cable_{n}.{i}", u, v, d, "#7a7f86")
    y, t, x = V3.BRIDGE["y"], V3.BRIDGE["t"], V3.BRIDGE["post"]
    box("bridge_new", (V3.BRIDGE_END, y[0], V3.BRIDGE["top"] - t), (x, y[1], V3.BRIDGE["top"]), "#8a5fb0")
    return out


def script(pose, z0, E, S, mine):
    """Commands of one pose. Built one after the other: the lathe's scene keeps module state."""
    from sclib import mat
    zb = z0 - E.M.BEAM_D
    parts = [p for p in E.scene(pose) if not of_head(p[0])]
    place = mat(np.eye(3), (0, 0, zb))
    ours = [(n, P, place, "scanner_new") for n, P in mine]
    cmds = S.scene_cmds(parts + ours, 0) + [{"command": "inspect.interference", "params": {
        "bodies": [p[0] for p in ours], "against": [p[0] for p in parts], "budget_s": 600}}]
    return pose, cmds, {p[0] for p in ours}


def check(job):
    """Overlaps of our bodies with the lathe in one pose: {(ours, lathe part): mm3}."""
    pose, cmds, names = job
    f = os.path.join(V3.TMP, f"cable_lathe_{pose}.json")
    r = V3.sclib.run_script(cmds, f, results=True)
    r = r[-1] if isinstance(r, list) else r["results"][-1]
    if "interferences" not in r or r.get("budget_exceeded") or r.get("truncated"):
        raise SystemExit(f"{pose}: overlap check did not finish")
    out = {}
    for x in r["interferences"]:
        a, b = (x["a"], x["b"]) if x["a"] in names else (x["b"], x["a"])
        k = (a.split(".")[0], b)
        out[k] = out.get(k, 0.0) + x["volume_mm3"]
    return {k: round(v, 1) for k, v in out.items() if v >= 1.0}


def poses(E):
    M = E.M                                           # tool plane of each pose, as enclosure.scene
    return {"cut": 124.0, "bore": 124.0, "scan": 114.0 + M.BEAM_D, "master": -8.0 + M.BEAM_D, "tailstock": M.TS_TOOL, "chuck": 86.0}


def sweep(E, mine):
    """Overlaps of our bodies with the ring that the disc, all tools and the longest boring bars sweep in one full
    turn of the lifted turret, at both ends of the slide's way: {pose: {(ours, "swept"): mm3}}."""
    from design import concept as C, fit as F
    from turret.meshfit import meshes, overlaps
    disc = {p.name if p.name.startswith("turret_") else f"turret_{p.name}" for p in F.T.groups()[0]}
    xa, out = C.X_TIP[1] + F.T.P["tip_r"], {}
    solid = meshes([(n, P, None, "scanner_new") for n, P in mine], F.CHORD)
    for pose, (_, z0) in C.SWING.items():
        on = [p for p in E.scene(pose) if p[3] == "turret" and (p[0] in disc or p[0].startswith("tool_"))]
        solid["swept"] = F.turning([(n, P, C.compose(C.mat(None, (-xa, 0, -z0)), A), g) for n, P, A, g in on])
        at = [(n, P, C.mat(None, (0, 0, z0 - E.M.BEAM_D)), "scanner_new") for n, P in mine]
        r = overlaps(at + [("swept", None, C.mat(None, (xa, 0, z0)), "turret")], solid)
        out[pose] = {}
        for a, b, v in (q[:3] for q in r):
            if "swept" in (a, b):
                k = ((b if a == "swept" else a).split(".")[0], "swept")
                out[pose][k] = round(out[pose].get(k, 0.0) + v, 1)
    return out


def main(render=True):
    E, S = lathe()
    from sclib import mat
    L = V3.layout()
    mine = bodies(E, L)
    os.makedirs(V3.TMP, exist_ok=True)
    P = poses(E)
    jobs = [script(k, z, E, S, mine) for k, z in P.items()]
    with ThreadPoolExecutor(3) as ex:
        res = dict(zip(P, ex.map(check, jobs)))
    res |= sweep(E, mine)
    rep = dict(note="overlaps (mm3) of the scanner's envelopes with IntuiLATHE's design in each pose; model against model. "
               "SolidCraft, and meshes for the space the turning turret sweeps (swing, swing_master)",
               overlaps={k: [dict(ours=a, lathe=b, mm3=v) for (a, b), v in sorted(r.items())] for k, r in res.items()},
               cable_length_mm={m: round(V3.run_length(p)) for m, (d, p) in V3.cable_runs(L).items()})
    rep["unexplained"] = [dict(pose=k, **x) for k, r in rep["overlaps"].items() for x in r]
    with open(os.path.join(V3.CAD, "reports", "cable_lathe.json"), "w") as f:
        json.dump(rep, f, indent=1)
    if render:
        hide = ("enclosure", "drive", "motors", "cover")
        zb = P["scan"] - E.M.BEAM_D
        parts = [p for p in E.scene("scan") if not of_head(p[0]) and p[3] not in hide and "wall" not in p[0] and "bay" not in p[0]]
        cm = S.scene_cmds(parts + [(n, q, mat(np.eye(3), (0, 0, zb)), "scanner_new") for n, q in mine], 45)
        V3.shot(cm, "tls2v3_lathe_cables", CAM, 1700, 1100)
    return rep


CAM = {"target": [165, 25, 40], "yaw": 0.7, "pitch": 0.5, "distance": 740, "fov": 0}

if __name__ == "__main__":
    r = main("--no-render" not in sys.argv)
    print(json.dumps({k: r[k] for k in ("overlaps", "unexplained", "cable_length_mm")}, indent=1))
