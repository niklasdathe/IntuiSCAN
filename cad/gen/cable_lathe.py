#!/usr/bin/env python3
"""The scanner's glands, cables and electronics box inside the IntuiLATHE model (issues #126, #128).

    INTUILATHE=/path/to/intuilathe python3 cad/gen/cable_lathe.py [--no-render]

Needs a checkout of github.com/niklasdathe/IntuiLATHE and its Python packages (gmsh). Builds the lathe
in each of its poses, puts the outside cable runs of cad/gen/tls2v3.py (as cylinders of the largest cable
diameter along the rounded path), the glands, both module envelopes and the box envelope into it, and
asks SolidCraft for overlaps. Writes cad/reports/cable_lathe.json and docs/figures/cad/tls2v3_lathe_cables.png.

Frame: the head stands on the lathe as it is built, arms back beside the headstock:
machine X = x, machine Y = z, machine Z = beam plane - y. That is a rotation (determinant +1). The lathe
model draws the head as its mirror image (machine X = -x), which no copy of the built head can take up.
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
REPLACED = ("scan_rx", "scan_tx", "scan_gland", "scan_beam", "scan_bridge")
BOX = SX.ENVELOPE                                            # electronics box (issue #128), head frame
# What the lathe has to change for this layout; its overlaps stay in the report
CHANGES = {"wall_left": "the pocket for the receiver's rear end moves to the other side of the headstock",
           "scan_foot": "15 mm wider (machine X to 230), so the electronics box can stand on it",
           "scan_bridge": "ends at x -158 instead of -170, so the LED cable can turn onto it"}


def lathe():
    sys.path.insert(0, os.path.join(LATHE, "mechanics"))
    sys.modules.pop("design", None)                    # the sensor board module has the same name
    from design import enclosure
    from intuilathe import scene
    return enclosure, scene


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
    for n, g, s, z, d, _ in SX.GLANDS:                 # its glands; the chain cables with their first bend, 5 x d, downwards
        y = SX.Y1 if s > 0 else SX.Y1 - SX.WID
        tip = y + s * (g["length"] - g["thread"])
        cyl(f"box_gland_{n}", (SX.AX, y + s * 0.05, z), (SX.AX, tip, z), g["af"] / np.cos(np.pi / 6), "#222222")
        if s < 0:
            R = V3.BEND_FIXED * d
            q = V3.rounded([((SX.AX, tip, z), None), ((SX.AX, tip - R - 1.0, z), R), ((SX.AX, tip - R - 1.0, z - R - 1.0), None)], 9)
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
    parts = [p for p in E.scene(pose) if p[0] not in REPLACED[:4]]
    place = mat(np.eye(3), (0, 0, zb))
    ours = [(n, P, place, "scanner_new") for n, P in mine if n != "bridge_new"]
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
    rep = dict(note="SolidCraft overlaps (mm3) of the scanner's envelopes with IntuiLATHE's design in each pose; model against model",
               overlaps={k: [dict(ours=a, lathe=b, mm3=v) for (a, b), v in sorted(r.items())] for k, r in res.items()},
               lathe_changes_needed=CHANGES,
               cable_length_mm={m: round(V3.run_length(p)) for m, (d, p) in V3.cable_runs(L).items()})
    rep["unexplained"] = [dict(pose=k, **x) for k, r in rep["overlaps"].items() for x in r if x["lathe"] not in CHANGES]
    with open(os.path.join(V3.CAD, "reports", "cable_lathe.json"), "w") as f:
        json.dump(rep, f, indent=1)
    if render:
        hide = ("enclosure", "drive", "motors", "cover")
        zb = P["scan"] - E.M.BEAM_D
        parts = [p for p in E.scene("scan") if p[0] not in REPLACED and p[3] not in hide and "wall" not in p[0] and "bay" not in p[0]]
        cm = S.scene_cmds(parts + [(n, q, mat(np.eye(3), (0, 0, zb)), "scanner_new") for n, q in mine], 45)
        V3.shot(cm, "tls2v3_lathe_cables", CAM, 1700, 1100)
    return rep


CAM = {"target": [165, 25, 40], "yaw": 0.7, "pitch": 0.5, "distance": 740, "fov": 0}

if __name__ == "__main__":
    r = main("--no-render" not in sys.argv)
    print(json.dumps({k: r[k] for k in ("overlaps", "unexplained", "cable_length_mm")}, indent=1))
