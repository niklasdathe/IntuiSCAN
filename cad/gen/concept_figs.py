"""Renders of the housing concepts (cad/gen/concepts.py) with SolidCraft.

    python3 cad/gen/concept_figs.py            # docs/figures/concepts/*.png

The concept bodies are drawn from the same prisms the concept study voxelises; the optics are
the bought parts of tls2v2.modules (collimator and slit moved by concepts.TX_SHIFT).
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import sclib                      # noqa: E402
from sclib import Part, emit, mat  # noqa: E402
import tls2 as t1                 # noqa: E402
import tls2v2 as T                # noqa: E402
import concepts as K              # noqa: E402
import dfm                        # noqa: E402

FIG = os.path.join(t1.ROOT, "docs", "figures", "concepts")
TMP = t1.TMP

COL = {"tube": ("#9aa3ae", 0.35), "plate": ("#6f7b8a", 1.0), "lid": ("#9aa3ae", 0.35), "cap": ("#8e98a5", 0.55),
       "hold": ("#4f7fb8", 1.0), "bracket": ("#5b6470", 1.0)}


def style(part):
    for k, v in COL.items():
        if k in part:
            return v
    return ("#7b8492", 1.0)


def concept_parts(C, flip=False):
    """{part: Part} from the concept prism log (grouped by the name before ':')."""
    parts = {}
    for name, ents in C.log.items():
        base = name.split(":")[0] + ("_" + name.split(":")[1] if ":" in name else "")
        P = parts.setdefault(base, Part("c_" + base, kind="machined", material="aluminium"))
        for pts, a, b, op in ents:
            pts = np.asarray(pts, float)
            o = "cut" if op.endswith("cut") else "join"
            if op.startswith("xz"):
                y0, y1 = (-b, -a) if flip else (a, b)
                dfm.rprism_y(P, pts, y0, y1, [0] * len(pts), op=o)
            else:
                q = pts * [1, -1] if flip else pts
                if flip:
                    q = q[::-1]
                dfm.rprism_z(P, q, a, b, [0] * len(q), op=o)
    return parts


def bracket_parts(L, flip=False, dy=0.0, zbot=None):
    out = []
    for s, nm in ((1, "pos"), (-1, "neg")):
        P = Part(f"c_bracket_{nm}", kind="machined", material="aluminium 6082")
        z0 = L.zt0
        if zbot:
            L.zt0 = zbot["rx" if s > 0 else "tx"]
        shapes = K.bracket(L, s)
        L.zt0 = z0
        for sh in shapes:
            if sh[0] == "box":
                lo, hi = list(sh[1]), list(sh[2])
                lo[1] += dy
                hi[1] += dy
                if flip:
                    lo[1], hi[1] = -hi[1], -lo[1]
                P.box(lo, hi)
            else:
                k, pts, y0, y1 = sh
                y0, y1 = y0 + dy, y1 + dy
                if flip:
                    y0, y1 = -y1, -y0
                dfm.rprism_y(P, np.asarray(pts, float), y0, y1, [0] * len(pts), op="cut" if k == "xzcut" else "join")
        out.append(P)
    return out


def optics(L):
    """Bought optics of tls2v2.modules, the illuminator collimator and slit moved for the window."""
    H = T.modules(L)
    keep = ("L1_", "L2_", "mirror_rx", "mirror_tx", "stop_foil", "sensor_board", "col_a", "col_b",
            "slit_foil", "diffuser", "led_heatsink")
    out = []
    for n, P, M, g in H:
        if not any(k in n for k in keep) or "backer" in n:
            continue
        M = np.array(M, float).copy()
        if "col_" in n:
            M[0, 3] -= K.TX_SHIFT
        if any(k in n for k in ("slit_foil", "diffuser", "led_heatsink")):
            M[1, 3] += K.TX_SHIFT
        out.append((n, P, M))
    for s in (1, -1):              # windows at |x| = XW + wall
        w = Part(f"c_window_{'rx' if s > 0 else 'tx'}", kind="bought", color="#cfe7f5", opacity=0.5, material="window 64 x 24 x 2")
        x0 = K.XW + K.TUBE[2]
        a, b = sorted((s * x0, s * (x0 + 2.0)))
        w.box([a, -12.0, L.za - 32.0], [b, 12.0, L.za + 32.0])
        out.append((w.name, w, mat()))
    return out


def shoot(name, items, cam, w=1600, h=1000):
    cm = []
    for n, P, M, col, op in items:
        cm += emit(P, n, M, color=col, opacity=op)
    sp = os.path.join(TMP, f"rc_{name}.json")
    os.makedirs(TMP, exist_ok=True)
    with open(sp, "w") as f:
        json.dump({"commands": cm}, f)
    os.makedirs(FIG, exist_ok=True)
    out = os.path.join(FIG, name + ".png")
    sclib.snapshot(sp, out, w, h, camera=cam)
    if os.path.getsize(out) > 380 * 1024:
        from PIL import Image
        Image.open(out).convert("RGB").quantize(colors=256, dither=Image.Dither.NONE).save(out, optimize=True)
    print("render", out, os.path.getsize(out) // 1024, "kB")


def cam(t, yaw, pitch, dist):
    return {"target": list(t), "yaw": yaw, "pitch": pitch, "distance": dist, "fov": 0}


def cartridge_lathe(beam_z):
    """The lathe thread's single-plate layout (provisional, 2026-12-21) in module coordinates
    for a beam plane at their Z = beam_z: cartridge D110 (Z -152..-20), belt guard X/Y +-45
    (Z -215..-184), cradle X +-75 at the bed face (Y -145) to +-32 at Y -47 (Z -158..-20),
    chuck D100 (Z 0..62, jaws to 84), master land D96 (Z -12..-4). Their (X, Y) = x e_b + z e_r
    with e_r at 60 deg from +X (the scanned radius), e_b = e_r turned by -90 deg."""
    er = np.array([np.cos(np.pi / 3), np.sin(np.pi / 3)])
    eb = np.array([er[1], -er[0]])

    def to_mod(XY):
        XY = np.asarray(XY, float)
        return np.c_[XY @ eb, XY @ er]
    out = []

    def cyl(nm, D, z0, z1, col, op):
        P = Part(nm, kind="lathe", color=col, opacity=op)
        P.cyl([0, z0 - beam_z, 0], [0, 1, 0], D, z1 - z0)
        out.append((nm, P, mat(), col, op))

    def prism(nm, XY, z0, z1, col, op):
        P = Part(nm, kind="lathe", color=col, opacity=op)
        q = to_mod(XY)
        dfm.rprism_y(P, q, z0 - beam_z, z1 - beam_z, [0] * len(q))
        out.append((nm, P, mat(), col, op))
    cyl("lt_cartridge", 110.0, -152.0, -20.0, "#9aa0a8", 0.35)
    cyl("lt_land", 96.0, -12.0, -4.0, "#4f7fb8", 0.9)
    cyl("lt_chuck", 100.0, 0.0, 62.0, "#d08a2e", 0.85)
    prism("lt_belt_guard", [(-45, -45), (45, -45), (45, 45), (-45, 45)], -215.0, -184.0, "#9aa0a8", 0.35)
    prism("lt_cradle", [(-75, -145), (75, -145), (32, -47), (-32, -47)], -158.0, -20.0, "#9aa0a8", 0.35)
    return out


def main():
    L = K.layout()
    opt = optics(L)
    B = [P for P in T.beams(L) if P.name == "beam_chief"]
    zb = T.V(L.p["beam_plane_rest_z_mm"])
    for key in [k for k in ("K1", "K1s", "K3", "K2") if k in sys.argv[1:] or len(sys.argv) == 1]:
        L = K.layout()
        C = K.build(key, L)
        if key == "K1s":       # collimator strips cut to COL_CROP along the field
            import copy
            opt_k = []
            for n, P, M in opt:
                if "col_" in n:
                    P = copy.deepcopy(P)
                    hc = K.COL_CROP / 2
                    P.box([-500, -500, hc], [500, 500, 200], op="cut")
                    P.box([-500, -500, -200], [500, 500, -hc], op="cut")
                opt_k.append((n, P, M))
        else:
            opt_k = opt
        cp = concept_parts(C)
        items = [(n, P, mat()) + style(n) for n, P in cp.items()]
        items += [(P.name, P, mat(), "#5b6470", 1.0) for P in bracket_parts(L, zbot=C.zbot)]
        items += [(n, P, M, None, None) for n, P, M in opt_k]
        items += [(P.name, P, mat(), "#d0312d", 1.0) for P in B]
        shoot(f"{key}_iso", items, cam([0, 70, 0], 0.75, 0.55, 620))
    # folded back toward the headstock: ModuLathe at the plate-land scan and the lathe
    # thread's cartridge layout at its master-land scan (beam Z -8)
    if "fold" not in sys.argv[1:] and len(sys.argv) > 1:
        return
    L = K.layout()
    C = K.build("K1s", L)
    cp = concept_parts(C, flip=True)
    fold = [(n, P, mat()) + style(n) for n, P in cp.items()]
    fold += [(P.name, P, mat(), "#5b6470", 1.0) for P in bracket_parts(L, flip=True, zbot=C.zbot)]
    mods = [(n, P, mat()) + style(n) for n, P in cp.items()]
    shoot("K1_folded_cartridge", mods + cartridge_lathe(-8.0), cam([0, -90, -10], 2.2, 0.45, 700), w=1700, h=1100)
    shoot("K1_folded_cartridge_end", mods + cartridge_lathe(-8.0), cam([0, -90, -10], 0.0, 0.0, 600), w=1400, h=1000)
    LT = [x for x in t1.lathe(L, plate=T.V(L.q["ref_plate_mm"])) if x[0] != "lathe_chuck125"]
    zp = min(float(z) for z in T.V(L.q["ring_scan_z_mm"]))
    lat = []
    for n, P, g in LT:
        if g in ("static", "spindle", "work", "tailstock"):
            if n == "work_d100":
                continue
            lat.append((n, P, t1.shift(-zp), "#d08a2e" if "chuck" in n else "#9aa0a8", 0.85 if "chuck" in n else 0.25))
        elif g in ("carriage_z", "cross_slide_x"):
            lat.append((n, P, t1.shift(-zb), "#9aa0a8", 0.2))
    shoot("K1_folded_modulathe", fold + lat, cam([0, -90, -30], 0.75, 0.5, 900), w=1700, h=1100)


if __name__ == "__main__":
    main()
