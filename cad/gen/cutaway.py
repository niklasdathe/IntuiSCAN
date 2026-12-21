#!/usr/bin/env python3
"""Cutaway renders of the TLS-2 v2.3 head with the whole light path (README figures).

python3 cad/gen/cutaway.py

Writes docs/figures/cad/tls2v2_cutaway.png (source to stop, seen from -x, -y, above) and
tls2v2_cutaway_rx.png (L1 to sensor, seen from +x, -y, above). No title or labels.

Each view removes the material between the camera and the beam sheet down to 3 mm above the
tray floor: the line legs (sheet in the x-z plane at y = 0) on their y < 0 side, a fold arm
(sheet in the y-z plane at x = fold) on the side facing that view's camera. Glass, mirrors,
foils, sensor and source stay whole. The mirror backers and the slit and stop foils sit between
the camera and the beam at the folds and the stop, so they are drawn see-through (opacity 0.3).

The beam is tls2v2.beams (ray-trace envelopes from cad/reports/tls2_layout.json) plus the
two pieces it leaves out, so the path is continuous from slit to sensor:
- through L1: from its first vertex to the start of the converging cone, full field height;
- through L2: between the two elements, the image-side field height.
The figure is an illustration: the sheet is drawn ±1.25 mm thick where the traced rays use
±0.4 mm (docs/optics/strip-lenses.md).
"""
from __future__ import annotations

import copy
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import sclib  # noqa: E402
import tls2 as t1  # noqa: E402
import tls2v2 as T  # noqa: E402
from sclib import Part, emit, mat  # noqa: E402
from tls2 import V  # noqa: E402

FIG = T.FIG
TMP = T.TMP
W_PX, H_PX = 1800, 1000
CUT_KEEP_FLOOR = 3.0    # tray floor left under the cut (mm above the tray bottom)
BIG = 900.0
GHOST = ("tls2v2_mirror_backer_tx", "tls2v2_mirror_backer_rx", "tls2v2_stop_foil", "tls2v2_slit_foil")
SHEET = 1.25            # drawn half thickness, as tls2v2.beams


def cut(P: Part, boxes):
    Q = copy.deepcopy(P)
    for lo, hi in boxes:
        Q.box(lo, hi, op="cut")
    return Q


def cuts_tx_view(L, z0):
    """Camera at -x, -y: line legs y < 0, both arms on their -x side (y > 0)."""
    return [([-BIG, -BIG, z0], [BIG, 0.0, BIG]),
            ([-BIG, 0.0, z0], [L.sf_tx, BIG, BIG]),
            ([0.0, 0.0, z0], [L.sf_rx, BIG, BIG])]


def cuts_rx_view(L, z0):
    """Camera at +x, -y: line legs y < 0, the rx arm on its +x (outer) side."""
    return [([-BIG, -BIG, z0], [BIG, 0.0, BIG]),
            ([L.sf_rx, 0.0, z0], [BIG, BIG, BIG])]


def beams(L):
    out = []
    for P in T.beams(L):
        P.opacity = 0.42 if P.name != "beam_chief" else 1.0
        out.append(P)
    za = L.za
    fld = L.field[1] - L.field[0]
    # through L1 (tls2v2.beams: object sheet ends at L1's first vertex, cone starts at its last)
    p = Part("beam_L1", kind="beam", color="#38c172", opacity=0.42)
    p.box([L.L1[0][0], -SHEET, za - (fld + 1.0) / 2], [L.L1[1][2], SHEET, za + (fld + 1.0) / 2])
    out.append(p)
    # through L2 (rx_l2 ends at L2's first vertex, rx_image starts at its last), in the arm
    d2 = fld * abs(L.m) + 1.0
    fr = L.sf_rx
    p = Part("beam_L2", kind="beam", color="#38c172", opacity=0.42)
    p.box([fr - SHEET, L.L2[0][0] - fr, za - d2 / 2], [fr + SHEET, L.L2[1][2] - fr, za + d2 / 2])
    out.append(p)
    return out


def scene(L, H, B, zb, boxes):
    z0 = L.zt0 + CUT_KEEP_FLOOR
    items = []
    for n, P, M, g in H:
        if n.endswith(("_tray", "_cover", "_gasket")):
            P = cut(P, boxes(L, z0))
        if n in GHOST:
            P = copy.deepcopy(P)
            P.opacity = 0.3
        items.append((n, P, t1.world(M, zb)))
    for P in B:
        items.append((P.name, P, t1.world(mat(), zb)))
    return items


def shoot(items, cam, name):
    cm = []
    for n, P, M in items:
        cm += emit(P, n, M)
    os.makedirs(TMP, exist_ok=True)
    sp = os.path.join(TMP, f"r_{name}.json")
    with open(sp, "w") as f:
        json.dump({"commands": cm}, f)
    out = os.path.join(FIG, name + ".png")
    sclib.snapshot(sp, out, W_PX, H_PX, camera=cam)
    if os.path.getsize(out) > 380 * 1024:
        from PIL import Image
        Image.open(out).convert("RGB").quantize(colors=256, dither=Image.Dither.NONE).save(out, optimize=True)
    print("render", out, os.path.getsize(out) // 1024, "kB")


def main():
    L = T.Lay2()
    zb = V(L.p["beam_plane_rest_z_mm"])
    H = T.modules(L)
    B = beams(L)
    os.makedirs(FIG, exist_ok=True)
    shoot(scene(L, H, B, zb, cuts_tx_view),
          {"target": [12.0, zb + 45.0, 12.0], "yaw": 0.55, "pitch": 0.5, "distance": 380, "fov": 0},
          "tls2v2_cutaway")
    shoot(scene(L, H, B, zb, cuts_rx_view),
          {"target": [L.sf_rx - 40.0, zb + 55.0, 15.0], "yaw": -0.75, "pitch": 0.5, "distance": 290, "fov": 0},
          "tls2v2_cutaway_rx")


if __name__ == "__main__":
    main()
