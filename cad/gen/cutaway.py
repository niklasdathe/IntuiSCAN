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

The light is drawn from real rays traced with sim/optics/raytrace.py (vector Snell's law at
every window and lens surface, Hecht, Optics 5th ed. 4.4), on the TLS-2e configuration that
cad/gen/tls2_layout.py traces for the CAD, so each sheet bends where the rays bend at a glass
surface. Envelopes: the lowest and highest ray at each path position.
- Transmitter: slit edges and centre to the whole field (diverging, then collimated).
- A Ø50 part on the spindle axis blocks every ray below its top edge, so the receiver carries
  only the light from object points X = 25 ... 52.75 mm, through the stop edges and centre.
  The shadow follows from the trace: at the stop the lit bundle is X 23.20 ... 23.80 (the 0.6 mm
  stop), on the sensor 8.9 ... 22.78, and 22.78 is the paraxial image of the edge,
  X_axis + m (25 - X_axis) = 23.5 - 0.496 * 1.5 = 22.76.
Geometric optics only: diffraction at the edge is not drawn. The sheet is drawn ±1.25 mm thick;
the traced rays lie in the Z = 0 plane (docs/optics/strip-lenses.md uses ±0.4 mm).
"""
from __future__ import annotations

import copy
import json
import os
import sys

import numpy as np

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


WORK_D = 50.0           # illustrated part on the spindle axis (owner, 2026-12-21)


def _cfgs():
    """The TLS-2e receiver and transmitter exactly as cad/gen/tls2_layout.py traces them."""
    import yaml
    sys.path.insert(0, T.ROOT)
    from sim.optics import designs as dz
    from sim.optics import transmitter as txm
    from sim.optics.studies import compact as cp
    from sim.optics.studies import short_path as sp

    v = lambda n: n["value"] if isinstance(n, dict) else n
    cad = yaml.safe_load(open(os.path.join(T.ROOT, "cad", "gen", "cad_params.yaml")))["tls2"]
    c = cp.make_cfg(sp.CANDIDATES[sp.PROPOSED])
    S = dz.TracedReceiver(None, cfg=c)
    col = cad["collimator"]
    t = copy.deepcopy(txm.TX_DESIGN)
    t["X_axis"], t["lam_um"] = c["X_axis"], c["lam_um"]
    t["collimator"].update(kind="bcx_pair", f=v(col["f_pair_mm"]), tc=v(col["center_thickness_mm"]),
                           y=70.0, pair_gap=v(col["vertex_gap_mm"]))
    return S, t, txm


def traced_rays(L):
    """Real rays (Snell's law at every lens and window surface, sim/optics/raytrace.py) as
    (s, X) polylines along the unfolded path: s = path coordinate (object plane 0, CAD local x
    before the folds), X = height above the spindle axis (CAD local z).

    Transmitter: from the source slit edges and centre (CAD slit width L.src_ap) to object points
    over the field, traced in reverse like sim/optics/transmitter.py, source placed at the layout's
    matched distance. Receiver: object points above the part's top edge (the part shadows the rest)
    through the stop edges and centre to the sensor. Geometric optics: edge diffraction is not drawn.
    """
    sys.path.insert(0, T.ROOT)
    from sim.optics import raytrace as rt
    S, t, txm = _cfgs()
    T0 = txm.Transmitter(t)
    shift = T0.b["source_shift"] + (abs(L.s_src) - abs(float(T0.sys.surfaces[-1].origin[1])))
    TX = txm.Transmitter(t, source_shift=shift)
    i_src = len(TX.sys.surfaces) - 1
    lo, hi = L.field
    Xt = np.linspace(lo, hi, 31)
    P0 = np.stack([Xt, 0 * Xt, 0 * Xt], 1)
    tx = []
    for a in (-L.src_ap / 2, 0.0, L.src_ap / 2):
        D = TX.sys.aim(P0, np.tile([a, 0.0], (len(P0), 1)), i_src)
        _, h = TX.sys.trace(rt.Rays.make(P0, D), clip=False, history=True)
        H = np.stack(h, 1)                       # (N, surfaces+1, 3)
        tx += [(H[k, ::-1, 1], H[k, ::-1, 0]) for k in range(len(P0))]
    r = WORK_D / 2
    Xr = np.linspace(r, hi, 25)
    P0 = np.stack([Xr, 0 * Xr, 0 * Xr], 1)
    sh = S.stop_half[0]
    D, PP = S.rays_through_stop(P0, np.array([[-sh, 0.0], [0.0, 0.0], [sh, 0.0]]))
    _, h = S.sys.trace(rt.Rays.make(PP, D.reshape(-1, 3)), clip=False, history=True)
    H = np.stack(h, 1)
    rx = [(H[k, :, 1], H[k, :, 0]) for k in range(len(PP))]
    return tx, rx


def envelope(rays, s0, s1, step=0.1):
    """Closed (s, X) outline of a bundle between s0 and s1: lowest and highest ray at each s."""
    from shapely.geometry import Polygon
    s = np.linspace(s0, s1, max(2, int(round((s1 - s0) / step)) + 1))
    Z = np.array([np.interp(s, ys, xs) for ys, xs in rays])
    pts = list(zip(s, Z.min(0))) + list(zip(s[::-1], Z.max(0)[::-1]))
    return list(Polygon(pts).simplify(0.003).exterior.coords)[:-1]


def beams(L):
    """Light sheets from the traced rays, ±SHEET thick, one prism per straight path section."""
    tx, rx = traced_rays(L)
    s_img = L.s["sensor"] - 1.0                  # stop at the sensor board face, as tls2v2.beams
    out = []

    def sheet(name, pts, origin, xdir):
        p = Part("beam_" + name, kind="beam", color="#38c172", opacity=0.42, material="traced beam")
        p.prism(origin, xdir, [0, 0, 1], pts, 2 * SHEET)
        out.append(p)
    sheet("tx_arm", envelope(tx, L.s_src, L.sf_tx), [L.sf_tx + SHEET, L.sf_tx, 0], [0, -1, 0])
    sheet("tx_line", envelope(tx, L.sf_tx, 0.0), [0, SHEET, 0], [1, 0, 0])
    sheet("rx_line", envelope(rx, 0.0, L.sf_rx), [0, SHEET, 0], [1, 0, 0])
    sheet("rx_arm", envelope(rx, L.sf_rx, s_img), [L.sf_rx - SHEET, -L.sf_rx, 0], [0, 1, 0])
    w = Part("work_d50", kind="beam", color="#c9a86a", material="illustration")
    w.cyl([0, -55, 0], [0, 1, 0], WORK_D, 110)
    out.append(w)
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
