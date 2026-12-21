#!/usr/bin/env python3
"""TLS-2 v2 head: two machinable modules with strip lenses and adjustable mounts (issue #32).

python3 cad/gen/tls2v2.py [--no-render]

Writes cad/sc/tls2v2_head.sc, cad/step/tls2v2_head.step, cad/stl/tls2v2_*.stl,
cad/reports/interference_tls2v2.json, docs/cad/tls2v2.md and docs/figures/cad/tls2v2_*.png.
Optics from cad/reports/tls2_layout.json (cad/gen/tls2_layout.py); mechanics from the
`tls2` and `tls2v2` sections of cad_params.yaml.

Frames as cad/gen/tls2.py: local x = unfolded path across the bed, y = machine Z minus the
beam plane, z = up (-Y_m) with the spindle axis at z = 0; world = local + (0, beam plane, 0).

Design for 3-axis milling (and printing the same files):
- base plates: 2D outline, through holes and slots, all from the top;
- clamshell lens holders: two halves split on the beam plane; every pocket is milled into the
  parting face, so one setup per half (the M4 holes in the bottom face are a second setup);
- mirror mounts: a 2D outline extruded vertically; the three push-pull holes are horizontal
  (second setup on the 45 deg face);
- L-brackets for stop, sensor and source: foot + upright, holes and slots from two faces.
Inside corners are modelled sharp; mill them with R >= 3 (6 mm end mill) and relieve the
glass corners in the pockets (dog-bone) when machining.
"""
from __future__ import annotations

import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import sclib  # noqa: E402
import tls2 as t1  # noqa: E402
from sclib import EPS, Part, emit, mat  # noqa: E402
from tls2 import V, contact_x, mirror_frame, prism_z, rect, strip  # noqa: E402

ROOT = t1.ROOT
CAD = t1.CAD
FIG = t1.FIG
TMP = t1.TMP
SQ2 = math.sqrt(2.0)
AL = "aluminium 6082 (machined) / PETG (prototype print)"


class Lay2(t1.Lay):
    def __init__(self):
        super().__init__()
        q = self.cad["tls2v2"]
        self.q = q
        self.sf_rx = V(q["fold_rx_y_mm"])
        self.sf_tx = V(q["fold_tx_y_mm"])
        self.y_pix = self.s["sensor"] - self.sf_rx
        self.y_stop = self.s["stop"] - self.sf_rx
        self.y_srcA = self.sf_tx - self.s_src
        self.w75 = V(q["strip_w75_mm"])
        self.w40 = V(q["strip_w40_mm"])
        self.win = tuple(V(q["window_mm"]))
        self.mir = tuple(V(q["mirror_mm"]))
        self.zp0, self.zp1 = V(q["plate_z_mm"])
        self.wall = V(q["holder_wall_mm"])
        self.pc = V(q["pocket_clear_mm"])
        tr = q["travel_mm"]
        self.tr = {k: V(v) for k, v in tr.items()}
        self.bed = V(q["print_bed_mm"])


# -------------------------------------------------------------------------------------------
# glass
# -------------------------------------------------------------------------------------------
def strip_lens(name, el, D, w, note):
    """The centred strip |y| <= w/2 of a round lens built along +x (tls2.lens)."""
    P = t1.lens(name, el, D, note)
    x0, x1 = min(el[0], el[2]) - 5, max(el[0], el[2]) + 5
    P.box([x0, w / 2, -D], [x1, D, D], op="cut")
    P.box([x0, -D, -D], [x1, -w / 2, D], op="cut")
    P.material = f"{note}, centred strip {D:g} x {w:g} cut on a wet diamond saw, edges matte black"
    return P


def lens_profile(el, D, pc, n=14):
    """Section of a lens element in (x, z) about its axis, grown by pc: polygon."""
    x1, R1, x2, R2 = el
    r = D / 2 + pc
    zs = np.linspace(-r, r, 2 * n + 1)
    rr = np.minimum(np.abs(zs), D / 2)
    front = [(contact_x(x1, R1, float(a), 1) - pc, float(z)) for a, z in zip(rr, zs)]
    back = [(contact_x(x2, R2, float(a), -1) + pc, float(z)) for a, z in zip(rr, zs)]
    return front + back[::-1]


# -------------------------------------------------------------------------------------------
# clamshell lens holders (beam line: parting plane y = 0; arm: parting plane x = fold)
# -------------------------------------------------------------------------------------------
def clamshell(L: Lay2, name, side, x0, x1, els, D, w, ch, z1, win=None, baffle=None, arm=False):
    """One half of a holder, in the holder's own frame: path coordinate along +x, parting plane
    y = 0, half on y < 0 (side 'a') or y > 0 ('b'). Placement turns it onto the arm if needed.
    els: lens elements on the path; ch: beam channel half height; win: (x_face, t, h, wz)."""
    sg = -1 if side == "a" else 1
    dp = w / 2 + L.pc
    T = max(dp, (win[3] / 2 + L.pc) if win else 0) + L.wall
    P = Part(f"{name}_{side}", kind="printed", color="#4a5260" if side == "a" else "#59616f", material=AL,
             infill="PETG: 6 walls, 40 %", orientation="parting face up (all pockets from this face)",
             notes="stock 12-16 mm plate; pockets from the parting face; 2 x M4 tapped in the bottom (2nd setup); "
                   "4 x M3 clamp the halves")
    za, z0 = L.za, L.zp1
    ya, yb = sorted((0.0, sg * T))
    P.box([x0, ya, z0], [x1, yb, z1])
    # pockets: through-channel, lens sections, window
    def pk(pts, depth):
        P.prism([0, dp, 0] if False else [0, depth, 0], [1, 0, 0], [0, 0, 1], [(x, z + za) for x, z in pts], 2 * depth, op="cut")
    pk(rect(x0 - EPS, x1 + EPS, -ch, ch), dp)
    for el in els:
        pk(lens_profile(el, D, L.pc), dp)
    if win:
        xf, tw, hw, wz = win
        xa, xb = sorted((xf - math.copysign(L.pc, xf), xf + math.copysign(tw + L.pc, xf)))
        pk(rect(xa, xb, -hw / 2 - L.pc, hw / 2 + L.pc), wz / 2 + L.pc)
    if baffle:
        # front wall: slot baffle, baffle mm wide in Z, beam height
        xb0, xb1, bw = baffle
        P.box([xb0 - EPS, -bw / 2, za - ch], [xb1 + EPS, bw / 2, za + ch], op="cut")
    # clamp screws (y) and mounting holes (bottom)
    zc = (z0 + 4.0, z1 - 4.0)
    for xc in (x0 + 4.0, x1 - 4.0):
        for zz in zc:
            P.thru([xc, -T - 1, zz], [0, 1, 0], 3.4, 2 * T + 2)
    for xc in (x0 + 0.3 * (x1 - x0), x0 + 0.7 * (x1 - x0)):
        P.hole([xc, sg * T / 2, z0], [0, 0, 1], 3.3, 10.0)
    P.T = T
    P.mount_x = (x0 + 0.3 * (x1 - x0), x0 + 0.7 * (x1 - x0))
    return P


def rot_arm(L: Lay2):
    """Holder frame (path along +x, parting y = 0) -> rx arm (path along +y, parting x = fold)."""
    R = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]], float)
    return mat(R, (L.sf_rx, 0, 0))


# -------------------------------------------------------------------------------------------
# mirror mounts
# -------------------------------------------------------------------------------------------
def mirror_parts(L: Lay2, side):
    F, n, d = mirror_frame(L, side)
    hm, lm, tm = L.mir
    za = L.za

    def poly(n0, n1, half):
        return [tuple(F + d * a + n * b) for a, b in ((half, n0), (-half, n0), (-half, n1), (half, n1))]
    g = Part(f"tls2v2_mirror_{side}", kind="bought", color="#e8eef5", opacity=0.7,
             material=f"first-surface mirror {hm:g} x {lm:g} x {tm:g} (glued to its backer)")
    prism_z(g, poly(-tm, 0.0, lm / 2), za - hm / 2, za + hm / 2)
    tb = 4.0
    bk = Part(f"tls2v2_mirror_backer_{side}", kind="printed", color="#8e98a5", material=AL, infill="100 %",
              orientation="flat", notes=f"{lm + 4:g} x {hm + 4:g} x {tb:g} plate, 3 x M3 tapped (pivot + 2 push-pull)")
    prism_z(bk, poly(-tm - tb, -tm, lm / 2 + 2), za - hm / 2 - 2, za + hm / 2 + 2)
    gap, tw = 1.5, 10.0
    mb = Part(f"tls2v2_mirror_mount_{side}", kind="printed", color="#6b7380", material=AL, infill="PETG: 50 %",
              orientation="on its base",
              notes="2D outline extruded in z; 3 horizontal holes on the 45 deg face (2nd setup): pivot ball + "
                    "2 push-pull pairs (M3 pull, M3 set-screw push) give +-1 deg tip/tilt")
    n0 = -tm - tb - gap - tw
    n1 = -tm - tb - gap
    prism_z(mb, poly(n0, n1, lm / 2 + 4), L.zp1, za + hm / 2 + 2)
    pts = [(0.0, za + hm / 2 - 6), (-lm / 2 + 4, za - hm / 2 + 6), (lm / 2 - 4, za - hm / 2 + 6)]
    for a, z in pts:
        p = F + d * a + n * (n0 - 1)
        mb.thru([p[0], p[1], z], [n[0], n[1], 0], 3.4, tw + 2)
        q = F + d * a + n * (-tm - tb - 0.5)
        bk.hole([q[0], q[1], z], [-n[0], -n[1], 0], 2.5, 3.5)
    c = F + n * ((n0 + n1) / 2)
    for a in (-lm / 4, lm / 4):
        p = c + d * a
        mb.hole([p[0], p[1], L.zp1], [0, 0, 1], 3.3, 10.0)
    mb.mount_pts = [tuple(c + d * a) for a in (-lm / 4, lm / 4)]
    return g, bk, mb


# -------------------------------------------------------------------------------------------
# L-brackets: stop, sensor, source
# -------------------------------------------------------------------------------------------
def l_bracket(L: Lay2, name, xc, y_face, toward, half_w, z_top, foot_len, hole_d=6.0, notes=""):
    """Upright plate normal to the arm (y) with its working face at y_face, facing `toward`
    (-1: the face looks toward -y), and a foot on the base plate running away from the face."""
    P = Part(name, kind="printed", color="#6b7380", material=AL, infill="PETG: 50 %",
             orientation="on the foot", notes=notes)
    t = 6.0
    ya, yb = sorted((y_face, y_face - toward * t))
    P.box([xc - half_w, ya, L.zp1], [xc + half_w, yb, z_top])
    yf = y_face - toward * t
    fa, fb = sorted((yf, yf - toward * foot_len))
    P.box([xc - half_w, fa, L.zp1], [xc + half_w, fb, L.zp1 + 6.0])
    if hole_d:
        P.thru([xc, ya - 1, L.za], [0, 1, 0], hole_d, t + 2)
    P.foot_y = (fa, fb)
    return P


def plate_slot(P: Part, L: Lay2, x, y, along, travel, d=4.5):
    """Through slot in a base plate for an M4 screw, length 2 travel along `along` ('x'|'y')."""
    p0 = (x - travel, y) if along == "x" else (x, y - travel)
    p1 = (x + travel, y) if along == "x" else (x, y + travel)
    P.slot([0, 0, L.zp0 - EPS], [1, 0, 0], [0, 1, 0], p0, p1, d, L.zp1 - L.zp0 + 2 * EPS)


# -------------------------------------------------------------------------------------------
# modules
# -------------------------------------------------------------------------------------------
def modules(L: Lay2):
    """[(name, Part, M_local, group)] for both modules."""
    out = []
    I = mat()
    za, pc = L.za, L.pc
    wg = L.win
    # ---------------- receiver -------------------------------------------------------------
    x0, x1 = L.xw, L.L1[1][2] + 3.0
    ztop = za + L.D75 / 2 + pc + 7.0
    wz = wg[1]
    els = L.L1
    halves = {}
    for sd in "ab":
        P = clamshell(L, "tls2v2_rx_front", sd, x0, x1, els, L.D75, L.w75, L.bore75 / 2, ztop,
                      win=(L.xw + 2.0, wg[2], wg[0], wz), baffle=(x0, x0 + 2.0, L.tr["baffle_slit_mm"]))
        halves[sd] = P
        out.append((P.name, P, I, "rx"))
    rxT = halves["a"].T
    for k, el in enumerate(els):
        out.append((f"tls2v2_L1_{'ab'[k]}", strip_lens(f"tls2v2_L1_{'ab'[k]}", el, L.D75, L.w75, "K9 PCX D75 f200"),
                    mat(None, (0, 0, za)), "optics"))
    W = Part("tls2v2_window_rx", kind="bought", color="#cfe8f0", opacity=0.35, material=f"float glass {wg[0]:g} x {wg[1]:g} x {wg[2]:g}")
    W.box([L.xw + 2.0, -wg[1] / 2, za - wg[0] / 2], [L.xw + 2.0 + wg[2], wg[1] / 2, za + wg[0] / 2])
    out.append((W.name, W, I, "optics"))
    g, bk, mb = mirror_parts(L, "rx")
    out += [(g.name, g, I, "optics"), (bk.name, bk, I, "rx"), (mb.name, mb, I, "rx")]
    # L2 holder on the arm (holder frame: path coordinate = arm y)
    l2 = [(e[0] - L.sf_rx, e[1], e[2] - L.sf_rx, e[3]) for e in L.L2]
    a0, a1 = l2[0][0] - 4.0, l2[1][2] + 4.0
    z2 = za + L.D40 / 2 + pc + 6.0
    l2h = {}
    for sd in "ab":
        P = clamshell(L, "tls2v2_rx_l2", sd, a0, a1, l2, L.D40, L.w40, L.bore40 / 2, z2, arm=True)
        l2h[sd] = P
        out.append((P.name, P, rot_arm(L), "rx"))
    for k, el in enumerate(l2):
        out.append((f"tls2v2_L2_{'ab'[k]}", strip_lens(f"tls2v2_L2_{'ab'[k]}", el, L.D40, L.w40, "K9 PCX D40 f80"),
                    rot_arm(L) @ np.vstack([mat(None, (0, 0, za)), [0, 0, 0, 1]]), "optics"))
    # stop: L-bracket (face at y_stop - 0.06 toward +y) + foil + clamp with 8 mm holes
    xr = L.sf_rx
    ys = L.y_stop
    sb = l_bracket(L, "tls2v2_stop_bracket", xr, ys - 0.06, +1, 20.0, za + 24.0, 18.0,
                   notes="upright + foot; foot slots in the plate give +-3 axial, the clamp's 8 mm holes +-2.3 X/Z")
    for zz in (za - 16.0, za + 16.0):
        sb.hole([xr + 13.0, ys - 0.06, zz], [0, -1, 0], 2.5, 5.0)
    out.append((sb.name, sb, I, "rx"))
    foil = Part("tls2v2_stop_foil", kind="bought", color="#b8bcc2", material="0.12 mm stainless stencil, 0.6 mm square stop")
    foil.box([xr - 19.0, ys - 0.06, za - 20.0], [xr + 19.0, ys + 0.06, za + 20.0])
    foil.box([xr - 0.3, ys - 1, za - 0.3], [xr + 0.3, ys + 1, za + 0.3], op="cut")
    out.append((foil.name, foil, I, "optics"))
    cl = Part("tls2v2_stop_clamp", kind="printed", color="#8e98a5", material=AL, infill="100 %", orientation="flat",
              notes="3 mm plate, 6 mm aperture, 2 x 8 mm holes for M3 + washers (X/Z travel)")
    cl.box([xr - 19.0, ys + 0.06, za - 22.0], [xr + 19.0, ys + 3.06, za + 22.0])
    cl.thru([xr, ys, za], [0, 1, 0], 6.0, 4.0)
    for zz in (za - 16.0, za + 16.0):
        cl.thru([xr + 13.0, ys, zz], [0, 1, 0], 8.0, 4.0)
    out.append((cl.name, cl, I, "rx"))
    # sensor: board on 4 standoffs on an upright, foot for focus
    yg = L.y_pix - 1.0
    ybf = yg + 3.4
    so = 3.0
    sen = l_bracket(L, "tls2v2_sensor_bracket", xr, ybf + 1.6 + so, -1, 22.0, za + 40.0, 22.0, hole_d=None,
                    notes="upright with 4 standoffs; board holes 4.5 mm give +-0.55 mm and +-1 deg roll; "
                          "foot slots +-5 mm focus and +-1.5 mm X")
    yu = ybf + 1.6 + so
    for dz_ in (-34.5, 34.5):
        for dx_ in (-14.5, 14.5):
            sen.cyl([xr + dx_, yu + EPS, za + dz_], [0, -1, 0], 6.0, so + EPS)
            sen.hole([xr + dx_, ybf + 1.6, za + dz_], [0, 1, 0], 2.5, so + 5.0)
    out.append((sen.name, sen, I, "rx"))
    sb_ = Part("tls2v2_sensor_board", kind="bought", color="#1f6f43",
               material="TCD1304 board 75 x 35 x 1.6 (pixel line vertical), CDIP-22")
    sb_.box([xr - 17.5, ybf, za - 37.5], [xr + 17.5, ybf + 1.6, za + 37.5])
    sb_.box([xr - 5.1, yg, za - 20.8], [xr + 5.1, ybf, za + 20.8])
    out.append((sb_.name, sb_, I, "optics"))
    # base plate
    mb_pts = mb.mount_pts
    xr0, xr1 = L.xw, xr + 26.0
    yr0 = -28.0
    y_end = sen.foot_y[1] + 3.0
    aw = 24.0
    poly = [(xr0, yr0), (xr1, yr0), (xr1, 62.0), (xr + aw, 62.0), (xr + aw, y_end), (xr - aw, y_end),
            (xr - aw, 62.0), (xr0, 62.0)]
    pl = Part("tls2v2_rx_plate", kind="printed", color="#2f343c", material="aluminium 6082 plate 10 mm / PETG",
              infill="PETG: 4 walls, 30 %", orientation="flat",
              notes="2D: outline, slots and holes from the top; bracket bolts M5")
    prism_z(pl, poly, L.zp0, L.zp1)
    hx = halves["a"].mount_x
    for x in hx:
        for sd, sg in (("a", -1), ("b", 1)):
            plate_slot(pl, L, x, sg * rxT / 2, "x", L.tr["holder_axial"])
    for x in l2h["a"].mount_x:          # holder x -> arm y
        for sg in (-1, 1):
            plate_slot(pl, L, xr - sg * l2h["a"].T / 2, x, "y", L.tr["holder_axial"])
    for p in mb_pts:
        pl.thru([p[0], p[1], L.zp0 - EPS], [0, 0, 1], 4.5, 12.0)
    fy = sb.foot_y
    for dx_ in (-12.0, 12.0):
        plate_slot(pl, L, xr + dx_, (fy[0] + fy[1]) / 2, "y", L.tr["stop_axial"])
    fy = sen.foot_y
    for dx_ in (-12.0, 12.0):
        pl.slot([0, 0, L.zp0 - EPS], [1, 0, 0], [0, 1, 0],
                (xr + dx_, (fy[0] + fy[1]) / 2 - L.tr["sensor_focus"]),
                (xr + dx_, (fy[0] + fy[1]) / 2 + L.tr["sensor_focus"]), 4.5 + 2 * L.tr["sensor_x"], 12.0)
    for yw in (92.0, 104.0):
        pl.thru([103.0, yw - L.zb_rest, L.zp0 - EPS], [0, 0, 1], 5.5, 12.0)
    out.append((pl.name, pl, I, "rx"))
    # ---------------- illuminator ----------------------------------------------------------
    xt = L.sf_tx
    c0, c1 = L.COL[0][0] - 3.0, -L.xw                 # -91 .. -60
    th = {}
    for sd in "ab":
        P = clamshell(L, "tls2v2_tx_front", sd, c0, c1, L.COL, L.D75, L.w75, L.bore75 / 2, ztop,
                      win=(-L.xw - 2.0, wg[2], wg[0], wz), baffle=(c1 - 2.0, c1, L.tr["baffle_slit_mm"]))
        th[sd] = P
        out.append((P.name, P, I, "tx"))
    txT = th["a"].T
    for k, el in enumerate(L.COL):
        out.append((f"tls2v2_col_{'ab'[k]}", strip_lens(f"tls2v2_col_{'ab'[k]}", el, L.D75, L.w75, "K9 biconvex D75 f200"),
                    mat(None, (0, 0, za)), "optics"))
    W = Part("tls2v2_window_tx", kind="bought", color="#cfe8f0", opacity=0.35, material=f"float glass {wg[0]:g} x {wg[1]:g} x {wg[2]:g}")
    W.box([-L.xw - 2.0 - wg[2], -wg[1] / 2, za - wg[0] / 2], [-L.xw - 2.0, wg[1] / 2, za + wg[0] / 2])
    out.append((W.name, W, I, "optics"))
    g, bk, mbt = mirror_parts(L, "tx")
    out += [(g.name, g, I, "optics"), (bk.name, bk, I, "tx"), (mbt.name, mbt, I, "tx")]
    # source: slit foil on the upright's -y face, diffuser + LED in a back pocket, heatsink on the back
    ya = L.y_srcA
    src = l_bracket(L, "tls2v2_source_bracket", xt, ya + 0.06, -1, 20.0, za + 24.0, 22.0, hole_d=22.0,
                    notes="upright 6 mm + 10 mm boss with the diffuser/LED pocket; foot slots +-5 focus; "
                          "slit clamp 8 mm holes +-2.3 X/Z")
    yb = ya + 0.06 + 6.0
    src.box([xt - 20.0, yb - EPS, za - 20.0], [xt + 20.0, yb + 4.0, za + 20.0])
    src.box([xt - 16.2, ya + 5.0, za - 16.2], [xt + 16.2, yb + 4.0 + EPS, za + 16.2], op="cut")
    for zz in (za - 16.0, za + 16.0):
        src.hole([xt + 13.0, ya + 0.06, zz], [0, 1, 0], 2.5, 5.0)
    src.foot_y = (yb + 4.0, src.foot_y[1] + 4.0)
    out.append((src.name, src, I, "tx"))
    sf = Part("tls2v2_slit_foil", kind="bought", color="#b8bcc2",
              material=f"0.12 mm stainless stencil, slit {L.src_ap:.2f} (radial) x 2.7 mm")
    sf.box([xt - 19.0, ya - 0.06, za - 20.0], [xt + 19.0, ya + 0.06, za + 20.0])
    sf.box([xt - 1.35, ya - 1, za - L.src_ap / 2], [xt + 1.35, ya + 1, za + L.src_ap / 2], op="cut")
    out.append((sf.name, sf, I, "optics"))
    sc_ = Part("tls2v2_slit_clamp", kind="printed", color="#8e98a5", material=AL, infill="100 %", orientation="flat",
               notes="as the stop clamp")
    sc_.box([xt - 19.0, ya - 3.06, za - 22.0], [xt + 19.0, ya - 0.06, za + 22.0])
    sc_.thru([xt, ya - 4, za], [0, 1, 0], 6.0, 5.0)
    for zz in (za - 16.0, za + 16.0):
        sc_.thru([xt + 13.0, ya - 4, zz], [0, 1, 0], 8.0, 5.0)
    out.append((sc_.name, sc_, I, "tx"))
    df = Part("tls2v2_diffuser", kind="bought", color="#f4f4f4", opacity=0.6, material="opal diffuser 32 x 32 x 2")
    df.box([xt - 16, ya + 5.0, za - 16], [xt + 16, ya + 7.0, za + 16])
    out.append((df.name, df, I, "optics"))
    led = Part("tls2v2_led_heatsink", kind="bought", color="#555b63", material="LED on 20 mm star + 40 x 40 x 20 heatsink")
    led.cyl([xt, yb + 4.0 - 1.6, za], [0, 1, 0], 20.0, 1.6)
    led.box([xt - 20, yb + 4.0, za - 20], [xt + 20, yb + 24.0, za + 20])
    out.append((led.name, led, I, "optics"))
    tx0 = xt - 26.0
    ty_end = src.foot_y[1] + 3.0
    poly = [(tx0, yr0), (-L.xw, yr0), (-L.xw, 62.0), (xt + 22.0, 62.0), (xt + 22.0, ty_end), (xt - 22.0, ty_end),
            (xt - 22.0, 62.0), (tx0, 62.0)]
    tp = Part("tls2v2_tx_plate", kind="printed", color="#2f343c", material="aluminium 6082 plate 10 mm / PETG",
              infill="PETG: 4 walls, 30 %", orientation="flat", notes="2D: outline, slots and holes from the top")
    prism_z(tp, poly, L.zp0, L.zp1)
    for x in th["a"].mount_x:
        for sg in (-1, 1):
            plate_slot(tp, L, x, sg * txT / 2, "x", L.tr["holder_axial"])
    for p in mbt.mount_pts:
        tp.thru([p[0], p[1], L.zp0 - EPS], [0, 0, 1], 4.5, 12.0)
    fy = src.foot_y
    for dx_ in (-12.0, 12.0):
        plate_slot(tp, L, xt + dx_, (fy[0] + fy[1]) / 2, "y", L.tr["source_focus"])
    for yw in (92.0, 104.0):
        tp.thru([-103.0, yw - L.zb_rest, L.zp0 - EPS], [0, 0, 1], 5.5, 12.0)
    out.append((tp.name, tp, I, "tx"))
    return out


def beams(L: Lay2):
    """Thin-sheet beam envelopes plus the chief ray (red) along the folded axis."""
    za = L.za
    out = []

    def mk(n, col="#38c172", op=0.30):
        return Part("beam_" + n, kind="beam", color=col, opacity=op, material="beam envelope")

    def cut_behind(P, side):
        F, n, d = mirror_frame(L, side)
        prism_z(P, strip(rect(-600, 600, -600, 600), F, n, d, -300, 0.0, 300), za - 100, za + 100, op="cut")

    def slab(P, axis, half):
        big = 900
        if axis == "y":
            P.box([-big, half, -big], [big, big, big], op="cut")
            P.box([-big, -big, -big], [big, -half, big], op="cut")
        else:
            c = P._xc
            P.box([c + half, -big, -big], [big, big, big], op="cut")
            P.box([-big, -big, -big], [c - half, big, big], op="cut")
    s_c = (L.COL[0][2] + L.COL[1][0]) / 2
    t_c = s_c - L.s_src

    def dtx(s):
        return L.src_ap + (L.CA75 - L.src_ap) * (s - L.s_src) / t_c
    ft, fr = L.sf_tx, L.sf_rx
    w = L.w75 / 2 - 0.5
    p = mk("tx_arm")
    p.cone([ft, L.y_srcA, za], [0, -1, 0], L.src_ap, dtx(ft + 20), L.y_srcA + 20)
    cut_behind(p, "tx")
    p._xc = ft
    slab(p, "x", w)
    out.append(p)
    p = mk("tx_line")
    p.cone([ft - 20, 0, za], [1, 0, 0], dtx(ft - 20), L.CA75, s_c - (ft - 20))
    cut_behind(p, "tx")
    slab(p, "y", w)
    out.append(p)
    p = mk("object")
    p.box([s_c, -w, za - L.CA75 / 2], [L.L1[0][0], w, za + L.CA75 / 2])
    out.append(p)
    fld = L.field[1] - L.field[0]
    s1 = (L.L1[0][2] + L.L1[1][0]) / 2
    d1, dst, st = fld + 1.0, L.j["stop_mm"] + 0.1, L.s["stop"]

    def drx(s):
        return d1 + (dst - d1) * (s - s1) / (st - s1)
    p = mk("rx_line")
    p.cone([L.L1[1][2], 0, za], [1, 0, 0], drx(L.L1[1][2]), drx(fr + 25), fr + 25 - L.L1[1][2])
    cut_behind(p, "rx")
    slab(p, "y", 1.5)
    out.append(p)
    p = mk("rx_arm")
    p.cone([fr, -25, za], [0, 1, 0], drx(fr - 25), dst, L.y_stop + 25)
    cut_behind(p, "rx")
    p._xc = fr
    slab(p, "x", 1.5)
    out.append(p)
    d2 = fld * abs(L.m) + 1.0
    l2a, l2b = L.L2[0][0] - fr, L.L2[1][2] - fr
    p = mk("rx_l2")
    p.cone([fr, L.y_stop, za], [0, 1, 0], dst, d2, l2a - L.y_stop)
    p._xc = fr
    slab(p, "x", 1.5)
    out.append(p)
    p = mk("rx_image")
    p.box([fr - 1.0, l2b, za - d2 / 2], [fr + 1.0, L.y_pix - 1.0 - 0.01, za + d2 / 2])
    out.append(p)
    # chief ray
    r = mk("chief", "#e02020", 1.0)
    r.cyl([ft, L.y_srcA, za], [0, -1, 0], 0.8, L.y_srcA)
    r.cyl([ft, 0, za], [1, 0, 0], 0.8, fr - ft)
    r.cyl([fr, 0, za], [0, 1, 0], 0.8, L.y_pix - 1.0)
    out.append(r)
    return out


# -------------------------------------------------------------------------------------------
# build, checks, report, renders
# -------------------------------------------------------------------------------------------
def run(render=True):
    L = Lay2()
    zb = V(L.p["beam_plane_rest_z_mm"])
    L.zb_rest = zb
    zs = V(L.q["chuck_scan_z_mm"])
    H = modules(L)
    B = beams(L)
    LT = [x for x in t1.lathe(L) if x[0] != "lathe_chuck125"]
    br = []
    for s_, nm in ((1, "pos"), (-1, "neg")):
        P = t1.bracket(L, s_)
        P.name = f"tls2v2_bracket_{nm}"
        P.cmds = []
        P._started = False
        x0, x1 = sorted((s_ * 98.0, s_ * 108.0))
        z_top = L.zp0
        P.box([x0, 35.0, -160.0], [x1, 110.0, -125.0])
        P.box([x0, 86.0, -125.0], [x1, 110.0, z_top])
        a0, a1 = sorted((s_ * 90.0, s_ * 98.0))
        P.box([a0, 40.0, -140.0], [a1, 75.0, -125.0])
        for y in (92.0, 104.0):
            P.hole([s_ * 103.0, y, z_top], [0, 0, -1], 4.2, 12.0)
        br.append((P.name, P, "frame"))
    cmds, solids = [], []
    for n, P, M, g in H:
        cmds += emit(P, n, t1.world(M, zb))
        solids.append(n)
    for n, P, g in br:
        cmds += emit(P, n)
        solids.append(n)
    beam_names = []
    for P in B:
        cmds += emit(P, P.name, t1.world(mat(), zb))
        beam_names.append(P.name)
    lat_rest, lat_scan = [], []
    dz = zb - zs
    for n, P, g in LT:
        cmds += emit(P, n)
        lat_rest.append(n)
        if g in ("static", "spindle", "work", "tailstock"):
            cmds += emit(P, n + "_scan", t1.shift(dz))
            lat_scan.append(n + "_scan")
        if g == "cross_slide_x":
            for k, dx in (("m100", -100.0), ("p100", 100.0)):
                cmds += emit(P, f"{n}_x{k}", t1.shift(0, dx))
                lat_rest.append(f"{n}_x{k}")
    q = [("solid_vs_solid", {"command": "inspect.interference", "params": {"bodies": solids}}),
         ("beam_vs_head", {"command": "inspect.interference", "params": {"bodies": beam_names, "against": solids}}),
         ("head_vs_lathe_rest", {"command": "inspect.interference", "params": {"bodies": solids, "against": lat_rest}}),
         ("beam_vs_lathe_rest", {"command": "inspect.interference",
                                 "params": {"bodies": beam_names, "against": [n for n in lat_rest if n != "work_d100"]}}),
         ("head_vs_lathe_scan", {"command": "inspect.interference", "params": {"bodies": solids, "against": lat_scan}}),
         ("clearance_rest", {"command": "inspect.clearance", "params": {"bodies": solids, "against": lat_rest, "clearance": 15.0}}),
         ("clearance_scan", {"command": "inspect.clearance", "params": {"bodies": solids, "against": lat_scan, "clearance": 15.0}}),
         ("measure", {"command": "inspect.measure", "params": {"bodies": solids}})]
    cmds.append({"command": "file.export", "params": {"format": "step", "path": os.path.join(CAD, "step", "tls2v2_head.step"),
                                                      "bodies": solids}})
    seen = set()
    for n, P, M, g in H:
        if P.kind == "printed" and P.name not in seen:
            seen.add(P.name)
            cmds += emit(P, n + "_print", getattr(P, "print_matrix", None))
            cmds.append({"command": "file.export", "params": {"format": "stl", "path": os.path.join(CAD, "stl", n + ".stl"),
                                                              "bodies": [n + "_print"], "quality": "standard",
                                                              "flat_faces": "compact"}})
    cmds += [c for _, c in q]
    os.makedirs(TMP, exist_ok=True)
    sc = os.path.join(CAD, "sc", "tls2v2_head.sc")
    res = sclib.run_script(cmds, os.path.join(TMP, "tls2v2.json"), save=sc, results=True)
    if not isinstance(res, list):
        raise SystemExit(json.dumps(res)[:3000])
    if os.path.exists(sc + ".bak"):
        os.remove(sc + ".bak")
    R = {k: r for (k, _), r in zip(q, res[-len(q):])}
    kind = {n: P.kind for n, P, M, g in H}
    kind.update({n: "machined" for n, _, _ in br})
    rep = report(L, R, kind, H, br, zb, zs)
    with open(os.path.join(CAD, "reports", "interference_tls2v2.json"), "w") as f:
        json.dump(rep, f, indent=1)
    write_md(L, rep, zb, zs)
    if render:
        renders(L, H, B, LT, br, zb, zs)
    return rep


OPTICAL = ("tls2v2_L1", "tls2v2_L2", "tls2v2_col", "tls2v2_window", "tls2v2_mirror_rx", "tls2v2_mirror_tx",
           "tls2v2_stop_foil", "tls2v2_slit_foil", "tls2v2_sensor_board", "tls2v2_diffuser", "tls2v2_led")


def report(L, R, kind, H, br, zb, zs):
    pairs = t1.pairs
    rep = dict(note="fit check of modelled geometry (SolidCraft exact booleans); overlaps < 1 mm3 = face contact",
               rest_beam_plane_Z=zb, chuck_scan_beam_plane_Z=zs)
    rep["solid_vs_solid"] = pairs(R["solid_vs_solid"])
    bc = []
    for x in R["beam_vs_head"].get("interferences", []):
        if x["volume_mm3"] < 1.0:
            continue
        other = x["b"] if x["a"].startswith("beam_") else x["a"]
        beam = x["a"] if other == x["b"] else x["b"]
        bc.append(dict(body=other, beam=beam, volume_mm3=round(x["volume_mm3"], 1),
                       intended=kind.get(other) == "bought" and other.startswith(OPTICAL)))
    rep["beam_contacts"] = bc
    rep["head_vs_lathe_rest"] = pairs(R["head_vs_lathe_rest"])
    rep["beam_vs_lathe_rest"] = pairs(R["beam_vs_lathe_rest"])
    rep["head_vs_lathe_chuck_scan"] = pairs(R["head_vs_lathe_scan"])

    def near(r):
        n = r.get("near", r.get("pairs", []))
        return sorted([dict(a=x.get("a"), b=x.get("b"), d=round(x.get("distance_mm", x.get("distance", 0)), 2)) for x in n],
                      key=lambda x: x["d"])[:12]
    rep["near_rest"] = near(R["clearance_rest"])
    rep["near_scan"] = near(R["clearance_scan"])
    info = {n: P for n, P, M, g in H}
    info.update({n: P for n, P, _ in br})
    meas = {b["name"]: b for b in R["measure"].get("bodies", [])}
    rep["bodies"] = {}
    for n, b in meas.items():
        bb = b.get("bbox")
        size = sorted([round(bb["max"][k] - bb["min"][k], 1) for k in range(3)], reverse=True) if bb else None
        P = info.get(n)
        rep["bodies"][n] = dict(kind=P.kind if P else "", material=P.material if P else "", notes=P.notes if P else "",
                                volume_cm3=round(b.get("volume_mm3", 0) / 1000, 1), size_mm=size)
    rho, ff = V(L.p["petg_density_g_cm3"]), V(L.p["print_fill_fraction"])
    pv = sum(b["volume_cm3"] for n, b in rep["bodies"].items() if kind.get(n) == "printed")
    rep["printed_volume_cm3"] = round(pv, 1)
    rep["mass_g_estimate"] = dict(petg_print=round(pv * rho * ff), aluminium=round(pv * 2.70),
                                  note=f"printed/machined parts only; PETG {rho} g/cm3 x {ff} fill (assumed), aluminium 2.70 g/cm3")
    over = [n for n, b in rep["bodies"].items() if kind.get(n) == "printed" and b["size_mm"] and b["size_mm"][0] > L.bed]
    rep["parts_over_print_bed"] = over
    return rep


def write_md(L, rep, zb, zs):
    p = os.path.join(ROOT, "docs", "cad", "tls2v2.md")
    bad_beam = [b for b in rep["beam_contacts"] if not b["intended"]]
    m = rep["mass_g_estimate"]
    with open(p, "w") as f:
        f.write("# TLS-2 v2 head: two machinable modules with strip lenses (CAD)\n\n"
                "Generated by `python3 cad/gen/tls2v2.py` (do not edit). Status: **modelled only**; nothing machined, "
                "printed or fitted. Optics: `cad/reports/tls2_layout.json` (ray-trace predictions); strip sizes checked "
                "by the optics study `docs/optics/strip-lenses.md`. Issue #32.\n\n"
                "![modules on the ModuLathe, chuck-scan pose](../figures/cad/tls2v2_lathe_scan.png)\n\n"
                "![top view with the chief ray (red) through both folds](../figures/cad/tls2v2_top.png)\n\n")
        f.write("## Design\n\n"
                f"- **Two modules**, each on its own TLS-1 saddle bracket: receiver (window, L1 strip pair, rx fold, stop, "
                f"L2 strip pair, TCD1304) and illuminator (window, collimator strip pair, tx fold, slit, diffuser, LED). "
                "Nothing passes under the part; the illuminator only has to aim its sheet into the receiver, which the "
                "tx mirror's tip/tilt does.\n"
                f"- **Strip lenses**: the centred {L.w75:g} mm strip of each D75 and {L.w40:g} mm of each D40, full radial "
                "height, cut on a wet diamond saw, cut edges painted matte black. The pair gaps are milled into the holders "
                "(no spacer rings).\n"
                f"- **Folds** at path Y {L.sf_tx:g} (tx) and {L.sf_rx:g} (rx); mirrors {L.mir[0]:g} x {L.mir[1]:g} x "
                f"{L.mir[2]:g}. The red chief ray in the renders runs through both mirror centres onto the arm axes.\n"
                f"- **Slot baffle** {L.tr['baffle_slit_mm']:g} mm wide (Z) in each front wall, in front of the window.\n\n")
        f.write("## Adjustments\n\n| What | How | Travel |\n|---|---|---|\n"
                f"| Lens holders (rx front, tx front, L2) | M4 in plate slots along the beam | +-{L.tr['holder_axial']:g} mm |\n"
                "| Fold mirrors (rx and tx) | backer on a pivot ball + 2 push-pull M3 pairs | about +-1 deg tip and tilt |\n"
                f"| Stop | clamp plate on 8 mm holes (X/Z); bracket foot in plate slots (axial) | +-{L.tr['stop_xz']:g} X/Z, "
                f"+-{L.tr['stop_axial']:g} axial |\n"
                f"| Sensor | foot in wide plate slots; board on 4.5 mm holes | focus +-{L.tr['sensor_focus']:g}, X "
                f"+-{L.tr['sensor_x']:g}, roll about +-1 deg |\n"
                f"| Slit (source) | clamp plate on 8 mm holes; bracket foot slots | +-{L.tr['stop_xz']:g} X/Z, focus "
                f"+-{L.tr['source_focus']:g} |\n\n"
                "Optics needs (strip-lenses study): stop X/Z +-1.5, rx fold +-1 deg, tx fold +-1 deg, sensor focus +-2, "
                "X +-1, roll +-1 deg: all covered.\n\n")
        f.write("## Parts\n\n| Body | Kind | Material | Size mm | Volume cm3 | Notes |\n|---|---|---|---|---|---|\n")
        for n, b in rep["bodies"].items():
            sz = " x ".join(str(v) for v in (b["size_mm"] or []))
            f.write(f"| `{n}` | {b['kind']} | {b['material']} | {sz} | {b['volume_cm3']} | {b['notes']} |\n")
        f.write(f"\nPrinted/machined parts: {rep['printed_volume_cm3']} cm3, about {m['petg_print']} g printed in PETG or "
                f"{m['aluminium']} g in aluminium ({m['note']}; estimate). Parts longer than the {L.bed:g} mm bed: "
                f"**{len(rep['parts_over_print_bed'])}** {', '.join(rep['parts_over_print_bed'])}.\n\n")
        f.write("## Interference\n\n"
                f"Poses: rest (beam plane Z {zb:g}) and chuck scan (beam plane Z {zs:g}, over the D100 chuck body). "
                "Cross slide also at X -100 and +100 mm. Lathe = ModuLathe v2 bounding boxes, D100 chuck (assumed outline), "
                "D100 x 200 workpiece.\n\n| Check | Overlaps |\n|---|---|\n")
        rows = [("solid vs solid (head)", rep["solid_vs_solid"]), ("beam vs non-optical parts", bad_beam),
                ("head vs lathe, rest", rep["head_vs_lathe_rest"]), ("beam vs lathe, rest", rep["beam_vs_lathe_rest"]),
                ("head vs lathe + D100 chuck, chuck-scan pose", rep["head_vs_lathe_chuck_scan"])]
        for k, v in rows:
            f.write(f"| {k} | **{len(v)}** {'; '.join(str(x.get('a', x.get('body'))) + ' / ' + str(x.get('b', x.get('beam'))) + ' ' + str(x['volume_mm3']) + ' mm3' for x in v)} |\n")
        f.write(f"\nIntended beam contacts (glass, foils, sensor): {len(rep['beam_contacts']) - len(bad_beam)}.\n\n")
        for k, t in (("near_rest", "Nearest lathe parts, rest pose"), ("near_scan", "Nearest lathe parts, chuck-scan pose")):
            f.write(f"{t} (mm):\n\n")
            for x in rep[k][:8]:
                f.write(f"- {x['a']} to {x['b']}: {x['d']}\n")
            f.write("\n")
        f.write("## Shortfalls\n\n"
                "- No light-tight covers modelled yet (needed against ambient light on the line sensor).\n"
                "- Inside corners modelled sharp; machining needs R >= 3 and dog-bone reliefs at the glass corners.\n"
                "- Springs, screws, the pivot ball, silicone strips and the cable exits are not modelled.\n"
                "- D100 chuck outline assumed (D100 x 66 body); check the owner's chuck.\n")


def renders(L, H, B, LT, br, zb, zs):
    os.makedirs(FIG, exist_ok=True)

    def shoot(name, items, cam, w=1600, h=1000):
        cm = []
        for n, P, M, op, col in items:
            cm += emit(P, n, M, color=col, opacity=op)
        sp = os.path.join(TMP, f"r_{name}.json")
        with open(sp, "w") as f:
            json.dump({"commands": cm}, f)
        out = os.path.join(FIG, name + ".png")
        sclib.snapshot(sp, out, w, h, camera=cam)
        if os.path.getsize(out) > 380 * 1024:
            from PIL import Image
            Image.open(out).convert("RGB").quantize(colors=256, dither=Image.Dither.NONE).save(out, optimize=True)
        print("  render", out, os.path.getsize(out) // 1024, "kB")

    def cam(t, yaw, pitch, dist):
        return {"target": list(t), "yaw": yaw, "pitch": pitch, "distance": dist, "fov": 0}

    def lat_style(n):
        if n.startswith("lathe_chuck100"):
            return 0.85, "#d08a2e"
        if n.startswith("work"):
            return 0.35, "#c9a86a"
        return 0.16, "#9aa0a8"
    W = t1.world
    head = [(n, P, W(M, zb), None, None) for n, P, M, g in H]
    nob = [(n, P, W(M, zb), None, None) for n, P, M, g in H if not n.endswith("_b")]
    beam = [(P.name, P, W(mat(), zb), None, None) for P in B]
    chief = [x for x in beam if x[0] == "beam_chief"]
    brk = [(n, P, mat(), None, None) for n, P, g in br]
    lat = [(n, P, mat()) + lat_style(n) for n, P, g in LT]
    lat_scan = [(n, P, t1.shift(zb - zs) if g in ("static", "spindle", "work", "tailstock") else mat()) + lat_style(n)
                for n, P, g in LT if n != "work_d100"]
    c0 = [15, zb + 60, 10]
    shoot("tls2v2_iso", head + beam + brk, cam(c0, 0.7, 0.55, 640))
    shoot("tls2v2_iso_open", nob + beam + brk, cam(c0, 2.5, 0.6, 640))
    shoot("tls2v2_top", head + chief + [x for x in beam if x[0] != "beam_chief"], cam(c0, 0.0, 1.5707, 600), h=900)
    rx_c = [L.sf_rx - 20, zb + 70, 20]
    shoot("tls2v2_rx_open", [x for x in nob if "rx" in x[0] or "L1" in x[0] or "L2" in x[0] or "stop" in x[0]
                             or "sensor" in x[0]] + beam, cam(rx_c, 2.3, 0.5, 330), w=1500, h=1000)
    tx_c = [L.sf_tx + 10, zb + 30, 20]
    shoot("tls2v2_tx_open", [x for x in nob if "tx" in x[0] or "col" in x[0] or "slit" in x[0] or "source" in x[0]
                             or "led" in x[0] or "diffuser" in x[0]] + beam, cam(tx_c, 0.8, 0.5, 260), w=1500, h=1000)
    shoot("tls2v2_lathe_rest", head + brk + lat, cam([0, zb + 20, -20], 0.75, 0.5, 1100), w=1700, h=1100)
    shoot("tls2v2_lathe_scan", head + brk + lat_scan + chief, cam([0, zb - 40, 0], 0.75, 0.5, 800), w=1700, h=1100)
    shoot("tls2v2_holder_half", [(n, P, mat(), None, None) for n, P, M, g in H if n == "tls2v2_rx_front_b"],
          cam([90, 7, 23], 1.9, 0.5, 220), w=1300, h=900)


if __name__ == "__main__":
    rep = run(render="--no-render" not in sys.argv)
    print(json.dumps({k: v for k, v in rep.items() if k != "bodies"}, indent=1)[:3500])
