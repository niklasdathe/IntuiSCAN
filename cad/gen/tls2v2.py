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
        self.zt0 = V(q["tray_bottom_z_mm"])
        self.zc1 = V(q["cover_top_z_mm"])
        self.ch = V(q["channel_half_mm"])
        self.zp0 = self.zt0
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


def rot_arm(L: Lay2):
    """Holder frame (path along +x, parting y = 0) -> rx arm (path along +y, parting x = fold)."""
    R = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]], float)
    return mat(R, (L.sf_rx, 0, 0))




# -------------------------------------------------------------------------------------------
# fasteners (modelled for fit: head + shank; a shank in a tapped hole is the tap-drill
# diameter less 0.05 mm, so threads never count as overlap)
# -------------------------------------------------------------------------------------------
# ISO 4762 socket head cap screw head d_k, k (max, Table 1) and ISO 2306 tap drill, ISO 273
# medium clearance hole. Values as commonly tabulated; ISO texts not checked here (unverified).
HEAD = {2.5: (4.5, 2.5), 3: (5.5, 3.0), 4: (7.0, 4.0), 5: (8.5, 5.0)}
TAP = {2.5: 2.05, 3: 2.5, 4: 3.3, 5: 4.2}
CLR = {2.5: 2.9, 3: 3.4, 4: 4.5, 5: 5.5}
# ISO 7089 washer (M4: 4.3 / 9 / 0.8) and DIN 9021 large washer (M2.5: 2.7 / 8 / 0.8), unverified
WASH = {"iso7089_m4": (4.3, 9.0, 0.8), "din9021_m2.5": (2.7, 8.0, 0.8), "iso7089_m5": (5.3, 10.0, 1.0)}


class Kit:
    """Fasteners of one module grouped into a few bought bodies, with a count for the BOM."""

    def __init__(self, mod):
        self.mod = mod
        self.parts = {}
        self.count = {}

    def _p(self, key, color="#2b2e33"):
        if key not in self.parts:
            self.parts[key] = Part(f"tls2v2_{self.mod}_{key}", kind="bought", color=color, material="steel, black oxide")
        return self.parts[key]

    def add(self, what, n=1):
        self.count[what] = self.count.get(what, 0) + n

    def screw(self, group, p, u, d, length, washer=None):
        """Socket head screw: head face at p, shank along unit u for `length` (nominal length)."""
        P = self._p(group)
        p, u = np.asarray(p, float), np.asarray(u, float)
        if washer:
            _, d2, h = WASH[washer]
            P.cyl(list(p - u * h), list(u), d2, h)
            self.add(f"washer {washer.replace('_', ' ').upper()}")
            p = p - u * h
        dk, k = HEAD[d]
        P.cyl(list(p - u * k), list(u), dk, k)
        P.cyl(list(p - u * EPS), list(u), TAP[d] - 0.05, length + EPS)
        self.add(f"ISO 4762 M{d:g} x {length:g}")

    def setscrew(self, group, p, u, d, length):
        P = self._p(group)
        P.cyl(list(p), list(u), TAP[d] - 0.05, length)
        self.add(f"ISO 4026 M{d:g} x {length:g} set screw")

    def pin(self, p, d, length):
        P = self._p("dowels", "#b9bec5")
        P.cyl([p[0], p[1], p[2] - length / 2], [0, 0, 1], d, length)
        self.add(f"ISO 8734 dowel {d:g} m6 x {length:g}")

    def out(self, I):
        return [(P.name, P, I, "fastener") for P in self.parts.values()]


# -------------------------------------------------------------------------------------------
# tray + cover (v2.1): one module = tray milled from the top + cover milled from its parting
# face, split on the beam plane z = za. Every cut is a prism in z from the parting plane.
# -------------------------------------------------------------------------------------------
class Shell:
    def __init__(self, L: Lay2, mod, outline_tray, outline_cover, tab, notes_t, notes_c):
        self.L = L
        za = L.za
        self.T = Part(f"tls2v2_{mod}_tray", kind="printed", color="#3d434c", material=AL,
                      infill="PETG: 5 walls, 35 %", orientation="bottom face down (as modelled)",
                      notes=notes_t)
        self.C = Part(f"tls2v2_{mod}_cover", kind="printed", color="#565e6b", material=AL,
                      infill="PETG: 5 walls, 35 %", orientation="top face down (pockets up)",
                      print_matrix=mat(sclib.rotx(180)), notes=notes_c)
        prism_z(self.T, outline_tray, L.zt0, za)
        prism_z(self.C, outline_cover, za, L.zc1)
        if tab:
            prism_z(self.T, tab, L.zt0 + 10.0, za + EPS, op="cut")

    def cut(self, poly, ht, hc=None):
        za = self.L.za
        hc = ht if hc is None else hc
        if ht:
            prism_z(self.T, poly, za - ht, za + EPS, op="cut")
        if hc:
            prism_z(self.C, poly, za - EPS, za + hc, op="cut")

    def hole_h(self, p, u, d, length, zpart):
        """Horizontal hole from p along u, in the tray (z < za) or the cover."""
        (self.T if zpart < self.L.za else self.C).thru(list(p), list(u), d, length)


def front(F, n):
    """Clip helper: keep the part of a polygon in front of the mirror plane (n.(p-F) >= 0)."""
    return lambda poly: t1.clip(poly, -n, -float(np.dot(n, F)))


def box_x(el, pc):
    return min(el[0], el[2]) - pc, max(el[0], el[2]) + pc


def chamfer_pts(F, n, B, Y1, x_out):
    """Corners of the 45 deg outer face n.(p-F) = B with y = -Y1 and with x = x_out."""
    c1 = (F[0] + (B + n[1] * Y1) / n[0], -Y1)
    c2 = (x_out, (B - n[0] * (x_out - F[0])) / n[1])
    return c1, c2


def fold(L: Lay2, S: Shell, K: Kit, side, I):
    """Mirror, backer (pivot pad + 3 pull screws + 2 push set screws through the 45 deg wall)."""
    F, n, d = mirror_frame(L, side)
    hm, lm, tm = L.mir
    za = L.za
    tb, gap, tw = TB, 1.5, 10.0
    b_in = -(tm + tb + gap)
    b_out = b_in - tw

    def poly(a, b0, b1):
        return [tuple(F + d * s + n * t) for s, t in ((a, b0), (-a, b0), (-a, b1), (a, b1))]
    g = Part(f"tls2v2_mirror_{side}", kind="bought", color="#e8eef5", opacity=0.7,
             material=f"first-surface mirror {hm:g} x {lm:g} x {tm:g} (bonded to its backer)")
    prism_z(g, poly(lm / 2, -tm, 0.0), za - hm / 2, za + hm / 2)
    bk = Part(f"tls2v2_mirror_backer_{side}", kind="printed", color="#9aa3ae", material=AL, infill="100 %",
              orientation="flat, pad up",
              notes=f"{lm + 4:g} x {hm + 4:g} x {tb:g} plate, pivot pad, 3 x M3 tapped; adjusted from outside with the cover on")
    prism_z(bk, poly(lm / 2 + 2, -tm - tb, -tm), za - hm / 2 - 2, za + hm / 2 + 2)
    S.cut(poly(lm / 2 + 3, b_in, 0.5), hm / 2 + 3)
    pull = [(0.0, za + hm / 2 - 6), (-lm / 2 + 4, za - hm / 2 + 6), (lm / 2 - 4, za - hm / 2 + 6)]
    for k, (a, z) in enumerate(pull):
        q = F + d * a
        po = q + n * b_out
        S.hole_h([*(q + n * (b_out - 1)), z], [n[0], n[1], 0], CLR[3], tw + 2, z)
        if k == 0:     # pivot pad, integral with the backer, touching the wall
            pp = q + n * (-tm - tb)
            bk.cyl([pp[0], pp[1], z], [-n[0], -n[1], 0], 6.0, gap)
        bk.hole([*(q + n * (-tm - 1.0)), z], [-n[0], -n[1], 0], TAP[3], tb - 1.0 + (gap if k == 0 else 0) + EPS)
        K.screw("mirror_screws", [po[0], po[1], z], [n[0], n[1], 0], 3, 16)
        if k:          # push set screw beside each lower pull screw
            zs_ = z + 8.0
            S.T.thru([*(q + n * (b_out - 1)), zs_], [n[0], n[1], 0], TAP[3], tw + 2)
            K.setscrew("mirror_screws", [*(q + n * (b_out - 0.5)), zs_], [n[0], n[1], 0], 3, tw + 0.5 + gap)
    return [(g.name, g, I, "optics"), (bk.name, bk, I, "mech")], (F, n, d, b_out)


def cover_screws(L: Lay2, S: Shell, K: Kit, pts, dowels):
    """M3 from the cover top: counterbore to za + 12, thread 8 into the tray. Dowels across the split."""
    za = L.za
    for x, y in pts:
        S.C.hole([x, y, L.zc1 + EPS], [0, 0, -1], 6.5, L.zc1 - za - 12.0 + EPS)
        S.C.thru([x, y, za + 12.0 + EPS], [0, 0, -1], CLR[3], 12.0 + 2 * EPS)
        S.T.hole([x, y, za + EPS], [0, 0, -1], TAP[3], 10.0)
        K.screw("cover_screws", [x, y, za + 12.0], [0, 0, -1], 3, 20)
    for x, y in dowels:
        S.C.hole([x, y, za - EPS], [0, 0, 1], 4.05, 6.5)
        S.T.hole([x, y, za + EPS], [0, 0, -1], 4.05, 6.5)
        K.pin([x, y, za], 4.0, 12.0)


def bay_foot(L: Lay2, S: Shell, K: Kit, P: Part, xc, y0, y1, z_floor, travel_y, slot_w):
    """Foot slots on a carrier (2 x M4 + ISO 7089 washers into the tray floor)."""
    ym = (y0 + y1) / 2
    for dx in (-12.0, 12.0):
        P.slot([0, 0, z_floor - EPS], [1, 0, 0], [0, 1, 0], (xc + dx, ym - travel_y), (xc + dx, ym + travel_y),
               slot_w, 6.0 + 2 * EPS)
        S.T.hole([xc + dx, ym, z_floor + EPS], [0, 0, -1], TAP[4], 6.0)
        K.screw("carrier_screws", [xc + dx, ym, z_floor + 6.0], [0, 0, -1], 4, 12, washer="iso7089_m4")


def foil_screws(K: Kit, P: Part, pts, y_face, u):
    """M2.5 + DIN 9021 washers through 6 mm foil holes into a face at y_face (u: screw direction)."""
    for x, z in pts:
        P.hole([x, y_face - u * EPS, z], [0, u, 0], TAP[2.5], 7.0)
        K.screw("foil_screws", [x, y_face - u * 0.12, z], [0, u, 0], 2.5, 6, washer="din9021_m2.5")


# -------------------------------------------------------------------------------------------
# modules
# -------------------------------------------------------------------------------------------
Y1 = 23.0          # half width of the beam-line part (lens pockets +-8.15, M3 counterbores at +-15.6)
X2 = 30.0          # half width of the arm (bays +-22, M3 counterbores at +-26)
CH_Y = 4.0         # beam channel half width in Z_m: rays use +-0.4 mm (docs/optics/strip-lenses.md)
CH_ARM = 3.0
TAB_Z = 10.0
TB = 6.0           # mirror backer thickness
B_OUT = -(3.0 + TB + 1.5 + 10.0)   # outer 45 deg face: mirror 3 + backer + gap 1.5 + wall 10
FOIL_Z = (-24.0, 20.0)
FOIL_SCREW_Z = -18.5


def modules(L: Lay2):
    """[(name, Part, M_local, group)] for both modules; L.kits holds the fastener counts."""
    out = []
    I = mat()
    za, pc, ch = L.za, L.pc, L.ch
    hw, wz, wt = L.win
    zfl = -16.0                                        # bay floors
    L.kits = {}
    # ======================= receiver =====================================================
    sf, ys = L.sf_rx, L.y_stop
    F, n, d = mirror_frame(L, "rx")
    yg = L.y_pix - 1.0                                 # sensor package front
    ybf = yg + 3.4                                     # board front
    so = 3.0
    yu = ybf + 1.6 + so                                # carrier upright front
    foot = 22.0
    y_end = yu + 6.0 + foot + L.tr["sensor_focus"] + 1.0 + 4.0
    yb0 = yg - L.tr["sensor_focus"] - 1.5
    c1, c2 = chamfer_pts(F, n, B_OUT, Y1, sf + X2)
    tab = rect(L.xw + 20.0, sf - X2, Y1, 62.0)
    ot = [(L.xw, -Y1), c1, c2, (sf + X2, y_end), (sf - X2, y_end), (sf - X2, 62.0), (L.xw + 20.0, 62.0),
          (L.xw + 20.0, Y1), (L.xw, Y1)]
    oc = [(L.xw, -Y1), c1, c2, (sf + X2, y_end), (sf - X2, y_end), (sf - X2, Y1), (L.xw, Y1)]
    S = Shell(L, "rx", ot, oc, tab,
              "receiver tray: one setup from the top (pockets, channel, bays), 2nd setup: 45 deg face holes "
              "(mirror screws); bolts to the saddle bracket through the low tab (2 x M5)",
              "receiver cover: mirror image of the tray pockets, milled from the parting face; 11 x M3 + 2 dowels")
    K = Kit("rx")
    fr = front(F, n)
    # beam line: slot baffle, window, channel, L1 pockets
    S.cut(rect(L.xw - EPS, L.xw + 2.0, -L.tr["baffle_slit_mm"] / 2, L.tr["baffle_slit_mm"] / 2), ch)
    S.cut(rect(L.xw + 2.0 - pc, L.xw + 2.0 + wt + pc, -wz / 2 - pc, wz / 2 + pc), hw / 2 + pc)
    S.cut(fr(rect(L.xw + 2.0 + wt, sf + 8.0, -CH_Y, CH_Y)), ch)
    for el in L.L1:
        a, b = box_x(el, pc)
        S.cut(rect(a, b, -L.w75 / 2 - pc, L.w75 / 2 + pc), L.D75 / 2 + pc)
    # arm: channel to the stop rib, rib aperture 6 x 6, foil bay, image channel, L2 pockets, sensor bay
    S.cut(fr(rect(sf - CH_ARM, sf + CH_ARM, -10.0, ys - 6.06)), ch)
    S.cut(rect(sf - CH_ARM, sf + CH_ARM, ys - 6.06 - EPS, ys - 0.06 + EPS), 3.0)
    S.cut(rect(sf - 21.0, sf + 21.0, ys - 0.06, ys + 8.0), 25.0)
    S.cut(rect(sf - CH_ARM, sf + CH_ARM, ys + 8.0 - EPS, yb0 + EPS), 15.5)
    l2 = [(e[0] - sf, e[1], e[2] - sf, e[3]) for e in L.L2]
    for el in l2:
        a, b = box_x(el, pc)
        S.cut(rect(sf - L.w40 / 2 - pc, sf + L.w40 / 2 + pc, a, b), L.D40 / 2 + pc)
    S.cut(rect(sf - 22.0, sf + 22.0, yb0, y_end - 4.0), za - zfl, 41.0)
    S.cut(rect(sf - 8.0, sf + 8.0, y_end - 4.0 - EPS, y_end + EPS), za - 2.0, 0)      # sensor cable exit
    # glass
    for k, el in enumerate(L.L1):
        out.append((f"tls2v2_L1_{'ab'[k]}", strip_lens(f"tls2v2_L1_{'ab'[k]}", el, L.D75, L.w75, "K9 PCX D75 f200"),
                    mat(None, (0, 0, za)), "optics"))
    for k, el in enumerate(l2):
        out.append((f"tls2v2_L2_{'ab'[k]}", strip_lens(f"tls2v2_L2_{'ab'[k]}", el, L.D40, L.w40, "K9 PCX D40 f80"),
                    rot_arm(L) @ np.vstack([mat(None, (0, 0, za)), [0, 0, 0, 1]]), "optics"))
    W = Part("tls2v2_window_rx", kind="bought", color="#cfe8f0", opacity=0.35,
             material=f"float glass {hw:g} x {wz:g} x {wt:g}, bonded in its pocket")
    W.box([L.xw + 2.0, -wz / 2, za - hw / 2], [L.xw + 2.0 + wt, wz / 2, za + hw / 2])
    out.append((W.name, W, I, "optics"))
    fparts, _ = fold(L, S, K, "rx", I)
    out += fparts
    # stop foil on the rib face (+y), 2 x M2.5 in 6 mm holes: +-1.75 X/Z
    foil = Part("tls2v2_stop_foil", kind="bought", color="#b8bcc2", material="0.12 mm stainless stencil, 0.6 mm square stop, 2 x 6 mm holes")
    foil.box([sf - 19.0, ys - 0.06, za + FOIL_Z[0]], [sf + 19.0, ys + 0.06, za + FOIL_Z[1]])
    foil.box([sf - 0.3, ys - 1, za - 0.3], [sf + 0.3, ys + 1, za + 0.3], op="cut")
    fp = [(sf - 13.0, za + FOIL_SCREW_Z), (sf + 13.0, za + FOIL_SCREW_Z)]
    for x, z in fp:
        foil.thru([x, ys - 1, z], [0, 1, 0], 6.0, 2.0)
    out.append((foil.name, foil, I, "optics"))
    foil_screws(K, S.T, fp, ys - 0.06, -1)
    # sensor carrier: upright + standoffs + foot
    sc = Part("tls2v2_sensor_carrier", kind="printed", color="#7b8492", material=AL, infill="PETG: 60 %",
              orientation="on the foot",
              notes=f"upright, 4 standoffs (M2.5), foot with 2 slots: focus +-{L.tr['sensor_focus']:g}, X +-{L.tr['sensor_x']:g}; "
                    "roll on the board's own holes")
    sc.box([sf - 19.0, yu, zfl], [sf + 19.0, yu + 6.0, za + 39.0])
    sc.box([sf - 19.0, yu + 6.0 - EPS, zfl], [sf + 19.0, yu + 6.0 + foot, zfl + 6.0])
    bd = Part("tls2v2_sensor_board", kind="bought", color="#1f6f43",
              material="TCD1304 board 75 x 35 x 1.6 (pixel line vertical), CDIP-22")
    bd.box([sf - 17.5, ybf, za - 37.5], [sf + 17.5, ybf + 1.6, za + 37.5])
    bd.box([sf - 5.1, yg, za - 20.8], [sf + 5.1, ybf + EPS, za + 20.8])
    for dz_ in (-34.5, 34.5):
        for dx_ in (-14.5, 14.5):
            sc.cyl([sf + dx_, yu + EPS, za + dz_], [0, -1, 0], 6.0, so + EPS)
            sc.hole([sf + dx_, ybf + 1.6, za + dz_], [0, 1, 0], TAP[2.5], so + 5.0)
            bd.thru([sf + dx_, ybf - 1, za + dz_], [0, 1, 0], 3.2, 4.0)
            K.screw("board_screws", [sf + dx_, ybf, za + dz_], [0, 1, 0], 2.5, 8)
    bay_foot(L, S, K, sc, sf, yu + 6.0, yu + 6.0 + foot, zfl, L.tr["sensor_focus"], 4.5 + 2 * L.tr["sensor_x"])
    out += [(sc.name, sc, I, "mech"), (bd.name, bd, I, "optics")]
    cover_screws(L, S, K, [(70.0, -15.6), (70.0, 15.6), (110.0, -15.6), (110.0, 15.6),
                           (sf - 26.0, 40.0), (sf + 26.0, 40.0), (sf - 26.0, 110.0), (sf + 26.0, 110.0),
                           (sf - 26.0, 185.0), (sf + 26.0, 185.0), tuple(F + d * 10.0 + n * -15.5)],
                 [(84.0, -15.6), (sf + 26.0, 150.0)])
    L.rx_bolts = [(88.0, 40.0), (99.0, 54.0)]
    for x, y in L.rx_bolts:
        S.T.thru([x, y, L.zt0 - 1], [0, 0, 1], CLR[5], TAB_Z + 2)
        K.screw("bracket_bolts", [x, y, L.zt0 + TAB_Z], [0, 0, -1], 5, 20, washer="iso7089_m5")
    out += [(S.T.name, S.T, I, "mech"), (S.C.name, S.C, I, "mech")] + K.out(I)
    L.kits["rx"] = K.count
    # ======================= illuminator ==================================================
    xt, ya = L.sf_tx, L.y_srcA
    F, n, d = mirror_frame(L, "tx")
    yb0 = ya - foot - L.tr["source_focus"] - 1.0
    ye = ya + 16.0
    y_end = ye + 4.0
    c1, c2 = chamfer_pts(F, n, B_OUT, Y1, xt - X2)
    tab = rect(xt + X2, -L.xw, Y1, 62.0)
    ot = [(-L.xw, -Y1), c1, c2, (xt - X2, y_end), (xt + X2, y_end), (xt + X2, 62.0), (-L.xw, 62.0)]
    oc = [(-L.xw, -Y1), c1, c2, (xt - X2, y_end), (xt + X2, y_end), (xt + X2, Y1), (-L.xw, Y1)]
    S = Shell(L, "tx", ot, oc, tab,
              "illuminator tray: as the receiver tray; heatsink opening in the end wall",
              "illuminator cover: mirror image of the tray pockets; 9 x M3 + 2 dowels")
    K = Kit("tx")
    fr = front(F, n)
    S.cut(rect(-L.xw - 2.0, -L.xw + EPS, -L.tr["baffle_slit_mm"] / 2, L.tr["baffle_slit_mm"] / 2), ch)
    S.cut(rect(-L.xw - 2.0 - wt - pc, -L.xw - 2.0 + pc, -wz / 2 - pc, wz / 2 + pc), hw / 2 + pc)
    S.cut(fr(rect(xt - 8.0, -L.xw - 2.0 - wt, -CH_Y, CH_Y)), ch)
    for el in L.COL:
        a, b = box_x(el, pc)
        S.cut(rect(a, b, -L.w75 / 2 - pc, L.w75 / 2 + pc), L.D75 / 2 + pc)
    S.cut(fr(rect(xt - CH_Y, xt + CH_Y, -10.0, yb0 + EPS)), ch)
    S.cut(rect(xt - 22.0, xt + 22.0, yb0, ye), za - zfl, 26.0)
    S.cut(rect(xt - 21.0, xt + 21.0, ye - EPS, y_end + EPS), 21.0)                       # heatsink opening
    for k, el in enumerate(L.COL):
        out.append((f"tls2v2_col_{'ab'[k]}", strip_lens(f"tls2v2_col_{'ab'[k]}", el, L.D75, L.w75, "K9 biconvex D75 f200"),
                    mat(None, (0, 0, za)), "optics"))
    W = Part("tls2v2_window_tx", kind="bought", color="#cfe8f0", opacity=0.35,
             material=f"float glass {hw:g} x {wz:g} x {wt:g}, bonded in its pocket")
    W.box([-L.xw - 2.0 - wt, -wz / 2, za - hw / 2], [-L.xw - 2.0, wz / 2, za + hw / 2])
    out.append((W.name, W, I, "optics"))
    fparts, _ = fold(L, S, K, "tx", I)
    out += fparts
    # slit carrier: 10 mm upright (Ø22 aperture, diffuser + LED pocket at the back), foot toward the fold
    sl = Part("tls2v2_slit_carrier", kind="printed", color="#7b8492", material=AL, infill="PETG: 60 %",
              orientation="on the foot",
              notes=f"slit foil on the front face (2 x M2.5 in 6 mm holes: +-1.75 X/Z), diffuser + LED star in the back "
                    f"pocket, heatsink on thermal tape; foot slots: focus +-{L.tr['source_focus']:g}")
    sl.box([xt - 20.5, ya + 0.06, zfl], [xt + 20.5, ya + 10.06, za + 24.0])
    sl.box([xt - 20.5, ya - foot, zfl], [xt + 20.5, ya + 0.06 + EPS, zfl + 6.0])
    sl.thru([xt, ya - 1, za], [0, 1, 0], 22.0, 7.0)
    sl.box([xt - 16.2, ya + 5.0, za - 16.2], [xt + 16.2, ya + 10.06 + EPS, za + 16.2], op="cut")
    sf_ = Part("tls2v2_slit_foil", kind="bought", color="#b8bcc2",
               material=f"0.12 mm stainless stencil, slit {L.src_ap:.2f} (radial) x 2.7 mm, 2 x 6 mm holes")
    sf_.box([xt - 19.0, ya - 0.06, za + FOIL_Z[0]], [xt + 19.0, ya + 0.06, za + FOIL_Z[1]])
    sf_.box([xt - 1.35, ya - 1, za - L.src_ap / 2], [xt + 1.35, ya + 1, za + L.src_ap / 2], op="cut")
    fp = [(xt - 13.0, za + FOIL_SCREW_Z), (xt + 13.0, za + FOIL_SCREW_Z)]
    for x, z in fp:
        sf_.thru([x, ya - 1, z], [0, 1, 0], 6.0, 2.0)
    foil_screws(K, sl, fp, ya + 0.06, 1)
    df = Part("tls2v2_diffuser", kind="bought", color="#f4f4f4", opacity=0.6, material="opal diffuser 32 x 32 x 2")
    df.box([xt - 16, ya + 5.0, za - 16], [xt + 16, ya + 7.0, za + 16])
    led = Part("tls2v2_led_heatsink", kind="bought", color="#555b63",
               material="LED on 20 mm star + 40 x 40 x 20 heatsink (thermal tape); leads out through the end-wall opening")
    led.cyl([xt, ya + 10.06 - 1.6, za], [0, 1, 0], 20.0, 1.6 + EPS)
    led.box([xt - 20, ya + 10.06, za - 20], [xt + 20, ya + 30.06, za + 20])
    bay_foot(L, S, K, sl, xt, ya - foot, ya, zfl, L.tr["source_focus"], 4.5)
    out += [(sl.name, sl, I, "mech"), (sf_.name, sf_, I, "optics"), (df.name, df, I, "optics"), (led.name, led, I, "optics")]
    cover_screws(L, S, K, [(-70.0, -15.6), (-70.0, 15.6), (-92.0, -15.6), (-92.0, 15.6),
                           (xt - 26.0, 35.0), (xt + 26.0, 35.0), (xt - 26.0, 75.0), (xt + 26.0, 75.0),
                           tuple(F + d * 10.0 + n * -15.5)],
                 [(-81.0, -15.6), (xt + 26.0, 88.0)])
    L.tx_bolts = [(-66.0, 40.0), (-66.0, 54.0)]
    for x, y in L.tx_bolts:
        S.T.thru([x, y, L.zt0 - 1], [0, 0, 1], CLR[5], TAB_Z + 2)
        K.screw("bracket_bolts", [x, y, L.zt0 + TAB_Z], [0, 0, -1], 5, 20, washer="iso7089_m5")
    out += [(S.T.name, S.T, I, "mech"), (S.C.name, S.C, I, "mech")] + K.out(I)
    L.kits["tx"] = K.count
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

    dmax = 2 * L.ch - 1.0          # the channel (+-31.5) is the tx field stop; field needs +-30.25

    def dtx(s):
        return min(dmax, L.src_ap + (L.CA75 - L.src_ap) * (s - L.s_src) / t_c)
    ft, fr = L.sf_tx, L.sf_rx
    w = 1.25                      # drawn sheet +-1.25 in Z_m; traced rays use +-0.4 (strip-lenses study)
    p = mk("tx_arm")
    p.cone([ft, L.y_srcA, za], [0, -1, 0], L.src_ap, dtx(ft + 20), L.y_srcA + 20)
    cut_behind(p, "tx")
    p._xc = ft
    slab(p, "x", w)
    out.append(p)
    p = mk("tx_line")
    p.cone([ft - 20, 0, za], [1, 0, 0], dtx(ft - 20), dmax, s_c - (ft - 20))
    cut_behind(p, "tx")
    slab(p, "y", w)
    out.append(p)
    p = mk("object")
    p.box([s_c, -w, za - dmax / 2], [L.L1[0][0], w, za + dmax / 2])
    out.append(p)
    fld = L.field[1] - L.field[0]
    s1 = (L.L1[0][2] + L.L1[1][0]) / 2
    d1, dst, st = fld + 1.0, L.j["stop_mm"] + 0.1, L.s["stop"]

    def drx(s):
        return d1 + (dst - d1) * (s - s1) / (st - s1)
    p = mk("rx_line")
    p.cone([L.L1[1][2], 0, za], [1, 0, 0], drx(L.L1[1][2]), drx(fr + 25), fr + 25 - L.L1[1][2])
    cut_behind(p, "rx")
    slab(p, "y", w)
    out.append(p)
    p = mk("rx_arm")
    p.cone([fr, -25, za], [0, 1, 0], drx(fr - 25), dst, L.y_stop + 25)
    cut_behind(p, "rx")
    p._xc = fr
    slab(p, "x", w)
    out.append(p)
    d2 = fld * abs(L.m) + 1.0
    l2a, l2b = L.L2[0][0] - fr, L.L2[1][2] - fr
    p = mk("rx_l2")
    p.cone([fr, L.y_stop, za], [0, 1, 0], dst, d2, l2a - L.y_stop)
    p._xc = fr
    slab(p, "x", w)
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
    L.sweep = [zs] + [float(z) for z in range(0, int(V(L.q["sweep_z_max_mm"])) + 1, 40)]
    H = modules(L)
    B = beams(L)
    LT = [x for x in t1.lathe(L) if x[0] != "lathe_chuck125"]
    br = []
    for s_, nm, bolts in ((1, "pos", L.rx_bolts), (-1, "neg", L.tx_bolts)):
        P = t1.bracket(L, s_)
        P.name = f"tls2v2_bracket_{nm}"
        P.cmds = []
        P._started = False
        P.kind = "machined"
        P.notes = "TLS-1 saddle bracket with a 12 mm top flange under the tray tab (2 x M5 tapped)"
        x0, x1 = sorted((s_ * 98.0, s_ * 108.0))
        z_top = L.zt0
        P.box([x0, 35.0, -160.0], [x1, 110.0, -125.0])
        P.box([x0, 86.0, -125.0], [x1, 110.0, z_top])
        a0, a1 = sorted((s_ * 90.0, s_ * 98.0))
        P.box([a0, 40.0, -140.0], [a1, 75.0, -125.0])
        f0, f1 = sorted((s_ * 62.0, s_ * 110.0)) if s_ > 0 else (-110.0, -60.0)
        if s_ > 0:
            f0 = 78.0
        P.box([f0, 86.0, z_top - 12.0], [f1, 110.0, z_top])
        for x, y in bolts:
            P.hole([x, y + zb, z_top + EPS], [0, 0, -1], TAP[5], 12.0)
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
    # The head rides on the carriage (owner, 2026-12-21): carriage, cross slide and head move
    # together in Z; the bed, spindle, chuck, work and tailstock move relative to them.
    lat_rest, lat_sweep = [], []
    for n, P, g in LT:
        cmds += emit(P, n)
        lat_rest.append(n)
        if g == "cross_slide_x":
            for k, dx in (("m100", -100.0), ("p100", 100.0)):
                cmds += emit(P, f"{n}_x{k}", t1.shift(0, dx))
                lat_rest.append(f"{n}_x{k}")
    for zp in L.sweep:
        for n, P, g in LT:
            if g in ("static", "spindle", "work", "tailstock"):
                nm = f"{n}_Z{zp:+.0f}"
                cmds += emit(P, nm, t1.shift(zb - zp))
                lat_sweep.append(nm)
    q = [("solid_vs_solid", {"command": "inspect.interference", "params": {"bodies": solids}}),
         ("beam_vs_head", {"command": "inspect.interference", "params": {"bodies": beam_names, "against": solids}}),
         ("head_vs_lathe_rest", {"command": "inspect.interference", "params": {"bodies": solids, "against": lat_rest}}),
         ("beam_vs_lathe_rest", {"command": "inspect.interference",
                                 "params": {"bodies": beam_names, "against": [n for n in lat_rest if n != "work_d100"]}}),
         ("head_vs_lathe_sweep", {"command": "inspect.interference", "params": {"bodies": solids, "against": lat_sweep}}),
         ("clearance_rest", {"command": "inspect.clearance", "params": {"bodies": solids, "against": lat_rest, "clearance": 15.0}}),
         ("clearance_sweep", {"command": "inspect.clearance", "params": {"bodies": solids, "against": lat_sweep, "clearance": 15.0}}),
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
    rep["sweep_beam_plane_Z"] = L.sweep
    rep["head_vs_lathe_sweep"] = pairs(R["head_vs_lathe_sweep"])

    def near(r):
        n = r.get("near", r.get("pairs", []))
        return sorted([dict(a=x.get("a"), b=x.get("b"), d=round(x.get("distance_mm", x.get("distance", 0)), 2)) for x in n],
                      key=lambda x: x["d"])[:12]
    rep["near_rest"] = near(R["clearance_rest"])
    rep["near_sweep"] = near(R["clearance_sweep"])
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
    made = sorted(n for n in rep["bodies"] if kind.get(n) in ("printed", "machined"))
    rep["made_parts"] = made
    hw = {}
    for m_ in L.kits.values():
        for k, v in m_.items():
            hw[k] = hw.get(k, 0) + v
    rep["hardware"] = dict(sorted(hw.items()))
    return rep


def write_md(L, rep, zb, zs):
    p = os.path.join(ROOT, "docs", "cad", "tls2v2.md")
    bad_beam = [b for b in rep["beam_contacts"] if not b["intended"]]
    m = rep["mass_g_estimate"]
    tr = L.tr
    with open(p, "w") as f:
        f.write("# TLS-2 v2.1 head: two covered modules, tray + cover, strip lenses (CAD)\n\n"
                "Generated by `python3 cad/gen/tls2v2.py` (do not edit). Status: **modelled only**; nothing machined, "
                "printed or fitted. Optics: `cad/reports/tls2_layout.json` (ray-trace predictions); strip sizes from "
                "`docs/optics/strip-lenses.md`. Issues #32 (v2) and #36 (v2.1: fewer parts, covered, fully modelled).\n\n"
                "![both modules closed on the saddle brackets](../figures/cad/tls2v2_iso.png)\n\n"
                "![covers off: trays with glass, mirrors, carriers and screws](../figures/cad/tls2v2_iso_open.png)\n\n"
                "![top view, covers off, chief ray (red) through both folds](../figures/cad/tls2v2_top.png)\n\n")
        f.write("## Design\n\n"
                "- **Two modules** on the carriage (owner, 2026-12-21: the scanner is attached to the carriage and moves "
                "along Z with it), each bolted with 2 x M5 to its own TLS-1 saddle bracket: receiver (window, L1 strip "
                "pair, rx fold, stop, L2 strip pair, TCD1304) and illuminator (window, collimator strip pair, tx fold, "
                "slit, diffuser, LED). The cross slide moves under both on its own.\n"
                f"- **Tray + cover per module**, split on the beam plane. Every pocket is a prism from the parting face, so "
                "each tray and each cover is one 3-axis setup plus the 45 deg face (mirror screws); the same files print "
                "for prototypes. The cover is the light-tight enclosure: only the slot baffle, the sensor cable exit and "
                "the heatsink opening go through the walls.\n"
                f"- **Strip lenses** {L.w75:g} mm (D75) and {L.w40:g} mm (D40), full radial height, in box pockets: the "
                f"pocket half in the tray, half in the cover, {L.pc:g} mm clearance per side; the beam channel is +-{CH_Y:g} "
                f"mm (Z) and +-{L.ch:g} mm (radial), so each lens sits on 4 mm shoulders. Flat faces register against a "
                "pocket wall, a 0.5 mm silicone strip takes up the play. Pair gaps are milled, no spacers.\n"
                f"- **Folds** at path Y {L.sf_tx:g} (tx) and {L.sf_rx:g} (rx); mirrors {L.mir[0]:g} x {L.mir[1]:g} x "
                f"{L.mir[2]:g} bonded to a {TB:g} mm backer that hangs in a pocket behind the 45 deg wall.\n"
                f"- **Slot baffle** {tr['baffle_slit_mm']:g} mm wide (Z) in each front wall; the tx channel (+-{L.ch:g}) is "
                "the illumination field stop.\n\n")
        f.write("## Adjustments\n\n| What | How | Travel |\n|---|---|---|\n"
                "| Fold mirrors (rx, tx) | backer on an integral pivot pad, pulled by 3 x M3 and pushed by 2 x M3 set "
                "screws, all from outside with the cover on | about +-1 deg tip and tilt |\n"
                f"| Stop | foil on the arm rib, 2 x M2.5 + DIN 9021 washers in 6 mm foil holes | +-{tr['stop_xz']:g} X/Z |\n"
                f"| Sensor | carrier foot: 2 x M4 + washers in {4.5 + 2 * tr['sensor_x']:g} mm slots | focus "
                f"+-{tr['sensor_focus']:g}, X +-{tr['sensor_x']:g}; roll on the board holes |\n"
                f"| Slit | foil on the carrier face as the stop; carrier foot slots | +-{tr['stop_xz']:g} X/Z, focus "
                f"+-{tr['source_focus']:g} |\n\n"
                "Optics needs (strip-lenses study): stop X/Z +-1.5, rx fold +-1 deg, tx fold +-1 deg, sensor focus +-2, "
                "X +-1, roll +-1 deg: all covered. Lens axial position is now fixed by the pockets (v2 had +-3 mm slots); "
                "focus is taken up at the sensor.\n\n")
        made = rep["made_parts"]
        f.write(f"## Parts\n\n**{len(made)} made parts** (printed or machined; v2 had 19): "
                + ", ".join(f"`{n}`" for n in made) + ".\n\n"
                "| Body | Kind | Material | Size mm | Volume cm3 | Notes |\n|---|---|---|---|---|---|\n")
        for n, b in rep["bodies"].items():
            sz = " x ".join(str(v) for v in (b["size_mm"] or []))
            f.write(f"| `{n}` | {b['kind']} | {b['material']} | {sz} | {b['volume_cm3']} | {b['notes']} |\n")
        f.write(f"\nPrinted/machined parts: {rep['printed_volume_cm3']} cm3, about {m['petg_print']} g printed in PETG or "
                f"{m['aluminium']} g in aluminium ({m['note']}; estimate). Parts longer than the {L.bed:g} mm bed: "
                f"**{len(rep['parts_over_print_bed'])}** {', '.join(rep['parts_over_print_bed'])}.\n\n"
                "Hardware (modelled: head + shank at tap-drill size, so threads do not count as overlap):\n\n"
                "| Item | Qty |\n|---|---|\n")
        for k, v in rep["hardware"].items():
            f.write(f"| {k} | {v} |\n")
        f.write("\nScrew head sizes ISO 4762, tap drills ISO 2306, clearance holes ISO 273 medium, washers ISO 7089 / "
                "DIN 9021: values as commonly tabulated, standards texts not checked (**unverified**).\n\n")
        f.write("## Interference\n\n"
                f"Poses: rest (beam plane Z {zb:g}, cross slide also at X -100 and +100) and a Z sweep with the head on the "
                f"carriage: beam plane Z {', '.join(f'{z:g}' for z in rep['sweep_beam_plane_Z'])} (bed, spindle, D100 "
                "chuck, D100 x 200 work and tailstock moved relative to the carriage). Lathe = ModuLathe v2 bounding "
                "boxes, D100 chuck (assumed outline).\n\n| Check | Overlaps |\n|---|---|\n")
        rows = [("solid vs solid (head, fasteners included)", rep["solid_vs_solid"]), ("beam vs non-optical parts", bad_beam),
                ("head vs lathe, rest", rep["head_vs_lathe_rest"]), ("beam vs lathe, rest", rep["beam_vs_lathe_rest"]),
                ("head vs lathe, Z sweep", rep["head_vs_lathe_sweep"])]
        for k, v in rows:
            f.write(f"| {k} | **{len(v)}** {'; '.join(str(x.get('a', x.get('body'))) + ' / ' + str(x.get('b', x.get('beam'))) + ' ' + str(x['volume_mm3']) + ' mm3' for x in v)} |\n")
        f.write(f"\nIntended beam contacts (glass, foils, sensor): {len(rep['beam_contacts']) - len(bad_beam)}.\n\n")
        for k, t in (("near_rest", "Nearest lathe parts, rest pose"), ("near_sweep", "Nearest lathe parts, Z sweep")):
            f.write(f"{t} (mm):\n\n")
            for x in rep[k][:8]:
                f.write(f"- {x['a']} to {x['b']}: {x['d']}\n")
            f.write("\n")
        f.write("## Shortfalls\n\n"
                "- Inside corners modelled sharp; machining needs R >= 3 and dog-bone reliefs at the glass corners.\n"
                "- The parting face is a flat joint; a light-tight seal (black foam tape or a 1 mm labyrinth step) is not "
                "modelled.\n"
                "- Silicone strips, thread-locker and the cable itself are not modelled; the board's connector position "
                "is assumed (exit slot in the arm end wall).\n"
                "- Lens axial position is set by the pockets only (about 0.15 to 0.45 mm play before the silicone strip).\n"
                "- D100 chuck outline assumed (D100 x 66 body); check the owner's chuck. Tailstock at its modelled "
                "position.\n")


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
    nob = [(n, P, W(M, zb), None, None) for n, P, M, g in H if not n.endswith("_cover")]
    beam = [(P.name, P, W(mat(), zb), None, None) for P in B]
    chief = [x for x in beam if x[0] == "beam_chief"]
    brk = [(n, P, mat(), None, None) for n, P, g in br]
    lat = [(n, P, mat()) + lat_style(n) for n, P, g in LT]

    def lat_at(zp):
        return [(n, P, t1.shift(zb - zp) if g in ("static", "spindle", "work", "tailstock") else mat()) + lat_style(n)
                for n, P, g in LT if n != "work_d100" or zp > zs]
    c0 = [15, zb + 60, 10]
    shoot("tls2v2_iso", head + brk, cam(c0, 0.7, 0.55, 640))
    shoot("tls2v2_iso_open", nob + beam + brk, cam(c0, 2.5, 0.6, 640))
    shoot("tls2v2_top", nob + chief + [x for x in beam if x[0] != "beam_chief"], cam(c0, 0.0, 1.5707, 600), h=900)
    rx_c = [L.sf_rx - 20, zb + 70, 20]
    shoot("tls2v2_rx_open", [x for x in nob if "_rx" in x[0] or "L1" in x[0] or "L2" in x[0] or "stop" in x[0]
                             or "sensor" in x[0]] + beam, cam(rx_c, 2.3, 0.5, 330), w=1500, h=1000)
    tx_c = [L.sf_tx + 10, zb + 30, 20]
    shoot("tls2v2_tx_open", [x for x in nob if "_tx" in x[0] or "col" in x[0] or "slit" in x[0]
                             or "led" in x[0] or "diffuser" in x[0]] + beam, cam(tx_c, 0.8, 0.5, 260), w=1500, h=1000)
    shoot("tls2v2_lathe_rest", head + brk + lat, cam([0, zb + 20, -20], 0.75, 0.5, 1100), w=1700, h=1100)
    shoot("tls2v2_lathe_scan", head + brk + lat_at(zs) + chief, cam([0, zb - 40, 0], 0.75, 0.5, 800), w=1700, h=1100)
    zmax = L.sweep[-1]
    shoot("tls2v2_lathe_zmax", head + brk + lat_at(zmax) + chief, cam([0, zb + 40, 0], 0.75, 0.5, 900), w=1700, h=1100)
    shoot("tls2v2_rx_tray", [(n, P, mat(), None, "#9aa3ae") for n, P, M, g in H if n == "tls2v2_rx_tray"],
          cam([L.sf_rx - 20, 70, 0], 2.4, 0.75, 360), w=1400, h=1000)
    shoot("tls2v2_rx_cover", [(n, P, mat(sclib.rotx(180)), None, "#9aa3ae") for n, P, M, g in H if n == "tls2v2_rx_cover"],
          cam([L.sf_rx - 20, -70, -45], 2.4, 0.75, 360), w=1400, h=1000)

if __name__ == "__main__":
    rep = run(render="--no-render" not in sys.argv)
    print(json.dumps({k: v for k, v in rep.items() if k != "bodies"}, indent=1)[:3500])
