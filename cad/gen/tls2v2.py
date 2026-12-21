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
# fasteners: SolidCraft standard parts (parts.insert: ISO 4762 socket head cap screws,
# ISO 4026 set screws, ISO 7089 / GOST 6958 washers, ISO 8734 dowels as the library gives
# them) in standard holes (solid.hole: ISO 2306 tap drills, ISO 273 clearance). The fit check
# runs SolidCraft's interference, which lists every screw in a tapped hole of its own thread
# as an intended thread engagement with its length.
# -------------------------------------------------------------------------------------------
CLR = {2.5: 2.9, 3: 3.4, 4: 4.5, 5: 5.5}     # ISO 273 normal, for rims and sketch sizes only
WASHER_T = {("washer", "M4"): 0.8, ("washer", "M5"): 1.0, ("washer_large_gost", "M3"): 0.8}


class Kit:
    """Fastener placements of one module in local coordinates (placed in world by run())."""

    def __init__(self, mod):
        self.mod = mod
        self.items = []     # dict(family, size, length, point, direction) | dict(..., at=rim)

    def screw(self, p, u, size, length, washer=None):
        """Head seated at p (on the clamped face), shank along unit u."""
        p, u = np.asarray(p, float), np.asarray(u, float)
        if washer:
            self.items.append(dict(family=washer, size=size, point=p, direction=-u))
            p = p - u * WASHER_T[(washer, size)]
        self.items.append(dict(family="socket_head_cap_screw", size=size, length=length, point=p, direction=-u))

    def screw_at(self, rim, size, on="tray"):
        """Screw picked on a clearance hole's rim: SolidCraft seats it and picks the length."""
        self.items.append(dict(family="socket_head_cap_screw", size=size, at=np.asarray(rim, float), on=on))

    def setscrew(self, top, u, size, length):
        self.items.append(dict(family="set_screw", size=size, length=length, point=np.asarray(top, float),
                               direction=-np.asarray(u, float)))

    def pin(self, top, d, length):
        self.items.append(dict(family="dowel_pin", size=f"{d:g}", length=length, point=np.asarray(top, float),
                               direction=np.array([0.0, 0.0, 1.0])))


def fastener_cmds(kits, zb, covers=True):
    """parts.insert commands for every kit item, in world (local y + beam plane)."""
    out = []
    for K in kits:
        for i, it in enumerate(K.items):
            if not covers and it.get("on") == "cover":
                continue
            p = {"family": it["family"], "size": it["size"], "name": f"{K.mod}_{it['family']}_{i}"}
            if it["family"] in ("socket_head_cap_screw", "set_screw"):
                p["grade"] = "A2"
            if "at" in it:
                a = it["at"]
                p.update(at=[float(a[0]), float(a[1] + zb), float(a[2])], auto_length=True)
            else:
                q = it["point"]
                p.update(point=[float(q[0]), float(q[1] + zb), float(q[2])], direction=list(map(float, it["direction"])))
                if "length" in it:
                    p["length"] = it["length"]
            out.append({"command": "parts.insert", "params": p})
    return out


# -------------------------------------------------------------------------------------------
# tray + cover (v2.2): split on the beam plane z = za, the solid is every pocket grown by a
# 4 mm wall (3 mm floors and roofs), plus screw bosses and the bracket tab
# -------------------------------------------------------------------------------------------
WALL, FLOOR, BOSS_D = 4.0, 3.0, 10.0
TAB_Z = 10.0
TB = 6.0                               # mirror backer thickness
B_OUT = -(3.0 + TB + 1.5 + 10.0)       # outer 45 deg face: mirror 3 + backer + gap 1.5 + wall 10
FOIL_Z = (-24.0, 20.0)
FOIL_SCREW_Z = -18.5
CH_Y = 4.0         # beam channel half width in Z_m: rays use +-0.4 mm (docs/optics/strip-lenses.md)
CH_ARM = 3.0
BOSS_OFF = 7.25    # boss axis from the pocket edge: the M3 head (r 2.75) clears the 4 mm pocket walls


class Rec:
    """Records Part calls (holes) so they replay after the solid is built."""

    def __init__(self):
        self.calls = []

    def __getattr__(self, k):
        def f(*a, **kw):
            self.calls.append((k, a, kw))
        return f


def offset_convex(poly, w):
    """Grow a convex polygon by w (edges moved out, neighbours intersected)."""
    P = np.asarray(poly, float)
    area = 0.5 * np.sum(P[:, 0] * np.roll(P[:, 1], -1) - np.roll(P[:, 0], -1) * P[:, 1])
    if area < 0:
        P = P[::-1]
    lines = []
    for i in range(len(P)):
        a, b = P[i], P[(i + 1) % len(P)]
        t = (b - a) / np.linalg.norm(b - a)
        nrm = np.array([t[1], -t[0]])          # outward for CCW
        lines.append((a + nrm * w, t))
    out = []
    for i in range(len(lines)):
        (p1, t1_), (p2, t2) = lines[i - 1], lines[i]
        A = np.array([t1_, -t2]).T
        s = np.linalg.solve(A, p2 - p1)
        out.append(tuple(map(float, p1 + t1_ * s[0])))
    return out


class Shell:
    """v2.2 tray + cover: the solid is the union of every pocket grown by WALL (3 mm floors and
    roofs, so the outside follows the inside), plus screw bosses and the bracket tab; pockets
    and holes are cut afterwards. Tray: pockets from the parting face, lightening shape from the
    bottom (2nd setup). Cover likewise from both faces."""

    def __init__(self, L: Lay2, mod, keep, tab, notes_t, notes_c):
        self.L = L
        self.mod = mod
        self.keep = keep           # (n, c): solids clipped to n.p <= c (module front face)
        self.tab = tab
        self.pads, self.cuts, self.bosses = [], [], []
        self.T, self.C = Rec(), Rec()
        self.notes = (notes_t, notes_c)

    def cut(self, poly, ht, hc=None, pad=True, floor=FLOOR, roof=FLOOR):
        hc = ht if hc is None else hc
        self.cuts.append((poly, ht, hc))
        if pad:
            self.solid(offset_convex(poly, WALL), ht + floor if ht else 0, hc + roof if hc else 0)

    def solid(self, poly, ht, hc):
        q = t1.clip(poly, np.asarray(self.keep[0], float), self.keep[1])
        if len(q) >= 3:
            self.pads.append((q, ht, hc))

    def boss(self, x, y, d=BOSS_D, h=12.0):
        self.bosses.append((x, y, d, h))

    def hole_h(self, p, u, d, length, zpart):
        (self.T if zpart < self.L.za else self.C).thru(list(p), list(u), d, length)

    def finish(self):
        L, za = self.L, self.L.za
        T = Part(f"tls2v2_{self.mod}_tray", kind="printed", color="#3d434c", material=AL,
                 infill="PETG: 4 walls, 40 %", orientation="parting face up", notes=self.notes[0])
        C = Part(f"tls2v2_{self.mod}_cover", kind="printed", color="#565e6b", material=AL,
                 infill="PETG: 4 walls, 40 %", orientation="parting face up (pockets up)",
                 print_matrix=mat(sclib.rotx(180)), notes=self.notes[1])
        for q, ht, hc in self.pads:
            if ht:
                prism_z(T, q, za - ht, za)
            if hc:
                prism_z(C, q, za, za + hc)
        if self.tab:
            prism_z(T, self.tab, L.zt0, L.zt0 + TAB_Z)
        for x, y, d, h in self.bosses:
            T.cyl([x, y, za - h], [0, 0, 1], d, h)
            C.cyl([x, y, za], [0, 0, 1], d, h)
        for q, ht, hc in self.cuts:
            if ht:
                prism_z(T, q, za - ht, za + EPS, op="cut")
            if hc:
                prism_z(C, q, za - EPS, za + hc, op="cut")
        for R, P in ((self.T, T), (self.C, C)):
            for k, a, kw in R.calls:
                getattr(P, k)(*a, **kw)
        return T, C


def front(F, n):
    """Clip helper: keep the part of a polygon in front of the mirror plane (n.(p-F) >= 0)."""
    return lambda poly: t1.clip(poly, -n, -float(np.dot(n, F)))


def box_x(el, pc):
    return min(el[0], el[2]) - pc, max(el[0], el[2]) + pc


def fold(L: Lay2, S: Shell, K: Kit, side, I):
    """Mirror, backer (pivot pad + 3 pull screws + 2 push set screws through the 45 deg wall)."""
    F, n, d = mirror_frame(L, side)
    hm, lm, tm = L.mir
    za = L.za
    tb, gap, tw = TB, 1.5, 10.0
    b_in = -(tm + tb + gap)
    b_out = b_in - tw
    n3 = [n[0], n[1], 0.0]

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
    S.solid(poly(lm / 2 + 3 + WALL, b_out, 0.5 + WALL), hm / 2 + 3 + FLOOR, hm / 2 + 3 + FLOOR)
    bpos = F + d * 14.0 + n * (b_out - 4.5)          # boss overlaps the 45 deg wall by 0.5 mm
    pull = [(0.0, za + hm / 2 - 6), (-lm / 2 + 4, za - hm / 2 + 6), (lm / 2 - 4, za - hm / 2 + 6)]
    for k, (a, z) in enumerate(pull):
        q = F + d * a
        po = q + n * b_out
        (S.T if z < za else S.C).std_hole([po[0], po[1], z], n3, clearance="M3", depth=tw)
        if k == 0:     # pivot pad, integral with the backer, touching the wall
            pp = q + n * (-tm - tb)
            bk.cyl([pp[0], pp[1], z], [-n[0], -n[1], 0], 6.0, gap)
            pf = q + n * (-tm - tb - gap)
            bk.std_hole([pf[0], pf[1], z], n3, thread="M3", depth=7.0)
        else:
            pf = q + n * (-tm - tb)
            bk.std_hole([pf[0], pf[1], z], n3, thread="M3", depth=5.5)
        K.screw([po[0], po[1], z], n3, "M3", 16)
        if k:          # push set screw beside each lower pull screw
            zs_ = z + 8.0
            S.T.std_hole([po[0], po[1], zs_], n3, thread="M3", depth=tw)
            top = q + n * (b_out - 0.5)
            K.setscrew([top[0], top[1], zs_], n3, "M3", 12)
    return [(g.name, g, I, "optics"), (bk.name, bk, I, "mech")], tuple(bpos)


def cover_screws(L: Lay2, S: Shell, K: Kit, pts, dowels):
    """M3 through a 12 mm cover boss into a tapped tray boss; 2 dowels across the split."""
    za = L.za
    for x, y in pts:
        S.boss(x, y)
        S.C.std_hole([x, y, za + 12.0], [0, 0, -1], clearance="M3", depth=12.0)
        S.T.std_hole([x, y, za], [0, 0, -1], thread="M3", depth=10.0)
        K.screw_at([x + CLR[3] / 2, y, za + 12.0], "M3", on="cover")
    for x, y in dowels:
        S.boss(x, y)
        S.C.hole([x, y, za], [0, 0, 1], 4.0, 6.5)
        S.T.hole([x, y, za], [0, 0, -1], 4.0, 6.5)
        K.pin([x, y, za + 6.0], 4, 12)


def bay_foot(L: Lay2, S: Shell, K: Kit, P: Part, xc, y0, y1, z_floor, travel_y, slot_w):
    """Foot slots on a carrier: 2 x M4 + ISO 7089 washers into the tapped bay floor."""
    ym = (y0 + y1) / 2
    for dx in (-12.0, 12.0):
        P.slot([0, 0, z_floor - EPS], [1, 0, 0], [0, 1, 0], (xc + dx, ym - travel_y), (xc + dx, ym + travel_y),
               slot_w, 6.0 + 2 * EPS)
        S.T.std_hole([xc + dx, ym, z_floor], [0, 0, -1], thread="M4", depth=6.0)
        K.screw([xc + dx, ym, z_floor + 6.0], [0, 0, -1], "M4", 12, washer="washer")


def foil_screws(K: Kit, P, pts, y_face, u, depth):
    """M3 + large washers (GOST 6958, 9 mm) through 6 mm foil holes: +-1.5 mm X/Z."""
    for x, z in pts:
        P.std_hole([x, y_face, z], [0, u, 0], thread="M3", depth=depth)
        K.screw([x, y_face - u * 0.12, z], [0, u, 0], "M3", 6, washer="washer_large_gost")


# -------------------------------------------------------------------------------------------
# modules
# -------------------------------------------------------------------------------------------
def modules(L: Lay2):
    """[(name, Part, M_local, group)] for both modules; L.kits holds the fastener placements."""
    out = []
    I = mat()
    za, pc, ch = L.za, L.pc, L.ch
    hw, wz, wt = L.win
    zfl = L.zt0 + 6.0                                  # bay floors (6 mm thick, tapped M4 through)
    ywl = L.w75 / 2 + pc + BOSS_OFF                    # line bosses
    L.kits = {}
    # ======================= receiver =====================================================
    sf, ys = L.sf_rx, L.y_stop
    F, n, d = mirror_frame(L, "rx")
    yg = L.y_pix - 1.0                                 # sensor package front
    ybf = yg + 3.4                                     # board front
    so = 3.0
    yu = ybf + 1.6 + so                                # carrier upright front
    foot = 22.0
    yb1 = yu + 6.0 + foot + L.tr["sensor_focus"] + 1.0
    yb0 = yg - L.tr["sensor_focus"] - 1.5
    S = Shell(L, "rx", ((-1.0, 0.0), -L.xw), rect(L.xw + 20.0, sf, 8.0, 62.0),
              "receiver tray: pockets from the parting face; outside follows the pockets (2nd setup from the "
              "bottom); 45 deg face: mirror screws; bolts to the saddle bracket through the low tab (2 x M5)",
              "receiver cover: mirror image of the tray pockets; 13 x M3 on bosses + 2 dowels")
    K = Kit("rx")
    fr = front(F, n)
    S.cut(rect(L.xw - EPS, L.xw + 2.0, -L.tr["baffle_slit_mm"] / 2, L.tr["baffle_slit_mm"] / 2), ch, pad=False)
    S.cut(rect(L.xw + 2.0 - pc, L.xw + 2.0 + wt + pc, -wz / 2 - pc, wz / 2 + pc), hw / 2 + pc)
    S.cut(fr(rect(L.xw + 2.0 + wt, sf + 8.0, -CH_Y, CH_Y)), ch)
    for el in L.L1:
        a, b = box_x(el, pc)
        S.cut(rect(a, b, -L.w75 / 2 - pc, L.w75 / 2 + pc), L.D75 / 2 + pc)
    S.cut(fr(rect(sf - CH_ARM, sf + CH_ARM, -10.0, ys - 6.06)), ch)
    S.cut(rect(sf - CH_ARM, sf + CH_ARM, ys - 6.06 - EPS, ys - 0.06 + EPS), 3.0, pad=False)
    S.cut(rect(sf - 21.0, sf + 21.0, ys - 0.06, ys + 8.0), 25.0)
    S.cut(rect(sf - CH_ARM, sf + CH_ARM, ys + 8.0 - EPS, yb0 + EPS), 15.5)
    l2 = [(e[0] - sf, e[1], e[2] - sf, e[3]) for e in L.L2]
    for el in l2:
        a, b = box_x(el, pc)
        S.cut(rect(sf - L.w40 / 2 - pc, sf + L.w40 / 2 + pc, a, b), L.D40 / 2 + pc)
    S.cut(rect(sf - 22.0, sf + 22.0, yb0, yb1), za - zfl, 39.0, floor=6.0)
    S.cut(rect(sf - 8.0, sf + 8.0, yb1 - EPS, yb1 + WALL + EPS), za - 2.0, 0, pad=False)   # sensor cable exit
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
    fparts, mboss = fold(L, S, K, "rx", I)
    out += fparts
    foil = Part("tls2v2_stop_foil", kind="bought", color="#b8bcc2", material="0.12 mm stainless stencil, 0.6 mm square stop, 2 x 6 mm holes")
    foil.box([sf - 19.0, ys - 0.06, za + FOIL_Z[0]], [sf + 19.0, ys + 0.06, za + FOIL_Z[1]])
    foil.box([sf - 0.3, ys - 1, za - 0.3], [sf + 0.3, ys + 1, za + 0.3], op="cut")
    fp = [(sf - 13.0, za + FOIL_SCREW_Z), (sf + 13.0, za + FOIL_SCREW_Z)]
    for x, z in fp:
        foil.thru([x, ys - 1, z], [0, 1, 0], 6.0, 2.0)
    out.append((foil.name, foil, I, "optics"))
    foil_screws(K, S.T, fp, ys - 0.06, -1, WALL + 0.5)
    sc = Part("tls2v2_sensor_carrier", kind="printed", color="#7b8492", material=AL, infill="PETG: 60 %",
              orientation="on the foot",
              notes=f"upright, 4 standoffs (M2.5), foot with 2 slots: focus +-{L.tr['sensor_focus']:g}, X +-{L.tr['sensor_x']:g}; "
                    "roll on the board's own holes")
    sc.box([sf - 19.0, yu, zfl], [sf + 19.0, yu + 6.0, za + 38.0])
    sc.box([sf - 19.0, yu + 6.0 - EPS, zfl], [sf + 19.0, yu + 6.0 + foot, zfl + 6.0])
    bd = Part("tls2v2_sensor_board", kind="bought", color="#1f6f43",
              material="TCD1304 board 75 x 35 x 1.6 (pixel line vertical), CDIP-22")
    bd.box([sf - 17.5, ybf, za - 37.5], [sf + 17.5, ybf + 1.6, za + 37.5])
    bd.box([sf - 5.1, yg, za - 20.8], [sf + 5.1, ybf + EPS, za + 20.8])
    for dz_ in (-34.5, 34.5):
        for dx_ in (-14.5, 14.5):
            sc.cyl([sf + dx_, yu + EPS, za + dz_], [0, -1, 0], 6.0, so + EPS)
            sc.std_hole([sf + dx_, ybf + 1.6, za + dz_], [0, 1, 0], thread="M2.5", depth=so + 5.0)
            bd.thru([sf + dx_, ybf - 1, za + dz_], [0, 1, 0], 3.2, 4.0)
            K.screw_at([sf + dx_ + 1.6, ybf, za + dz_], "M2.5")
    bay_foot(L, S, K, sc, sf, yu + 6.0, yu + 6.0 + foot, zfl, L.tr["sensor_focus"], 4.5 + 2 * L.tr["sensor_x"])
    out += [(sc.name, sc, I, "mech"), (bd.name, bd, I, "optics")]
    l2y = (l2[0][2] + l2[1][0]) / 2
    cover_screws(L, S, K, [(82.0, -ywl), (82.0, ywl), (108.6, -ywl), (108.6, ywl),
                           (sf - CH_ARM - BOSS_OFF, 35.0), (sf + CH_ARM + BOSS_OFF, 35.0),
                           (sf - 21.0 - BOSS_OFF, ys + 4.0), (sf + 21.0 + BOSS_OFF, ys + 4.0),
                           (sf - L.w40 / 2 - pc - BOSS_OFF, l2y), (sf + L.w40 / 2 + pc + BOSS_OFF, l2y),
                           (sf - 22.0 - BOSS_OFF, yb0 + 15.0), (sf + 22.0 + BOSS_OFF, yb0 + 15.0), mboss[:2]],
                 [(97.0, -ywl), (sf - 22.0 - BOSS_OFF, yb1 - 6.0)])
    L.rx_bolts = [(88.0, 40.0), (99.0, 54.0)]
    for x, y in L.rx_bolts:
        S.T.std_hole([x, y, L.zt0 + TAB_Z], [0, 0, -1], clearance="M5", depth=TAB_Z)
        K.screw([x, y, L.zt0 + TAB_Z], [0, 0, -1], "M5", 20, washer="washer")
    T, C = S.finish()
    out += [(T.name, T, I, "mech"), (C.name, C, I, "mech")]
    L.kits["rx"] = K
    # ======================= illuminator ==================================================
    xt, ya = L.sf_tx, L.y_srcA
    F, n, d = mirror_frame(L, "tx")
    yb0 = ya - foot - L.tr["source_focus"] - 1.0
    ye = ya + 16.0
    S = Shell(L, "tx", ((1.0, 0.0), -L.xw), rect(xt, -L.xw, 8.0, 62.0),
              "illuminator tray: as the receiver tray; heatsink opening in the end wall",
              "illuminator cover: mirror image of the tray pockets; 9 x M3 on bosses + 2 dowels")
    K = Kit("tx")
    fr = front(F, n)
    S.cut(rect(-L.xw - 2.0, -L.xw + EPS, -L.tr["baffle_slit_mm"] / 2, L.tr["baffle_slit_mm"] / 2), ch, pad=False)
    S.cut(rect(-L.xw - 2.0 - wt - pc, -L.xw - 2.0 + pc, -wz / 2 - pc, wz / 2 + pc), hw / 2 + pc)
    S.cut(fr(rect(xt - 8.0, -L.xw - 2.0 - wt, -CH_Y, CH_Y)), ch)
    for el in L.COL:
        a, b = box_x(el, pc)
        S.cut(rect(a, b, -L.w75 / 2 - pc, L.w75 / 2 + pc), L.D75 / 2 + pc)
    S.cut(fr(rect(xt - CH_Y, xt + CH_Y, -10.0, yb0 + EPS)), ch)
    S.cut(rect(xt - 22.0, xt + 22.0, yb0, ye), za - zfl, 26.0, floor=6.0)
    S.cut(rect(xt - 21.0, xt + 21.0, ye - EPS, ye + WALL + EPS), 21.0, pad=False)             # heatsink opening
    for k, el in enumerate(L.COL):
        out.append((f"tls2v2_col_{'ab'[k]}", strip_lens(f"tls2v2_col_{'ab'[k]}", el, L.D75, L.w75, "K9 biconvex D75 f200"),
                    mat(None, (0, 0, za)), "optics"))
    W = Part("tls2v2_window_tx", kind="bought", color="#cfe8f0", opacity=0.35,
             material=f"float glass {hw:g} x {wz:g} x {wt:g}, bonded in its pocket")
    W.box([-L.xw - 2.0 - wt, -wz / 2, za - hw / 2], [-L.xw - 2.0, wz / 2, za + hw / 2])
    out.append((W.name, W, I, "optics"))
    fparts, mboss = fold(L, S, K, "tx", I)
    out += fparts
    sl = Part("tls2v2_slit_carrier", kind="printed", color="#7b8492", material=AL, infill="PETG: 60 %",
              orientation="on the foot",
              notes=f"slit foil on the front face (2 x M3 + large washers in 6 mm holes: +-1.5 X/Z), diffuser + LED "
                    f"star in the back pocket, heatsink on thermal tape; foot slots: focus +-{L.tr['source_focus']:g}")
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
    foil_screws(K, sl, fp, ya + 0.06, 1, 6.0)
    df = Part("tls2v2_diffuser", kind="bought", color="#f4f4f4", opacity=0.6, material="opal diffuser 32 x 32 x 2")
    df.box([xt - 16, ya + 5.0, za - 16], [xt + 16, ya + 7.0, za + 16])
    led = Part("tls2v2_led_heatsink", kind="bought", color="#555b63",
               material="LED on 20 mm star + 40 x 40 x 20 heatsink (thermal tape); leads out through the end-wall opening")
    led.cyl([xt, ya + 10.06 - 1.6, za], [0, 1, 0], 20.0, 1.6 + EPS)
    led.box([xt - 20, ya + 10.06, za - 20], [xt + 20, ya + 30.06, za + 20])
    bay_foot(L, S, K, sl, xt, ya - foot, ya, zfl, L.tr["source_focus"], 4.5)
    out += [(sl.name, sl, I, "mech"), (sf_.name, sf_, I, "optics"), (df.name, df, I, "optics"), (led.name, led, I, "optics")]
    cover_screws(L, S, K, [(-72.0, -ywl), (-72.0, ywl), (-86.0, -ywl), (-86.0, ywl),
                           (xt - CH_Y - BOSS_OFF, 30.0), (xt + CH_Y + BOSS_OFF, 30.0),
                           (xt - 22.0 - BOSS_OFF, 70.0), (xt + 22.0 + BOSS_OFF, 70.0), mboss[:2]],
                 [(-79.0, -ywl), (xt - 22.0 - BOSS_OFF, ye - 6.0)])
    L.tx_bolts = [(-66.0, 40.0), (-66.0, 54.0)]
    for x, y in L.tx_bolts:
        S.T.std_hole([x, y, L.zt0 + TAB_Z], [0, 0, -1], clearance="M5", depth=TAB_Z)
        K.screw([x, y, L.zt0 + TAB_Z], [0, 0, -1], "M5", 20, washer="washer")
    T, C = S.finish()
    out += [(T.name, T, I, "mech"), (C.name, C, I, "mech")]
    L.kits["tx"] = K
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
    L.sweep = sorted([float(z) for z in V(L.q["ring_scan_z_mm"])] + [zs] + [float(z) for z in range(0, int(V(L.q["sweep_z_max_mm"])) + 1, 40)])
    H = modules(L)
    B = beams(L)
    LT = [x for x in t1.lathe(L, plate=V(L.q["ref_plate_mm"])) if x[0] != "lathe_chuck125"]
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
            P.std_hole([x, y + zb, z_top], [0, 0, -1], thread="M5", depth=12.0)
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
    q = [("beam_vs_head", {"command": "inspect.interference", "params": {"bodies": beam_names, "against": solids}}),
         ("head_vs_lathe_rest", {"command": "inspect.interference", "params": {"bodies": solids, "against": lat_rest}}),
         ("beam_vs_lathe_rest", {"command": "inspect.interference",
                                 "params": {"bodies": beam_names, "against": [n for n in lat_rest if n != "work_d100"]}}),
         ("head_vs_lathe_sweep", {"command": "inspect.interference", "params": {"bodies": solids, "against": lat_sweep}}),
         ("clearance_rest", {"command": "inspect.clearance", "params": {"bodies": solids, "against": lat_rest, "clearance": 15.0}}),
         ("clearance_sweep", {"command": "inspect.clearance", "params": {"bodies": solids, "against": lat_sweep, "clearance": 15.0}}),
         ("measure", {"command": "inspect.measure", "params": {"bodies": solids}})]
    # fit script: the head alone with SolidCraft's standard fasteners (no lathe, no beams)
    fit = []
    for n, P, M, g in H:
        fit += emit(P, n, t1.world(M, zb))
    for n, P, g in br:
        fit += emit(P, n)
    fit += fastener_cmds(L.kits.values(), zb)
    qa = [("solid_vs_solid", {"command": "inspect.interference", "params": {}}),
          ("fasteners", {"command": "inspect.fastener_rationalize", "params": {}}),
          ("holes", {"command": "inspect.holes", "params": {}})]
    fit += [c for _, c in qa]
    fit.append({"command": "file.export", "params": {"format": "step", "path": os.path.join(CAD, "step", "tls2v2_head.step")}})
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
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(2) as ex:
        fa = ex.submit(sclib.run_script, fit, os.path.join(TMP, "tls2v2_fit.json"), save=sc, results=True)
        fb = ex.submit(sclib.run_script, cmds, os.path.join(TMP, "tls2v2.json"), results=True)
        resa, res = fa.result(), fb.result()
    for r_ in (resa, res):
        if not isinstance(r_, list):
            raise SystemExit(json.dumps(r_)[:3000])
    if os.path.exists(sc + ".bak"):
        os.remove(sc + ".bak")
    R = {k: r for (k, _), r in zip(q, res[-len(q):])}
    R.update({k: r for (k, _), r in zip(qa, resa[-len(qa) - 1:-1])})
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
    ss = R["solid_vs_solid"]

    def lab(x, k):
        part = x.get(k + "_part") or {}
        return part.get("component") or x[k]
    rep["solid_vs_solid"] = [dict(a=lab(x, "a"), b=lab(x, "b"), volume_mm3=round(x["volume_mm3"], 2))
                             for x in ss.get("interferences", [])
                             if x["volume_mm3"] >= 1.0 and not str(x.get("intent", "")).startswith("intended")]
    te = ss.get("thread_engagements", [])
    rep["thread_engagements"] = dict(count=len(te), min_mm=round(min((t["engagement_length_mm"] for t in te), default=0), 2),
                                     by_size={})
    for t in te:
        d_ = rep["thread_engagements"]["by_size"].setdefault(t["designation"], [99.0, 0])
        d_[0] = round(min(d_[0], t["engagement_length_mm"]), 2)
        d_[1] += 1
    rep["fasteners"] = R["fasteners"]
    rep["holes"] = [dict(diameter=g["diameter"], depth=g["depth"], through=g["through"], thread=g.get("thread"),
                         quantity=g["quantity"]) for g in R["holes"].get("groups", [])]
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
    for sk in R["fasteners"].get("skus", []):
        hw[f"{sk['family']} {sk['size']} x {sk['length']:g}"] = sk["count"]
    for K in L.kits.values():
        for it in K.items:
            if it["family"].startswith("washer"):
                k = f"{it['family']} {it['size']}"
                hw[k] = hw.get(k, 0) + 1
    rep["hardware"] = dict(sorted(hw.items()))
    # raw stock: each made part from a plate of standard thickness, outline + 3 mm per side
    plates = [6, 8, 10, 12, 15, 20, 25, 30, 35, 40, 45, 50, 60, 70, 80, 100]
    eur = V(L.q["al_plate_eur_per_kg"])
    st = []
    for n_ in made:
        sz = rep["bodies"][n_]["size_mm"]
        tt = next(t for t in plates if t >= sz[2] + 1.0)
        a_, b_ = sz[0] + 6.0, sz[1] + 6.0
        kg = a_ * b_ * tt * 2.70e-6
        st.append(dict(part=n_, stock_mm=[round(a_), round(b_), tt], kg=round(kg, 2), eur=round(kg * eur, 1)))
    rep["stock"] = dict(parts=st, kg=round(sum(x["kg"] for x in st), 2), eur=round(sum(x["eur"] for x in st)),
                        note=f"6082 plate at EUR {eur:g}/kg cut to size (assumption, not a quote); machining not included")
    return rep


def write_md(L, rep, zb, zs):
    p = os.path.join(ROOT, "docs", "cad", "tls2v2.md")
    bad_beam = [b for b in rep["beam_contacts"] if not b["intended"]]
    m = rep["mass_g_estimate"]
    tr = L.tr
    with open(p, "w") as f:
        f.write("# TLS-2 v2.2 head: two covered modules, tray + cover, strip lenses (CAD)\n\n"
                "Generated by `python3 cad/gen/tls2v2.py` (do not edit). Status: **modelled only**; nothing machined, "
                "printed or fitted. Optics: TLS-2e, the 274 mm receiver of `docs/optics/short-path.md` (L1 D75 f200 + f150, "
                "L2 gap 18), from `cad/reports/tls2_layout.json` (ray-trace predictions); strip sizes from "
                "`docs/optics/strip-lenses.md`. Issues #32 (v2), #36 (v2.1: fewer parts, covered, fully modelled) and #41 (v2.2: lighter, less stock, SolidCraft standard fasteners).\n\n"
                "![both modules closed on the saddle brackets](../figures/cad/tls2v2_iso.png)\n\n"
                "![covers off: trays with glass, mirrors, carriers and screws](../figures/cad/tls2v2_iso_open.png)\n\n"
                "![top view, covers off, chief ray (red) through both folds](../figures/cad/tls2v2_top.png)\n\n")
        f.write("## Design\n\n"
                "- **Two modules** on the carriage (owner, 2026-12-21: the scanner is attached to the carriage and moves "
                "along Z with it), each bolted with 2 x M5 to its own TLS-1 saddle bracket: receiver (window, L1 strip "
                "pair, rx fold, stop, L2 strip pair, TCD1304) and illuminator (window, collimator strip pair, tx fold, "
                "slit, diffuser, LED). The cross slide moves under both on its own.\n"
                f"- **Tray + cover per module**, split on the beam plane. Every pocket is a prism from the parting face; "
                f"the outside follows the pockets ({WALL:g} mm walls, {FLOOR:g} mm floors and roofs, 5 mm under the "
                "tapped bay floors), so each tray and cover is a pocket setup, a second setup for the stepped outside and "
                "the 45 deg face (mirror screws); the same files print for prototypes. Cover screws sit on 12 mm bosses "
                "(no deep counterbores). The cover is the light-tight enclosure: only the slot baffle, the sensor cable "
                "exit and the heatsink opening go through the walls.\n"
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
                "Hardware: SolidCraft standard parts (`parts.insert`) in SolidCraft standard holes (`solid.hole`: tapped to the ISO 2306 drill, "
                "ISO 273 clearance); screw lengths of the cover and board screws chosen by SolidCraft (`auto_length`, 1.5 d engagement); "
                f"SolidCraft finds **{rep['thread_engagements']['count']}** screws seated in tapped holes of their own thread, "
                f"shortest engagement {rep['thread_engagements']['min_mm']} mm (per size, shortest and count: "
                f"{rep['thread_engagements']['by_size']}).\n\n"
                "| Item | Qty |\n|---|---|\n")
        for k, v in rep["hardware"].items():
            f.write(f"| {k} | {v} |\n")
        f.write("\nDimensions are SolidCraft's library values; the ISO texts were not checked here (**unverified**).\n\n")
        stv = rep["stock"]
        f.write("## Raw stock\n\nEach made part from plate of a standard thickness, outline plus 3 mm per side. "
                f"{stv['note']}.\n\n| Part | Stock mm | kg | EUR |\n|---|---|---|---|\n")
        for x in stv["parts"]:
            f.write(f"| `{x['part']}` | {' x '.join(str(v) for v in x['stock_mm'])} | {x['kg']} | {x['eur']} |\n")
        f.write(f"| total | | {stv['kg']} | {stv['eur']} |\n\n")
        f.write("## Interference\n\n"
                f"Poses: rest (beam plane Z {zb:g}, cross slide also at X -100 and +100) and a Z sweep with the head on the "
                f"carriage: beam plane Z {', '.join(f'{z:g}' for z in rep['sweep_beam_plane_Z'])} (bed, spindle, D100 "
                "chuck, D100 x 200 work and tailstock moved relative to the carriage). Lathe = ModuLathe v2 bounding "
                "boxes, a Ø96 steel reference plate from the spindle flange (Z -80.3) to Z -58 with its land at "
                "Z -66..-58 (beam plane -62), and the D100 chuck (assumed outline) and work moved +22 mm onto the plate, "
                "so the chuck-rim band is at Z +2 (issues #58, #61).\n\n"
                "![beam plane on the reference plate land, Z -62](../figures/cad/tls2v2_lathe_plate.png)\n\n| Check | Overlaps |\n|---|---|\n")
        rows = [("solid vs solid (head + standard fasteners; thread engagements excluded)", rep["solid_vs_solid"]), ("beam vs non-optical parts", bad_beam),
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
                "position.\n"
                "- Raw stock is set by the L shape of each module (the receiver tray and cover need 246 x 116 plate); "
                "splitting each L into two straight bars would cut stock by about a third but adds parts and a joint in "
                "the beam path.\n"
                "- Stock price per kg is an assumption; machining time, not stock, will dominate the cost of machined "
                "parts.\n"
                "- The lathe and beam checks use the made and optical parts; the fasteners are checked in the head-only "
                "fit script (`cad/sc/tls2v2_head.sc`).\n")


def renders(L, H, B, LT, br, zb, zs):
    os.makedirs(FIG, exist_ok=True)

    fx = fastener_cmds(L.kits.values(), zb)
    fxo = fastener_cmds(L.kits.values(), zb, covers=False)

    def shoot(name, items, cam, w=1600, h=1000, extra=()):
        cm = []
        for n, P, M, op, col in items:
            cm += emit(P, n, M, color=col, opacity=op)
        cm += list(extra)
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
        if n.startswith("lathe_ref_plate"):
            return 0.9, "#4f7fb8"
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
    shoot("tls2v2_iso", head + brk, cam(c0, 0.7, 0.55, 640), extra=fx)
    shoot("tls2v2_iso_open", nob + beam + brk, cam(c0, 2.5, 0.6, 640), extra=fxo)
    shoot("tls2v2_top", nob + chief + [x for x in beam if x[0] != "beam_chief"], cam(c0, 0.0, 1.5707, 600), h=900)
    rx_c = [L.sf_rx - 20, zb + 70, 20]
    shoot("tls2v2_rx_open", [x for x in nob if "_rx" in x[0] or "L1" in x[0] or "L2" in x[0] or "stop" in x[0]
                             or "sensor" in x[0]] + beam, cam(rx_c, 2.3, 0.5, 330), w=1500, h=1000, extra=fastener_cmds([L.kits["rx"]], zb, covers=False))
    tx_c = [L.sf_tx + 10, zb + 30, 20]
    shoot("tls2v2_tx_open", [x for x in nob if "_tx" in x[0] or "col" in x[0] or "slit" in x[0]
                             or "led" in x[0] or "diffuser" in x[0]] + beam, cam(tx_c, 0.8, 0.5, 260), w=1500, h=1000, extra=fastener_cmds([L.kits["tx"]], zb, covers=False))
    shoot("tls2v2_lathe_rest", head + brk + lat, cam([0, zb + 20, -20], 0.75, 0.5, 1100), w=1700, h=1100)
    shoot("tls2v2_lathe_scan", head + brk + lat_at(zs) + chief, cam([0, zb - 40, 0], 0.75, 0.5, 800), w=1700, h=1100)
    zpl = min(float(z) for z in V(L.q["ring_scan_z_mm"]))
    shoot("tls2v2_lathe_plate", head + brk + lat_at(zpl) + chief, cam([0, zb - 40, 0], 0.75, 0.5, 800), w=1700, h=1100)
    zmax = L.sweep[-1]
    shoot("tls2v2_lathe_zmax", head + brk + lat_at(zmax) + chief, cam([0, zb + 40, 0], 0.75, 0.5, 900), w=1700, h=1100)
    shoot("tls2v2_rx_tray", [(n, P, mat(), None, "#9aa3ae") for n, P, M, g in H if n == "tls2v2_rx_tray"],
          cam([L.sf_rx - 20, 70, 0], 2.4, 0.75, 360), w=1400, h=1000)
    shoot("tls2v2_rx_cover", [(n, P, mat(sclib.rotx(180)), None, "#9aa3ae") for n, P, M, g in H if n == "tls2v2_rx_cover"],
          cam([L.sf_rx - 20, -70, -45], 2.4, 0.75, 360), w=1400, h=1000)

if __name__ == "__main__":
    rep = run(render="--no-render" not in sys.argv)
    print(json.dumps({k: v for k, v in rep.items() if k != "bodies"}, indent=1)[:3500])
