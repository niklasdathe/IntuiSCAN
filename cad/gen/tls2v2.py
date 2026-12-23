#!/usr/bin/env python3
"""TLS-2 v2 head: two machinable modules with strip lenses and adjustable mounts (issue #32).

python3 cad/gen/tls2v2.py [--no-render]

Writes cad/sc/tls2v2_head.sc, cad/step/tls2v2_head.step, cad/stl/tls2v2_*.stl,
cad/reports/interference_tls2v2.json, docs/cad/tls2v2.md and docs/figures/cad/tls2v2_*.png.
Optics from cad/reports/tls2_layout.json (cad/gen/tls2_layout.py); mechanics from the
`tls2` and `tls2v2` sections of cad_params.yaml.

Frames as cad/gen/tls2.py: local x = unfolded path across the bed, y = machine Z minus the
beam plane, z = up (-Y_m) with the spindle axis at z = 0; world = local + (0, beam plane, 0).

Design for 3-axis milling (and printing the same files), v2.3 (issue #64), v2.4 (#66, #68, #69):
- tray and cover: every pocket from the parting face (setup 1), the flat outside levels from the
  back (setup 2); front recess, 45 deg mirror screws and the gland port are side operations;
- one smooth outline per module with the screw lugs blended in; every inside corner is a cutter
  radius (cad/gen/dfm.py), glass seats have T-bone reliefs;
- face-seal groove and cord gasket in the tray parting face; window behind a screwed bezel;
- checked with SolidCraft inspect.machinability (report: docs/cad/tls2v2.md).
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
import dfm  # noqa: E402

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
# tray + cover (v2.3, issue #64): split on the beam plane z = za. One smooth outline per
# module (tray and cover alike) holds a 12 mm flange band with the screw bosses inside it and a
# face-seal groove for a cord gasket; deeper levels follow the pockets in a few steps. Every
# inside corner is a cutter radius; glass seats get dogbone reliefs (cad/gen/dfm.py).
# -------------------------------------------------------------------------------------------
WALL, FLOOR, BOSS_D = 3.0, 3.0, 10.0   # v2.4 and before: wall 4 (issue #76)
TAB_Z = 10.0
TB = 6.0                               # mirror backer thickness
B_OUT = -(3.0 + TB + 1.5 + 10.0)       # outer 45 deg face: mirror 3 + backer + gap 1.5 + wall 10
FOIL_Z = (-24.0, 20.0)
FOIL_SCREW_Z = -18.5
CH_Y = 4.0         # beam channel half width in Z_m: rays use +-0.4 mm (docs/optics/strip-lenses.md)
CH_ARM = 4.0       # arm channel half width: 8 mm slot, Ø8 cutter L/D 3.9 (v2.2: 3.0)
FLANGE_H = 6.0     # (v2.4: 8, issue #76) flange band of tray and cover: the M3 cover screws clamp across it (v2.3: 12, issue #69)
FLANGE_W = 9.5     # least flange width from a pocket: groove (6.5 + 1.07) + 1.9 land
BOSS_OFF = 10.5    # screw axis from the pocket edge: tap drill (r 1.25) 1.75 mm outside the groove
# Face-seal groove for an AS568 0.070 in (1.78 mm) cord: gland depth 0.052 in, width 0.084 in
# (Marco Rubber face-seal gland table, marcorubber.com/o-ring-groove-design-face-seal.htm; not
# checked against ISO 3601-2 or the Parker handbook: unverified). Bend radius: Parker O-ring
# handbook, face type seals: inside corner radius >= 3 x cross-section (5.3 mm).
GR_C, GR_W, GR_D = 6.5, 2.13, 1.32
GR_RMIN = 3 * 1.78
R_OUT, R_IN, R_PK, R_LEV = 4.0, 6.0, 4.0, 4.0     # outline convex / concave, pocket, level corners
RELIEF_D = 6.0     # T-bone relief cutter for glass seats (drilled: L/D up to 6.3)
LEVEL_TOL = 7.0    # pad heights within this merge into one outside level
# Cover top (owner 2026-12-21 20:07): no pockets on the top faces where chips and coolant collect.
# The cover is not cored out from outside; instead its levels follow the pocket roofs closely
# (lower ceiling: heights within 3 mm merge, so no fussy 1-2 mm steps), and a lower patch enclosed by higher levels is raised (filled), so every top
# face drains over the outline edge.
COVER_LEVEL_TOL = 3.0
COVER_CORE = False
COVER_CLOSE = 10.0  # closing radius of the cover levels (fills notches between raised blocks)
# Slant bed (owner 2026-12-21 20:53): the head is bolted to the saddle and tilts with the bed about
# the spindle axis (local y). BED_TILT_DEG > 0 lifts +x, the receiver side: the receiver is
# mounted uphill so its window faces down, away from the chips. 45 deg is assumed (the bed angle
# is not recorded yet, issue #81). At the tilt, a step corner on the cover closed at both ends is
# a trough: the drain pass (cad/gen/traps.py drain_fills) fills it with a 45 deg chamfer along the
# riser foot (its face is level at a 45 deg bed and drains for any bed up to 45 deg; 3+2 setup).
BED_TILT_DEG = 45.0
DRAIN_FILL = True
COVER_FILLS = None   # {mod: [(x-z section pts, y0, y1)]}: chamfer fills, set by the drain pass
TOOLS = [2.0, 3.0, 4.0, 6.0, 8.0, 10.0]   # shop cutters for the machinability check (assumed)
BEZEL_T, WGASKET_T = 1.5, 0.5
FRONT_KEEP = 2.5   # spindle housing radius (Ø125, tls2.lathe) minus the front face (60): block width only there (#68)
OUT_CLOSE = 22.0   # outline closing radius: fills the notches between screw lugs (one smooth contour)
# Lightening pockets in the flange band, milled from the outside in the levels setup (issue #69):
# skin left under the parting face (groove 1.32 deep), outer rim, web to pads and screw bosses,
# least width (Ø6 cutter, R3 corners).
LIGHT_SKIN, LIGHT_RIM, LIGHT_WEB, LIGHT_MIN, LIGHT_DMIN = 3.0, 2.5, 2.5, 6.0, 4.0
STOP_T = 5.0       # rx stop carrier plate (issue #66)


# Saddle bracket (issue #76): post thickness along x and a taper to a wider foot, set by the
# stiffness study (cad/gen/stiffness.py); v2.4 and before: a straight 10 mm post.
BR_T = 30.0        # post thickness at the top (v2.4: 10)
BR_TAPER = 20.0    # extra thickness at the foot
BR_WIN = 2         # windows milled through the post along y: 0 none, 2 = two triangles either side of a diagonal
BR_RIB = 8.0       # frame and diagonal width left around the windows
# tx bracket: the source module carries no imaging optics (its motion only moves the
# illumination), so a plain 20 mm post (f1 above 100 Hz for the heavier rx module) keeps its stock
# at the v2.4 size: (post, taper, windows)
BR_TX = (20.0, 0.0, 0)


def bracket_shapes(L, s):
    """The saddle bracket in module coordinates (y without the rest offset zb): base on the
    saddle (z -160..-125), post up to the 12 mm top flange under the tray, flange; post inner
    face at |x| 98, the post grows outwards. [("box", lo, hi) | ("xz", pts, y0, y1)]."""
    zt, zbr = L.zt0, 52.0
    y0, y1 = 86.0 - zbr, 110.0 - zbr
    xi = 98.0
    t, tp, win = (BR_T, BR_TAPER, BR_WIN) if s > 0 else BR_TX
    sx = lambda a, b: tuple(sorted((s * a, s * b)))
    out = []
    b0, b1 = sx(xi, xi + 10.0)
    out.append(("box", (b0, 35.0 - zbr, -160.0), (b1, y1, -125.0)))       # saddle base, 10 mm
    if t + tp > 10.0:                                                    # foot under the post only
        f0_, f1_ = sx(xi, xi + t + tp)
        out.append(("box", (f0_, y0, -160.0), (f1_, y1, -125.0)))
    post = [(xi, -125.0), (xi + t + tp, -125.0), (xi + t, zt - 12.0), (xi, zt - 12.0)]
    out.append(("xz", [(s * x, z) for x, z in post], y0, y1))
    if win:
        # two windows either side of a diagonal from the inner foot to the outer top: the post
        # becomes a triangulated frame (corners R3 for a Ø6 cutter)
        import shapely.geometry as g
        P = g.Polygon(post).buffer(-BR_RIB, join_style=2)
        d = g.LineString([(xi, -125.0), (xi + t, zt - 12.0)]).buffer(BR_RIB / 2, cap_style=2)
        W = P.difference(d)
        for w in getattr(W, "geoms", [W]):
            w = w.buffer(-3.0, join_style=2).buffer(3.0, join_style=1, quad_segs=3)
            if w.area > 50.0:
                out.append(("xzcut", [(s * x, z) for x, z in list(w.exterior.coords)[:-1]], y0, y1))
    a0, a1 = sx(90.0, 98.0)
    out.append(("box", (a0, 40.0 - zbr, -140.0), (a1, 75.0 - zbr, -125.0)))
    f0, f1 = (78.0, max(110.0, xi + t)) if s > 0 else (-max(110.0, xi + t), -60.0)
    out.append(("box", (f0, y0, zt - 12.0), (f1, y1, zt)))
    return out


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


def levels(hs, tol=LEVEL_TOL):
    """Merge pad heights into outside levels: each height is raised to the top of its cluster."""
    u = sorted(set(round(h, 3) for h in hs if h))
    groups, cur = [], []
    for h in u:
        if cur and h - cur[0] > tol:
            groups.append(cur)
            cur = []
        cur.append(h)
    if cur:
        groups.append(cur)
    m = {}
    for g in groups:
        for h in g:
            m[h] = g[-1]
    return lambda h: m.get(round(h, 3), h)


class Shell:
    """v2.3 tray + cover. Pockets (cut) are milled from the parting face; the outside is one
    outline per module (flange band) plus a few deeper levels that follow the pockets."""

    def __init__(self, L: Lay2, mod, keep, tab, notes_t, notes_c):
        self.L = L
        self.mod = mod
        self.keep = keep           # (n, c): solids clipped to n.p <= c (module front face)
        self.tab = tab
        self.pads, self.cuts, self.bosses, self.keepout, self.seal_extra, self.ports = [], [], [], [], [], []
        self.flipped = set()       # cover screws put in from below (under a drain chamfer)
        self.cover_screws, self.kit = [], None
        self.front_keep = None
        self.T, self.C = Rec(), Rec()
        self.notes = (notes_t, notes_c)
        self.info = {}
        if tab:                    # bracket pad: part of the full-depth level, flat bottom
            self.solid(tab, L.za - L.zt0, 0)

    def cut(self, poly, ht, hc=None, pad=True, floor=FLOOR, roof=FLOOR, seat=False, seal=True, r=R_PK):
        hc = ht if hc is None else hc
        self.cuts.append((poly, ht, hc, seat, seal, r))
        if pad:
            self.solid(offset_convex(poly, WALL), ht + floor if ht else 0, hc + roof if hc else 0)

    def solid(self, poly, ht, hc):
        q = t1.clip(poly, np.asarray(self.keep[0], float), self.keep[1])
        if len(q) >= 3:
            self.pads.append((q, ht, hc))

    def boss(self, x, y, d=BOSS_D, h=FLANGE_H, screw=True):
        self.bosses.append((x, y, d, h, screw))

    def port(self, x, y_in, z, u, what):
        """Cable gland port: M12x1.5 tapped through the end wall below the flange (EN 62444 gland)."""
        self.ports.append((x, y_in, z, u, what))

    def hole_h(self, p, u, d, length, zpart):
        (self.T if zpart < self.L.za else self.C).thru(list(p), list(u), d, length)

    def _half(self):
        g, _ = dfm._sh()
        if self.keep[0][0] < 0:
            return g.box(-self.keep[1], -1e3, 1e3, 1e3)
        return g.box(-1e3, -1e3, self.keep[1], 1e3)

    def finish(self):
        g, o = dfm._sh()
        L, za = self.L, self.L.za
        T = Part(f"tls2v2_{self.mod}_tray", kind="printed", color="#3d434c", material=AL,
                 infill="PETG: 4 walls, 40 %", orientation="parting face up", notes=self.notes[0])
        C = Part(f"tls2v2_{self.mod}_cover", kind="printed", color="#565e6b", material=AL,
                 infill="PETG: 4 walls, 40 %", orientation="parting face up (pockets up)",
                 print_matrix=mat(sclib.rotx(180)), notes=self.notes[1])
        half = self._half()
        pads = [(g.Polygon(q), ht, hc) for q, ht, hc in self.pads]
        sealed = o.unary_union([g.Polygon(q) for q, ht, hc, seat, seal, r in self.cuts if seal and ht and hc]
                               + [g.Polygon(q) for q in self.seal_extra])
        # groove centreline: pockets grown by GR_C, notches closed so the cord bends >= GR_RMIN
        gc = dfm.closing(sealed.buffer(GR_C, join_style=2, mitre_limit=10.0), 7.0)
        gc = dfm.polys(gc)[0]
        squares = []
        for x, y, d, h, s in self.bosses:      # screw lug: boss square blended into the flange at 45 deg
            q = o.nearest_points(sealed, g.Point(x, y))[0]
            u = np.array([q.x - x, q.y - y])
            u = u / (np.linalg.norm(u) or 1.0)
            r_ = d / 2 + 0.5
            c2 = (x + u[0] * 8.0, y + u[1] * 8.0)
            squares.append(o.unary_union([g.box(x - r_, y - r_, x + r_, y + r_),
                                          g.box(c2[0] - r_ - 8, c2[1] - r_ - 8, c2[0] + r_ + 8, c2[1] + r_ + 8)]).convex_hull)
        fp = o.unary_union([p for p, _, _ in pads] + squares + [sealed.buffer(FLANGE_W, join_style=2),
                                                                gc.buffer(GR_W / 2 + 1.9, join_style=2)])
        outline = dfm.polys(dfm.closing(fp, OUT_CLOSE).intersection(half))[0]
        # 3 mm: keeps the square steps beside the narrow front block (6 mm turned them into
        # diagonals that reached towards the groove and the spindle housing, #68)
        out_pts = dfm.clean_ring(dfm.ring_pts(outline, 0.8), 3.0)
        # the cleaning may pull an edge in towards the groove: restore the land, then drop slivers
        land = gc.buffer(GR_W / 2 + 1.9, join_style=2).intersection(half)
        if not g.Polygon(out_pts).contains(land):
            out_pts = dfm.clean_ring(dfm.ring_pts(dfm.polys(g.Polygon(out_pts).union(land))[0], 0.3), 3.0)
        if self.front_keep:
            # inside the spindle-housing radius (Ø125) the outline is no wider than the bezel
            # block; from there it may widen at 45 deg, which keeps the housing edge >= the
            # block's own clearance and the groove land (#68). Cut after the cleaning.
            xf, s_, yk = self.front_keep
            xc, ln = abs(xf) + FRONT_KEEP, 40.0
            cut = []
            for sy in (-1,):             # the housing is on the -Y (headstock) side only
                q = [(abs(xf) - 1, sy * yk), (xc, sy * yk), (xc + ln, sy * (yk + ln)), (abs(xf) - 1, sy * (yk + ln))]
                cut.append(g.Polygon([(s_ * x, y) for x, y in q]))
            outline = dfm.polys(g.Polygon(out_pts).difference(o.unary_union(cut)))[0]
            out_pts = dfm.clean_ring(dfm.ring_pts(outline, 0), 1.0)
        else:
            outline = g.Polygon(out_pts)
        rad, cvx, _ = dfm.corner_radii(out_pts, R_OUT, R_IN)
        # flange band, both halves
        dfm.rprism_z(T, out_pts, za - FLANGE_H, za, rad)
        dfm.rprism_z(C, out_pts, za, za + FLANGE_H, rad)
        self.info["outline_mm2"] = outline.area
        self.info["outline_min_r"] = min(r for r in rad if r > 0)
        lev_regions = {"T": [], "C": []}
        for key, P_, idx, sgn in (("T", T, 1, -1), ("C", C, 2, 1)):
            q = levels([p[idx] for p in pads], LEVEL_TOL if key == "T" else COVER_LEVEL_TOL)
            hs = sorted(set(q(p[idx]) for p in pads if p[idx] and q(p[idx]) > FLANGE_H + 0.5))
            for h in hs:
                reg = o.unary_union([p for p, *hh in pads if hh[idx - 1] and q(hh[idx - 1]) >= h])
                reg = dfm.closing(reg, 10.0 if key == "T" else COVER_CLOSE).intersection(outline)
                if key == "C":                 # no enclosed basin on the top face
                    reg = o.unary_union([g.Polygon(pg.exterior) for pg in dfm.polys(reg)]).intersection(outline)
                for pg in dfm.polys(reg):
                    if pg.area < 50:
                        continue
                    pts = dfm.clean_ring(dfm.ring_pts(pg, 0.8), 6.0)
                    rr, _, _ = dfm.corner_radii(pts, R_LEV, R_LEV)
                    z0, z1 = (za - h, za - FLANGE_H + EPS) if key == "T" else (za + FLANGE_H - EPS, za + h)
                    dfm.rprism_z(P_, pts, z0, z1, rr)
                    lev_regions[key].append((pg, h))
        for pts, y0, y1 in (COVER_FILLS or {}).get(self.mod, []):
            dfm.rprism_y(C, pts, y0, y1, [0.0] * len(pts))        # drain chamfer (issue #81)
        # counterbores where a cover screw sits under a higher cover level
        # M3 cover screws through the flange band, from the cover top into the tray (tapped).
        # Where a higher cover level or a drain chamfer (issue #81) sits over a screw, a counterbore
        # on the top would hold coolant at the bed tilt: the screw goes in from below instead
        # (head under the tray flange, or in a counterbore from below where the tray is deeper:
        # both face down) into a thread in the cover, which is thicker there.
        cb = []
        fills = (COVER_FILLS or {}).get(self.mod, [])

        def fill_top(x, y):
            for pts_, y0, y1 in fills:
                if y0 - 4.5 < y < y1 + 4.5:
                    sec = g.Polygon(pts_).intersection(g.box(x - 4.5, -1e3, x + 4.5, 1e3))
                    if not sec.is_empty:
                        return sec.bounds[3] - za
            return 0.0

        lev_top = lambda key, x, y: max([hh for pg, hh in lev_regions[key] if pg.buffer(4.5).contains(g.Point(x, y))], default=0)
        for x, y in self.cover_screws:
            ft = max(fill_top(x, y), lev_top("C", x, y))
            if ft > FLANGE_H + 0.5:            # no counterbores on the cover top: they hold coolant
                self.flipped.add((x, y))
                tt = lev_top("T", x, y)
                if tt:                         # under a deeper tray level: counterbore from below (drains)
                    T.cyl([x, y, za - FLANGE_H], [0, 0, -1], 9.0, tt - FLANGE_H + 1.0, op="cut")
                    cb.append((x, y, -round(tt, 2)))
                self.T.std_hole([x, y, za - FLANGE_H], [0, 0, 1], clearance="M3", depth=FLANGE_H)
                self.C.std_hole([x, y, za], [0, 0, 1], thread="M3", depth=FLANGE_H + 1.0)
                self.kit.screw_at([x + CLR[3] / 2, y, za - FLANGE_H], "M3", on="tray")
                continue
            top = max(lev_top("C", x, y), ft)
            if top > FLANGE_H + 0.5:
                C.cyl([x, y, za + FLANGE_H], [0, 0, 1], 9.0, top - FLANGE_H + 1.0, op="cut")
                cb.append((x, y, round(top, 2)))
            self.C.std_hole([x, y, za + FLANGE_H], [0, 0, -1], clearance="M3", depth=FLANGE_H)
            self.T.std_hole([x, y, za], [0, 0, -1], thread="M3", depth=FLANGE_H + 1.0)
            self.kit.screw_at([x + CLR[3] / 2, y, za + FLANGE_H], "M3", on="cover")
        self.info["flipped_screws"] = sorted(self.flipped)
        self.info["counterbores"] = cb
        # lightening (core-out) from the outside, milled in the levels setup (issue #69): at each
        # outside level h, step pockets go up to v = the tallest pad (pocket depth + floor) above,
        # or to the skin under the parting face where no pocket is above; bosses, ports and the
        # bracket bolts keep a web; the bracket pad keeps a rim on the bracket flange
        keep = o.unary_union([g.Point(x, y).buffer(d / 2 + LIGHT_WEB) for x, y, d, h, s in self.bosses]
                             + [g.LineString([(x, y), (x, y + u * 20.0)]).buffer(10.0) for x, y, z, u, w in self.ports]
                             + [g.Point(x, y).buffer(r) for x, y, r in self.keepout])
        allcuts = [(g.Polygon(offset_convex(q, WALL)), ht + FLOOR if ht else 0, hc + FLOOR if hc else 0)
                   for q, ht, hc, seat, seal, r in self.cuts]
        light = {}
        for key, P_, idx in (("T", T, 1), ("C", C, 2)):
            if key == "C" and not COVER_CORE:
                light[key] = 0.0
                continue
            q = levels([p[idx] for p in pads])
            hp = [(p_, p_h[idx - 1]) for p_, *p_h in pads if p_h[idx - 1] and q(p_h[idx - 1]) > p_h[idx - 1] - 0.5
                  and not (key == "T" and self.tab is not None and p_h[0] >= L.za - L.zt0 - 1e-6)]
            hp += [(p_, hh[idx - 1]) for p_, *hh in allcuts if hh[idx - 1]]
            surf = [(outline, FLANGE_H)] + sorted(((pg, hh) for pg, hh in lev_regions[key]), key=lambda t_: t_[1])
            area = vol = 0.0
            for i, (R, h) in enumerate(surf):
                higher = [pg for pg, hh in surf[i + 1:] if hh > h + 1e-6]
                open_ = R.buffer(-LIGHT_RIM, join_style=2)
                if higher:
                    open_ = open_.difference(o.unary_union(higher).buffer(LIGHT_WEB))
                open_ = open_.difference(keep)
                vs = sorted(set([LIGHT_SKIN] + [hh for _, hh in hp if LIGHT_SKIN < hh < h - LIGHT_DMIN]))
                for v in vs:
                    blk = [pg for pg, hh in hp if hh > v + 1e-6]
                    A = open_.difference(o.unary_union(blk).buffer(LIGHT_WEB)) if blk else open_
                    A = A.buffer(-LIGHT_MIN / 2).buffer(LIGHT_MIN / 2, join_style=1)
                    for pg in dfm.polys(A):
                        if pg.area < 150:
                            continue
                        pts = dfm.clean_ring(dfm.ring_pts(pg, 0.8), 3.0)
                        rr = dfm.corner_radii(pts, R_PK, R_PK, frac=0.499)[0]
                        z0, z1 = (za - h - EPS, za - v) if key == "T" else (za + v, za + h + EPS)
                        dfm.rprism_z(P_, pts, z0, z1, rr, op="cut")
                        area += pg.area
                        vol += pg.area * (h - v)
                    open_ = open_.difference(A)       # shallower steps only outside the deeper ones
            light[key] = round(vol / 1000, 1)
        self.info["lightening_cm3"] = light
        # cable glands: M12x1.5 port through the tray end wall, gland body outside
        self.glands = []
        for x, y_in, z, u, what in self.ports:
            h = za - z
            regs = [pg for pg, hh in lev_regions["T"] if hh >= h - 1e-6] or [outline]
            ln = g.LineString([(x, y_in), (x, y_in + u * 400)])
            hits = [r_.intersection(ln) for r_ in regs]
            hits = [hh for hh in hits if not hh.is_empty]
            yo = (max(hh.bounds[3] for hh in hits) if u > 0 else min(hh.bounds[1] for hh in hits)) if hits else y_in
            T.raw("solid.hole", {"position": [x, yo + u * 0.5, z], "direction": [0, -u, 0], "thread": "M12x1.5",
                                 "depth": 14.0, "targets": ["@BODY@"]})
            gl = Part(f"tls2v2_{self.mod}_gland", kind="bought", color="#2b2f36",
                      material=f"cable gland M12x1.5, IP68 (EN 62444), for the {what}")
            gl.cyl([x, yo, z], [0, u, 0], 19.0, 4.0)
            gl.cyl([x, yo + u * (4.0 - EPS), z], [0, u, 0], 15.0, 14.0)
            self.glands.append(gl)
        self.info["ports"] = [(p[4], round(p[0], 1), round(p[2], 1)) for p in self.ports]
        # pockets
        seats_t, seats_c = [], []
        for q, ht, hc, seat, seal, r in self.cuts:
            pts = dfm.ring_pts(g.Polygon(q), 0)
            rr = [0.0] * len(pts) if seat else dfm.corner_radii(pts, r, r, frac=0.499)[0]
            c = g.Polygon(q).representative_point()
            if ht:
                dfm.rprism_z(T, pts, za - ht, za + EPS, rr, op="cut")
                if seat:
                    seats_t.append((c.x, c.y, za - ht))
            if hc:
                dfm.rprism_z(C, pts, za - EPS, za + hc, rr, op="cut")
                if seat:
                    seats_c.append((c.x, c.y, za + hc))
        if seats_t:
            dfm.dogbones(T, seats_t, RELIEF_D)
        if seats_c:
            dfm.dogbones(C, seats_c, RELIEF_D)
        # face-seal groove in the tray parting face
        gpts = dfm.clean_ring(dfm.ring_pts(gc, 0.3), 7.0)
        grad, _, _ = dfm.corner_radii(gpts, GR_C, GR_RMIN + GR_W / 2 + 0.2)
        ring = g.Polygon(gpts).exterior
        fx_ = self.front_x                 # the legs run out through the glass-recess floor: skip them there
        back = g.Polygon(gpts).exterior.difference(g.box(min(fx_, 0.0), -500, max(fx_, 0.0), 500)
                                                   .buffer(GR_W + 2.0) if fx_ else g.Point(0, 0))
        self.info["groove_land_min_mm"] = round(outline.exterior.distance(back) - GR_W / 2, 2)
        self.info["groove_to_screw_min_mm"] = min(ring.distance(g.Point(x, y)) for x, y, d, h, s in self.bosses) - GR_W / 2
        dfm.band_z(T, gpts, za - GR_D, za + EPS, GR_W, grad, op="cut")
        self.info["groove_min_r"] = min(r for r in grad if r > 0) - GR_W / 2
        self.info["groove_len_mm"] = gc.length
        gk = Part(f"tls2v2_{self.mod}_gasket", kind="bought", color="#1c1c1c",
                  material="EPDM O-ring cord 1.78 mm (AS568 0.070 in), cut to length, ends pressed onto the window gasket",
                  notes=f"{gc.length:.0f} mm; modelled compressed in its groove")
        dfm.band_z(gk, gpts, za - GR_D + 0.05, za - 0.02, GR_W - 0.3, grad, op="join")
        fx = self.front_x                                  # cord ends pressed onto the window gasket
        gk.box([min(fx, fx - 60.0 * np.sign(fx)), -60.0, za - 5.0], [max(fx, fx - 60.0 * np.sign(fx)), 60.0, za + 5.0], op="cut")
        self.gasket = gk
        for R, P in ((self.T, T), (self.C, C)):
            for k, a, kw in R.calls:
                getattr(P, k)(*a, **kw)
        return T, C


def window_front(L: Lay2, S: Shell, K: Kit, s, I, x_seal):
    """Window in a front recess (machined from the front face, setup along X): bezel recess,
    glass recess with R1.5 corners (glass R2), flat gasket frame behind the glass; the 1.5 mm laser-cut bezel
    carries the 3 mm baffle slit and clamps the glass with 4 x M3. Returns the parts."""
    za, pc, ch = L.za, L.pc, L.ch
    hw, wz, wt = L.win
    xf = s * L.xw
    gy, gz = wz / 2 + pc, hw / 2 + pc
    by, bz = gy + 2.0, gz + 7.0          # 2 mm lip on the sides; screws above and below the glass
    org = [xf, 0.0, 0.0]
    xd, yd = [0.0, float(s), 0.0], [0.0, 0.0, 1.0]

    def yz(pts):
        return [(s * y, z) for y, z in pts]
    # bezel step runs out through both sides of the front block (no side rim: the block is
    # only as wide as the bezel, issue #68), so it is one open step milled from the front
    brect = yz([(-by - 3.0, za - bz), (by + 3.0, za - bz), (by + 3.0, za + bz), (-by - 3.0, za + bz)])
    grect = yz([(-gy, za - gz), (gy, za - gz), (gy, za + gz), (-gy, za + gz)])
    rb = [0.0] * 4
    # recesses cut in both halves (each body only meets its own side)
    for P_ in (S.T, S.C):
        P_.rprism_any(org, xd, yd, brect, BEZEL_T, rb)
        # R1.5 recess corners (Ø3 cutter, setup along X); the glass and gasket have R2 corners
        P_.rprism_any([xf + s * BEZEL_T, 0, 0], xd, yd, grect, wt + WGASKET_T, [1.5] * 4)
    S.solid(rect(xf, xf + s * 14.0, -by, by), bz + 3.0, bz + 3.0)
    S.front_keep = (xf, s, by)
    # seal line: narrows at 45 deg from the lens pockets to the channel, so its legs (y +-10.5)
    # end on the window gasket inside the glass recess
    hw_l = L.w75 / 2 + pc
    # legs stay straight past the narrow block, and the 45 deg flare ends before the first pocket
    x1 = xf + s * min(FRONT_KEEP + 3.0, abs(x_seal - xf) - (hw_l - CH_Y) - 0.5)
    x2 = x1 + s * (hw_l - CH_Y)
    S.seal_extra.append([(xf - s * 3.0, -CH_Y), (x1, -CH_Y), (x2, -hw_l), (x_seal, -hw_l),
                         (x_seal, hw_l), (x2, hw_l), (x1, CH_Y), (xf - s * 3.0, CH_Y)][::s])
    W = Part(f"tls2v2_window_{'rx' if s > 0 else 'tx'}", kind="bought", color="#cfe8f0", opacity=0.35,
             material=f"float glass {hw:g} x {wz:g} x {wt:g}, corners R2, clamped by the bezel on a {WGASKET_T:g} mm gasket")
    x0 = xf + s * BEZEL_T
    wrect = yz([(-wz / 2, za - hw / 2), (wz / 2, za - hw / 2), (wz / 2, za + hw / 2), (-wz / 2, za + hw / 2)])
    dfm.rprism(W, wrect, [x0, 0.0, 0.0], xd, yd, wt, [2.0] * 4)
    G = Part(f"tls2v2_window_gasket_{'rx' if s > 0 else 'tx'}", kind="bought", color="#1c1c1c",
             material=f"{WGASKET_T:g} mm EPDM sheet, die-cut frame {hw:g} x {wz:g}, opening 12 x {2 * ch:g}")
    x1 = x0 + s * wt
    dfm.rprism(G, wrect, [x1, 0.0, 0.0], xd, yd, WGASKET_T, [2.0] * 4)
    G.box([min(x1, x1 + s * WGASKET_T) - 1, -6.0, za - ch], [max(x1, x1 + s * WGASKET_T) + 1, 6.0, za + ch], op="cut")
    B = Part(f"tls2v2_bezel_{'rx' if s > 0 else 'tx'}", kind="machined", color="#aab2bb",
             material="1.5 mm stainless sheet, laser cut", notes=f"{2 * by - 0.4:.1f} x {2 * bz - 0.4:.1f}, R2 corners, "
                                                               f"baffle slit {L.tr['baffle_slit_mm']:g} x {2 * ch:g}, 4 x M3 clearance")
    bo = yz([(-by + 0.2, za - bz + 0.2), (by - 0.2, za - bz + 0.2), (by - 0.2, za + bz - 0.2), (-by + 0.2, za + bz - 0.2)])
    dfm.rprism(B, bo, org, xd, yd, BEZEL_T, [2.0] * 4)
    sw = L.tr["baffle_slit_mm"]
    B.slot(org, xd, yd, (0.0, za - ch), (0.0, za + ch), sw, BEZEL_T + 2 * EPS, op="cut")
    pts = [(y, za + k * (gz + 3.5)) for y in (-8.0, 8.0) for k in (-1, 1)]
    for y, z in pts:
        B.thru([xf - s * EPS, y, z], [s, 0, 0], CLR[3], BEZEL_T + 2 * EPS)
        (S.T if z < za else S.C).std_hole([xf + s * BEZEL_T, y, z], [s, 0, 0], thread="M3", depth=6.0)
        K.screw([xf, y, z], [s, 0, 0], "M3", 6)
    S.front_x = xf + s * (BEZEL_T + wt + WGASKET_T)       # glass recess floor: the cord ends here
    return [(W.name, W, I, "optics"), (G.name, G, I, "mech"), (B.name, B, I, "mech")]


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
    S.cut(poly(lm / 2 + 3, b_in, 0.5), hm / 2 + 3, r=4.0)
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
    """M3 through the cover flange into the tray flange (tapped through); 2 dowels across the split."""
    za = L.za
    S.kit = K
    for x, y in pts:
        S.boss(x, y)
        S.cover_screws.append((x, y))       # holes and seats chosen in Shell.finish (levels known)
    for x, y in dowels:
        S.boss(x, y, screw=False)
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
    global COVER_FILLS
    if DRAIN_FILL and COVER_FILLS is None:
        import traps
        L.drain_log = traps.drain_fills(sys.modules[__name__], BED_TILT_DEG)
    out = []
    I = mat()
    za, pc, ch = L.za, L.pc, L.ch
    hw, wz, wt = L.win
    zfl = L.zt0 + 6.0                                  # bay floors (6 mm thick, tapped M4 through)
    ywl = L.w75 / 2 + pc + BOSS_OFF                    # line bosses
    L.kits = {}
    L.shell_info = {}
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
    xg = L.xw + BEZEL_T + wt + WGASKET_T                  # glass recess floor
    S.cut(fr(rect(xg - EPS, sf + 8.0, -CH_Y, CH_Y)), ch)
    for el in L.L1:
        a, b = box_x(el, pc)
        S.cut(rect(a, b, -L.w75 / 2 - pc, L.w75 / 2 + pc), L.D75 / 2 + pc, seat=True)
    y_wall = ys - 0.06 - STOP_T - 0.6                  # stop pocket back wall (carrier + 0.6 gap)
    S.cut(fr(rect(sf - CH_ARM, sf + CH_ARM, -10.0, y_wall - 2.0)), ch)      # 2 mm wall to the stop pocket
    S.cut(rect(sf - CH_ARM, sf + CH_ARM, y_wall - 2.0 - EPS, y_wall + EPS), 3.0, pad=False)
    # stop pocket: the foil sits on a carrier plate (STOP_T) against the arm wall; the carrier's
    # foot is screwed down into the pocket floor (vertical holes from the parting face, issue #66)
    S.cut(rect(sf - 23.0, sf + 23.0, y_wall, ys + 8.0), 25.0, floor=7.0)
    S.cut(rect(sf - CH_ARM, sf + CH_ARM, ys + 8.0 - EPS, yb0 + EPS), 15.5)
    l2 = [(e[0] - sf, e[1], e[2] - sf, e[3]) for e in L.L2]
    for el in l2:
        a, b = box_x(el, pc)
        S.cut(rect(sf - L.w40 / 2 - pc, sf + L.w40 / 2 + pc, a, b), L.D40 / 2 + pc, seat=True)
    S.cut(rect(sf - 22.0, sf + 22.0, yb0, yb1), za - zfl, 39.0, floor=6.0)
    S.port(sf, yb1 - 1.0, za - 24.0, 1, "sensor cable")
    for k, el in enumerate(L.L1):
        out.append((f"tls2v2_L1_{'ab'[k]}", strip_lens(f"tls2v2_L1_{'ab'[k]}", el, L.D75, L.w75, "K9 PCX D75 f200"),
                    mat(None, (0, 0, za)), "optics"))
    for k, el in enumerate(l2):
        out.append((f"tls2v2_L2_{'ab'[k]}", strip_lens(f"tls2v2_L2_{'ab'[k]}", el, L.D40, L.w40, "K9 PCX D40 f80"),
                    rot_arm(L) @ np.vstack([mat(None, (0, 0, za)), [0, 0, 0, 1]]), "optics"))
    out += window_front(L, S, K, 1, I, min(box_x(e, pc)[0] for e in L.L1) + EPS)
    fparts, mboss = fold(L, S, K, "rx", I)
    out += fparts
    foil = Part("tls2v2_stop_foil", kind="bought", color="#b8bcc2", material="0.12 mm stainless stencil, 0.6 mm square stop, 2 x 6 mm holes")
    zf0 = -21.5                                        # foil clears the carrier foot (top za - 22)
    foil.box([sf - 19.0, ys - 0.06, za + zf0], [sf + 19.0, ys + 0.06, za + FOIL_Z[1]])
    foil.box([sf - 0.3, ys - 1, za - 0.3], [sf + 0.3, ys + 1, za + 0.3], op="cut")
    fp = [(sf - 13.0, za - 15.5), (sf + 13.0, za - 15.5)]
    for x, z in fp:
        foil.thru([x, ys - 1, z], [0, 1, 0], 6.0, 2.0)
    out.append((foil.name, foil, I, "optics"))
    yc0, yc1 = ys - 0.06 - STOP_T, ys - 0.06
    stc = Part("tls2v2_stop_carrier", kind="printed", color="#7b8492", material=AL, infill="PETG: 60 %",
               orientation="on the plate face",
               notes=f"{STOP_T:g} mm plate + foot: foil on its face (2 x M3 tapped through, large washers in the 6 mm "
                     f"foil holes: +-{L.tr['stop_xz']:g} X/Z); foot screwed down into the pocket floor (2 x M3, vertical)")
    stc.box([sf - 20.0, yc0, za - 25.0], [sf + 20.0, yc1, za + 19.0])
    stc.box([sf - 20.0, yc1 - EPS, za - 25.0], [sf + 20.0, ys + 7.6, za - 22.0])
    stc.box([sf - CH_ARM, yc0 - 1, za - 3.0], [sf + CH_ARM, yc1 + 1, za + 3.0], op="cut")     # beam window
    foil_screws(K, stc, fp, yc1, -1, STOP_T + 1.0)
    for x in (sf - 17.0, sf + 17.0):
        stc.thru([x, ys + 4.6, za - 22.0 + EPS], [0, 0, -1], CLR[3], 3.0 + 2 * EPS)
        S.T.std_hole([x, ys + 4.6, za - 25.0], [0, 0, -1], thread="M3", depth=5.5)
        K.screw([x, ys + 4.6, za - 22.0], [0, 0, -1], "M3", 8)
    out.append((stc.name, stc, I, "mech"))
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
                           (sf - 23.0 - BOSS_OFF, ys + 4.0), (sf + 23.0 + BOSS_OFF, ys + 4.0),
                           (sf - L.w40 / 2 - pc - BOSS_OFF, l2y), (sf + L.w40 / 2 + pc + BOSS_OFF, l2y),
                           (sf - 22.0 - BOSS_OFF, yb0 + 15.0), (sf + 22.0 + BOSS_OFF, yb0 + 15.0), mboss[:2]],
                 [(97.0, -ywl), (sf - 22.0 - BOSS_OFF, yb1 - 6.0)])
    L.rx_bolts = [(88.0, 40.0), (88.0, 54.0)]
    S.keepout += [(x, y, 8.0) for x, y in L.rx_bolts]
    for x, y in L.rx_bolts:          # from below through the bracket flange (12) into the tray bottom
        S.T.std_hole([x, y, L.zt0], [0, 0, 1], thread="M5", depth=10.0)
        K.screw([x, y, L.zt0 - 12.0], [0, 0, 1], "M5", 20, washer="washer")
    T, C = S.finish()
    out += [(T.name, T, I, "mech"), (C.name, C, I, "mech"), (S.gasket.name, S.gasket, I, "mech")]
    out += [(gl.name, gl, I, "mech") for gl in S.glands]
    L.shell_info[S.mod] = S.info
    L.kits["rx"] = K
    # ======================= illuminator ==================================================
    xt, ya = L.sf_tx, L.y_srcA
    F, n, d = mirror_frame(L, "tx")
    yb0 = ya - foot - L.tr["source_focus"] - 1.0
    ye = ya + 37.0                                      # heatsink inside the sealed bay: 30 + focus 5 + 2
    S = Shell(L, "tx", ((1.0, 0.0), -L.xw), rect(xt, -L.xw, 8.0, 62.0),
              "illuminator tray: as the receiver tray; LED heatsink inside the sealed bay, cable gland in the end wall",
              "illuminator cover: mirror image of the tray pockets; 9 x M3 on bosses + 2 dowels")
    K = Kit("tx")
    fr = front(F, n)
    xg = -(L.xw + BEZEL_T + wt + WGASKET_T)
    S.cut(fr(rect(xt - 8.0, xg + EPS, -CH_Y, CH_Y)), ch)
    bxs = sorted(box_x(e, pc) for e in L.COL)
    if bxs[1][0] - bxs[0][1] < 3.0:     # wall too thin to mill (v2.2: 0.7 mm): one pocket + rim spacers
        S.cut(rect(bxs[0][0], bxs[1][1], -L.w75 / 2 - pc, L.w75 / 2 + pc), L.D75 / 2 + pc, seat=True)
        e0, e1 = sorted(L.COL, key=lambda e: min(e[0], e[2]))
        ri = L.D75 / 2 - 6.0
        xa, xb = contact_x(e0[2], e0[3], ri, -1), contact_x(e1[0], e1[1], ri, 1)
        sp = Part("tls2v2_col_spacer", kind="machined", color="#8e98a5", material=AL,
                  notes=f"2 rim blocks {xb - xa - 0.05:.2f} thick between the collimator lenses (r {ri:g}..{L.D75 / 2:g})")
        for z0, z1 in ((za - L.D75 / 2, za - ri), (za + ri, za + L.D75 / 2)):
            sp.box([xa + 0.025, -L.w75 / 2, z0], [xb - 0.025, L.w75 / 2, z1])
        out.append((sp.name, sp, I, "mech"))
    else:
        for a, b in bxs:
            S.cut(rect(a, b, -L.w75 / 2 - pc, L.w75 / 2 + pc), L.D75 / 2 + pc, seat=True)
    S.cut(fr(rect(xt - CH_Y, xt + CH_Y, -10.0, yb0 + EPS)), ch)
    S.cut(rect(xt - 22.0, xt + 22.0, yb0, ye), za - zfl, 26.0, floor=6.0)
    S.port(xt, ye - 1.0, za - 24.0, 1, "LED leads")
    for k, el in enumerate(L.COL):
        out.append((f"tls2v2_col_{'ab'[k]}", strip_lens(f"tls2v2_col_{'ab'[k]}", el, L.D75, L.w75, "K9 biconvex D75 f200"),
                    mat(None, (0, 0, za)), "optics"))
    out += window_front(L, S, K, -1, I, max(box_x(e, pc)[1] for e in L.COL) - EPS)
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
               material=f"0.12 mm stainless stencil, slit {L.src_ap:.2f} (radial) x {L.src_az:.2f} mm, 2 x 6 mm holes")
    sf_.box([xt - 19.0, ya - 0.06, za + FOIL_Z[0]], [xt + 19.0, ya + 0.06, za + FOIL_Z[1]])
    sf_.box([xt - L.src_az / 2, ya - 1, za - L.src_ap / 2], [xt + L.src_az / 2, ya + 1, za + L.src_ap / 2], op="cut")
    fp = [(xt - 13.0, za + FOIL_SCREW_Z), (xt + 13.0, za + FOIL_SCREW_Z)]
    for x, z in fp:
        sf_.thru([x, ya - 1, z], [0, 1, 0], 6.0, 2.0)
    foil_screws(K, sl, fp, ya + 0.06, 1, 6.0)
    df = Part("tls2v2_diffuser", kind="bought", color="#f4f4f4", opacity=0.6, material="opal diffuser 32 x 32 x 2")
    df.box([xt - 16, ya + 5.0, za - 16], [xt + 16, ya + 7.0, za + 16])
    led = Part("tls2v2_led_heatsink", kind="bought", color="#555b63",
               material="LED on 20 mm star + 40 x 40 x 20 heatsink (thermal tape), inside the sealed bay; leads out through the M12 gland")
    led.cyl([xt, ya + 10.06 - 1.6, za], [0, 1, 0], 20.0, 1.6 + EPS)
    led.box([xt - 20, ya + 10.06, za - 20], [xt + 20, ya + 30.06, za + 20])
    bay_foot(L, S, K, sl, xt, ya - foot, ya, zfl, L.tr["source_focus"], 4.5)
    out += [(sl.name, sl, I, "mech"), (sf_.name, sf_, I, "optics"), (df.name, df, I, "optics"), (led.name, led, I, "optics")]
    cover_screws(L, S, K, [(-70.0, -ywl), (-70.0, ywl), (-82.0, -ywl), (-82.0, ywl),
                           (xt - CH_Y - BOSS_OFF, 30.0), (xt + CH_Y + BOSS_OFF, 30.0),
                           (xt - 22.0 - BOSS_OFF, 70.0), (xt + 22.0 + BOSS_OFF, 70.0), mboss[:2]],
                 [(-76.0, -ywl), (xt - 22.0 - BOSS_OFF, ye - 6.0)])
    L.tx_bolts = [(-66.0, 40.0), (-66.0, 54.0)]
    S.keepout += [(x, y, 8.0) for x, y in L.tx_bolts]
    for x, y in L.tx_bolts:          # from below through the bracket flange (12) into the tray bottom
        S.T.std_hole([x, y, L.zt0], [0, 0, 1], thread="M5", depth=10.0)
        K.screw([x, y, L.zt0 - 12.0], [0, 0, 1], "M5", 20, washer="washer")
    T, C = S.finish()
    out += [(T.name, T, I, "mech"), (C.name, C, I, "mech"), (S.gasket.name, S.gasket, I, "mech")]
    out += [(gl.name, gl, I, "mech") for gl in S.glands]
    L.shell_info[S.mod] = S.info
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
        P.material = "aluminium 6082, milled from one block"
        P.notes = ("saddle bracket with a 12 mm top flange under the tray (2 x M5 clearance, bolted from below); "
                   + ("30-50 mm tapered post with two windows and a diagonal (issue #76)" if s_ > 0 else
                      "20 mm post (issue #76)"))
        z_top = L.zt0
        for sh in bracket_shapes(L, s_):
            if sh[0] == "box":
                P.box([sh[1][0], sh[1][1] + zb, sh[1][2]], [sh[2][0], sh[2][1] + zb, sh[2][2]])
            else:                    # x-z polygon extruded along y (origin at y1, extrudes to -y)
                k, pts, y0, y1 = sh
                P.prism([0.0, y1 + zb, 0.0], [1, 0, 0], [0, 0, 1], pts, y1 - y0,
                        op="cut" if k == "xzcut" else "join")
        for x, y in bolts:
            P.std_hole([x, y + zb, z_top - 12.0], [0, 0, 1], clearance="M5", depth=12.0)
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
    # design for machining: SolidCraft inspect.machinability on each tray and cover, with the
    # machining plan (top and bottom setups) and with the 6-setup 3+2 default used for v2.2 (#64)
    for n, P, M, g in H:
        if n.endswith("_tray") or n.endswith("_cover"):
            qa.append((f"mach_plan:{n}", {"command": "inspect.machinability",
                                         "params": {"bodies": [n], "setups": [[0, 0, 1], [0, 0, -1]], "tool_diameters_mm": TOOLS}}))
            qa.append((f"mach_3p2:{n}", {"command": "inspect.machinability",
                                        "params": {"bodies": [n], "machine": "3plus2", "tool_diameters_mm": TOOLS}}))
    fit += [c for _, c in qa]
    fit.append({"command": "file.export", "params": {"format": "step", "path": os.path.join(CAD, "step", "tls2v2_head.step")}})
    # STL export in its own model: hole and dogbone points pick faces of any body, so the print
    # copies must not share space with the assembly or the swept lathe; each copy is moved away
    # after its export
    prn, seen = [], set()
    for n, P, M, g in H:
        if P.kind == "printed" and P.name not in seen:
            seen.add(P.name)
            prn += emit(P, n + "_print", getattr(P, "print_matrix", None))
            prn.append({"command": "file.export", "params": {"format": "stl", "path": os.path.join(CAD, "stl", n + ".stl"),
                                                             "bodies": [n + "_print"], "quality": "standard",
                                                             "flat_faces": "compact"}})
            prn.append({"command": "solid.move", "params": {"bodies": [n + "_print"],
                                                            "matrix": [[1, 0, 0, 2000.0 * len(seen)], [0, 1, 0, 0], [0, 0, 1, 0]]}})
    cmds += [c for _, c in q]
    os.makedirs(TMP, exist_ok=True)
    sc = os.path.join(CAD, "sc", "tls2v2_head.sc")
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(3) as ex:
        fa = ex.submit(sclib.run_script, fit, os.path.join(TMP, "tls2v2_fit.json"), save=sc, results=True)
        fb = ex.submit(sclib.run_script, cmds, os.path.join(TMP, "tls2v2.json"), results=True)
        fp_ = ex.submit(sclib.run_script, prn, os.path.join(TMP, "tls2v2_print.json"))
        resa, res = fa.result(), fb.result()
        fp_.result()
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
    rep["machinability"] = {}
    for k, r in R.items():
        if not k.startswith("mach_"):
            continue
        mode, part = k[5:].split(":")
        kinds = {}
        for i in r.get("issues", []):
            kk = f"{i['kind']} ({i['severity']})"
            kinds[kk] = kinds.get(kk, 0) + 1
        rep["machinability"].setdefault(part, {})[mode] = dict(
            total=r["summary"]["total_issues"], by_kind=kinds, shadows_checked=r.get("shadows_checked"),
            required_tools_mm=r.get("tool_rationalization", {}).get("required_tools_mm"),
            radii=[(round(x["radius_mm"], 2), x["count"], round(x["max_ld_ratio"], 1)) for x in r.get("internal_radii", [])],
            issues=[dict(kind=i["kind"], at=[round(v, 1) for v in i["location"]], measured=i.get("measured_mm"),
                         ratio=i.get("ratio")) for i in r.get("issues", [])] if mode == "plan" else None)
    # pour test of the cover tops (issue #79): basins where chips and coolant would collect
    import stiffness
    import traps
    _, plog, _ = stiffness.capture()
    rep["top_traps"] = traps.cover_traps(plog, [f"tls2v2_{m}_cover" for m in ("rx", "tx")])
    # and with the head turned with a slant bed (issue #81), module + bracket, installed sense
    Lp = stiffness.T.Lay2()
    rep["slant_traps"] = dict(
        bed_tilt_deg=BED_TILT_DEG, drain_fills=[dict(mod=m, section_xz=[[round(a, 2) for a in p] for p in pts], y=[round(y0, 2), round(y1, 2)])
                                                 for m, v in (COVER_FILLS or {}).items() for pts, y0, y1 in v],
        pour={m: traps.module_traps(plog, m, stiffness.T.bracket_shapes(Lp, s_), 1.0, (0.0, 30.0, 45.0, 60.0))
              for m, s_ in (("rx", 1), ("tx", -1))})
    rep["shell"] = {m: {k: (round(v, 2) if isinstance(v, float) else v) for k, v in d.items()} for m, d in L.shell_info.items()}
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
        f.write("# TLS-2 v2.7 head: two sealed modules, tray + cover, strip lenses (CAD)\n\n"
                "Generated by `python3 cad/gen/tls2v2.py` (do not edit). Status: **modelled only**; nothing machined, "
                "printed or fitted. Optics: TLS-2e, the 274 mm receiver of `docs/optics/short-path.md` (L1 D75 f200 + f150, "
                "L2 gap 18), from `cad/reports/tls2_layout.json` (ray-trace predictions); strip sizes from "
                "`docs/optics/strip-lenses.md`. Issues #32 (v2), #36 (v2.1: fewer parts, covered, fully modelled), #41 (v2.2: lighter, less stock, SolidCraft standard fasteners), #64 (v2.3: one clean machinable outline, cutter radii, gasket), #66, #68, #69 (v2.4: stop carrier drilled from the parting face, spindle-housing clearance back to v2.2, 8 mm flange and core-out) and #76 (v2.5: 3 mm walls, 6 mm flange, stiffer saddle brackets from the FE study in `docs/cad/stiffness.md`) and #79 (v2.6: no chip or coolant traps on the cover tops) and #81 (v2.7: drain chamfers for the slant bed).\n\n"
                "![both modules closed on the saddle brackets](../figures/cad/tls2v2_iso.png)\n\n"
                "![covers off: trays with glass, mirrors, carriers and screws](../figures/cad/tls2v2_iso_open.png)\n\n"
                "![top view, covers off, chief ray (red) through both folds](../figures/cad/tls2v2_top.png)\n\n"
                "![receiver from the sensor end: one outline with the flange lugs, cover screws on the flange, M12 cable gland](../figures/cad/tls2v2_rx_front.png)\n\n"
                "![receiver tray: pockets with cutter radii, the seal groove and the gland port](../figures/cad/tls2v2_rx_tray.png)\n\n")
        f.write("## Design\n\n"
                "- **Two modules** on the carriage (owner, 2026-12-21: the scanner is attached to the carriage and moves "
                "along Z with it), each bolted with 2 x M5 to its own TLS-1 saddle bracket: receiver (window, L1 strip "
                "pair, rx fold, stop, L2 strip pair, TCD1304) and illuminator (window, collimator strip pair, tx fold, "
                "slit, diffuser, LED). The cross slide moves under both on its own.\n"
                f"- **Tray + cover per module**, split on the beam plane. Every pocket is milled from the parting face. "
                f"The outside is one smooth outline per module, shared by tray and cover: a {FLANGE_H:g} mm flange band "
                f"(at least {FLANGE_W:g} mm wide) that holds the M3 cover screws in blended lugs, plus a few deeper levels "
                f"that follow the pockets (tray: pad heights within {LEVEL_TOL:g} mm merged; cover: within {COVER_LEVEL_TOL:g} mm, "
                "so the cover top steps down with the pocket roofs). Tray bottom and cover top are flat "
                "per level, the bracket pad is part of the full-depth level and the M5 bracket bolts come from below. "
                f"The tray bottom (facing down) is cored out in the same setup: step pockets (Ø6 cutter, R3) under each level, up to the "
                f"tallest pocket floor above or a {LIGHT_SKIN:g} mm skin under the parting face, with {LIGHT_WEB:g} mm webs "
                "round the screws, bolts and ports. The cover top has no pockets (issue #79): chips and coolant run off "
                "every face over the outline edge (pour test below). "
                f"Outline corners R{R_OUT:g} (convex) / R{R_IN:g} (concave), pocket corners up to R{R_PK:g} (full round in "
                "narrow slots), so every inside corner is a cutter radius. Glass seats keep square walls and get "
                f"T-bone reliefs (Ø{RELIEF_D:g}, `solid.dogbone`). Where a cover screw sits under a higher cover level it "
                "gets a Ø9 counterbore.\n"
                f"- **Gasket**: an AS568 0.070 in (1.78 mm) EPDM cord in a face-seal groove in the tray parting face "
                f"({GR_W:g} wide x {GR_D:g} deep, centreline {GR_C:g} mm outside the pockets, bend radius >= "
                f"{GR_RMIN:.2f}; dimensions from the Marco Rubber face-seal table, bend rule from the Parker handbook, "
                "**unverified** against ISO 3601-2). Every screw is outside the seal line. The cord ends are pressed onto "
                "the window gasket. Cable leaves through M12x1.5 IP68 glands (EN 62444) in the end walls; the v2.2 cable "
                "slot and heatsink opening are gone, and the LED heatsink now sits inside the sealed bay.\n"
                f"- **Window** in a recess milled from the front face: glass {L.win[0]:g} x {L.win[1]:g} x {L.win[2]:g} on a "
                f"{WGASKET_T:g} mm EPDM gasket frame, clamped by a {BEZEL_T:g} mm laser-cut stainless bezel (4 x M3) that "
                f"carries the {tr['baffle_slit_mm']:g} mm baffle slit. The glass can be replaced without opening the module. "
                "The front block is only as wide as the bezel (the bezel step runs out through its sides); on the "
                "headstock side the outline widens at 45 deg from the spindle-housing radius, which keeps the housing "
                "as far away as in v2.2 at the reference-plate pose.\n"
                f"- **Strip lenses** {L.w75:g} mm (D75) and {L.w40:g} mm (D40), full radial height, in box pockets: the "
                f"pocket half in the tray, half in the cover, {L.pc:g} mm clearance per side; the beam channel is +-{CH_Y:g} "
                f"mm (Z) and +-{L.ch:g} mm (radial), so each lens sits on 4 mm shoulders. Flat faces register against a "
                "pocket wall, a 0.5 mm silicone strip takes up the play. Pair gaps are milled, no spacers.\n"
                f"- **Folds** at path Y {L.sf_tx:g} (tx) and {L.sf_rx:g} (rx); mirrors {L.mir[0]:g} x {L.mir[1]:g} x "
                f"{L.mir[2]:g} bonded to a {TB:g} mm backer that hangs in a pocket behind the 45 deg wall.\n"
                f"- **Slot baffle** {tr['baffle_slit_mm']:g} mm wide (Z) in each bezel; the tx channel (+-{L.ch:g}) is "
                "the illumination field stop.\n\n")
        mc = rep["machinability"]
        f.write("## Design for machining\n\n"
                "SolidCraft `inspect.machinability` on each tray and cover (shop cutters "
                f"{', '.join(f'Ø{t:g}' for t in TOOLS)} (assumed); limits: inside radius >= 1.5 mm, L/D <= 5, wall >= 1.5 mm). "
                "Same 3+2 check as issue #64 used for v2.2 (six setups +-X +-Y +-Z), and the machining plan (top and "
                "bottom setups only; the side operations are listed below):\n\n"
                "| Part | v2.2, 3+2 | v2.3, 3+2 | v2.3, plan | v2.4, 3+2 | v2.4, plan (top + bottom) |\n|---|---|---|---|---|---|\n")
        v22 = {"tls2v2_rx_tray": 71, "tls2v2_rx_cover": 72, "tls2v2_tx_tray": 44, "tls2v2_tx_cover": 41}
        v23 = {"tls2v2_rx_tray": (53, 29), "tls2v2_rx_cover": (11, 21), "tls2v2_tx_tray": (10, 23), "tls2v2_tx_cover": (7, 18)}
        for part, d in mc.items():
            pl = d["plan"]
            a3, ap = v23.get(part, ("?", "?"))
            f.write(f"| `{part}` | {v22.get(part, '?')} | {a3} | {ap} | {d['3p2']['total']} | {pl['total']}: "
                    + ", ".join(f"{k} {v}" for k, v in sorted(pl["by_kind"].items())) + " |\n")
        f.write("\nWhat the plan check still lists, part by part, and why it stays:\n\n"
                "- *Undercuts and sharp corners at the front face* (|x| 60 to 70): the bezel and glass recesses and the "
                "4 bezel screws are milled and drilled from the front (setup along X), where they are floor corners and "
                "plain holes.\n"
                "- *Undercuts on the 45 deg faces*: the mirror pull and push screws are drilled square to the 45 deg face "
                "(one tilted setup or a sine plate).\n"
                "- *Undercuts at the end wall*: the M12 gland port, drilled and tapped from the end (setup along Y).\n"
                "- *Small inside radii* (R1.25, warning) where the 8 mm arm slit meets the stop pocket: a Ø2 cutter.\n"
                "- The receiver stop-foil holes are no longer in the tray: the foil sits on a carrier plate whose foot is "
                "screwed down into the pocket floor (#66).\n"
                f"- *High L/D*: the T-bone reliefs of the {L.D75:g} mm lens seats, Ø{RELIEF_D:g} to {L.D75 / 2 + L.pc:.2f} mm deep "
                "(L/D 6.3): drilled, not milled.\n\n"
                "The 3+2 count is larger than the plan count for the receiver tray because the checker counts "
                "the floor edges of the groove and the flange as corners along X and Y.\n\n")
        f.write("## Adjustments\n\n| What | How | Travel |\n|---|---|---|\n"
                "| Fold mirrors (rx, tx) | backer on an integral pivot pad, pulled by 3 x M3 and pushed by 2 x M3 set "
                "screws, all from outside with the cover on | about +-1 deg tip and tilt |\n"
                f"| Stop | foil on a {STOP_T:g} mm carrier plate (2 x M3 + large washers in 6 mm foil holes); the carrier foot is "
                f"screwed down into the pocket floor (2 x M3) | +-{tr['stop_xz']:g} X/Z |\n"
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
        if "top_traps" in rep:
            f.write("Pour test of the cover tops (`cad/gen/traps.py`, 1 mm voxels; water poured from above drains over "
                    "the outline edge, issue #79): " + "; ".join(f"`{k}` {v['trap_area_mm2']:g} mm2 held, deepest "
                                                              f"{v['trap_depth_max_mm']:g} mm" for k, v in rep["top_traps"].items())
                    + " (v2.5: 2483 / 2974 mm2, up to 7 mm deep).\n\n")
        if "slant_traps" in rep:
            st = rep["slant_traps"]
            f.write(f"Slant bed (issue #81): the head turns with the saddle about the spindle axis, receiver side up; "
                    f"{st['bed_tilt_deg']:g} deg assumed (bed angle not recorded). {len(st['drain_fills'])} step corners on the covers "
                    f"that hold water at the tilt get a drain chamfer ({st['bed_tilt_deg'] + 5:g} deg face along the riser foot, "
                    "milled in a 3+2 setup). Pour test of module + bracket, turned by the angle: "
                    + "; ".join(f"`{m}` " + ", ".join(f"{a} deg {v['trap_area_mm2']:g} mm2" for a, v in d.items())
                                for m, d in st["pour"].items()) + ".\n\n")
        f.write("## Shortfalls\n\n"
                f"- Still heavier than v2.2 (v2.2: 578 cm3, about 1.56 kg in aluminium; v2.3: 979.6 cm3; v2.4: 830.4 cm3; v2.5: "
                f"{rep['printed_volume_cm3']} cm3, about {m['aluminium'] / 1000:.2f} kg): the flange, the seal land and the "
                "merged levels add material. The stiffer rx bracket adds 17 EUR of bar stock (docs/cad/stiffness.md).\n"
                "- The groove land is narrowest (about 1.4 mm) where the outline cleaning cuts a corner at the bay ends.\n"
                "- Groove and cord dimensions are from a supplier table, not the standard (**unverified**); cord ends "
                "butt onto the window gasket (a junction, not a closed ring). The IP rating is not tested.\n"
                "- The LED heatsink is inside the sealed bay: its heat leaves through the air and the aluminium body. "
                "LED power is not yet set (check before sealing).\n"
                "- Silicone strips, thread-locker and the cables themselves are not modelled; the board's connector "
                "position is assumed (gland in the bay end wall).\n"
                "- Lens axial position is set by the pockets only (about 0.15 to 0.45 mm play before the silicone strip).\n"
                "- D100 chuck outline assumed (D100 x 66 body); check the owner's chuck. Tailstock at its modelled "
                "position.\n"
                "- Raw stock is set by the L shape of each module (kept, owner 2026-12-21).\n"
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
    shoot("tls2v2_rx_front", [x for x in head if "_rx" in x[0] or x[0].endswith("_rx")] + brk[:1],
          cam([L.xw, zb, 25.0], -2.3, 0.35, 260), w=1500, h=1000, extra=fastener_cmds([L.kits["rx"]], zb))
    shoot("tls2v2_rx_cover", [(n, P, mat(sclib.rotx(180)), None, "#9aa3ae") for n, P, M, g in H if n == "tls2v2_rx_cover"],
          cam([L.sf_rx - 20, -70, -45], 2.4, 0.75, 360), w=1400, h=1000)

if __name__ == "__main__":
    rep = run(render="--no-render" not in sys.argv)
    print(json.dumps({k: v for k, v in rep.items() if k != "bodies"}, indent=1)[:3500])
