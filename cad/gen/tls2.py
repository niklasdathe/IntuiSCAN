#!/usr/bin/env python3
"""TLS-2 compact head: one printed U body (issue #21, docs/optics/compact.md sec. 4).

python3 cad/gen/tls2.py [--no-render]

Writes cad/sc/tls2_head.sc, cad/step/tls2_head.step, cad/stl/tls2_*.stl,
cad/reports/interference_tls2.json, docs/cad/tls2.md and docs/figures/cad/tls2_*.png.
Needs solidcraft-cli >= 0.68 and cad/reports/tls2_layout.json (cad/gen/tls2_layout.py).

Frames. World = the lathe frame of the P2 drawings: (x, y, z) = (X_m, Z_m, -Y_m) of the
ModuLathe manifest (ISO 841: Z along the spindle toward the tailstock, X toward the cross
slide; -Y up), carriage at its manifest rest pose. The head is built in a local frame
that differs only by y: local y = world y - beam plane Z. The beam crosses the bed along
x at height z = X_axis above the spindle axis (the radial field is vertical, as in TLS-1);
both arms are folded by 45 deg mirrors toward +y (tailstock), so the only part of the head
between the two towers is a low bridge plate under the part.
"""
from __future__ import annotations

import json
import math
import os
import sys

import numpy as np
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import sclib  # noqa: E402
from sclib import EPS, Part, emit, mat  # noqa: E402

ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
CAD = os.path.join(ROOT, "cad")
FIG = os.path.join(ROOT, "docs", "figures", "cad")
TMP = os.environ.get("INTUICAD_TMP", "/tmp/intuicad")
N_K9 = 1.5168   # N-BK7 n_d (SCHOTT data sheet); K9 is the Chinese equivalent
SQ2 = math.sqrt(2.0)


def V(n):
    return n["value"] if isinstance(n, dict) else n


def sag(R, r):
    """Sag of a sphere of radius |R| at height r (positive)."""
    R = abs(R)
    return R - math.sqrt(R * R - r * r)


# -------------------------------------------------------------------------------------------
# layout
# -------------------------------------------------------------------------------------------
class Lay:
    def __init__(self):
        cad = yaml.safe_load(open(os.path.join(HERE, "cad_params.yaml")))
        self.cad = cad
        p = cad["tls2"]
        self.p = p
        j = json.load(open(os.path.join(CAD, "reports", "tls2_layout.json")))
        self.j = j
        s = {x["name"]: x["y"] for x in j["receiver"]}
        cl = {x["name"]: x["y"] for x in j["collimator"]}
        self.s = s
        self.za = j["X_axis"]
        self.field = j["metrics"]["field_mm"]
        self.m = j["metrics"]["m_axis"]
        self.sf_tx = V(p["fold_tx_y_mm"])
        self.sf_rx = V(p["fold_rx_y_mm"])
        self.s_src = j["source_y"]
        self.src_ap = j["source_aperture_x_mm"]
        self.src_az = j["source_aperture_z_mm"]        # along the spindle (issue #129)
        self.fit = V(cad["print"]["fit_clearance_mm"])
        self.wall = V(p["wall_mm"])
        self.H = V(p["tower_half_mm"])
        self.xw = V(p["window_face_mm"])
        self.zb0, self.zb1 = V(p["bridge_z_mm"])
        self.yb0, self.yb1 = V(p["bridge_y_mm"])
        self.zf = self.zb0
        self.zt = self.za + self.H
        self.mir = V(p["mirror_mm"])
        # lenses: surfaces as (x_vertex, R) with R signed: centre of curvature at x_vertex + R
        # L1 row from the object side: [shape, focal, centre thickness], thin-lens radii
        # (shapes as in sim/optics/designs.py: bcx equiconvex, cx plano-convex, curved side first)
        l1e = j["L1"]["elements"]
        f2e = j.get("L2", {}).get("element_focal_mm", V(p["L2"]["f_element_mm"]))
        R2 = f2e * (N_K9 - 1)
        Rc = 2 * 2 * V(p["collimator"]["f_pair_mm"]) * (N_K9 - 1)   # biconvex f200: R = 2 f (n-1)
        self.R2, self.Rc = R2, Rc
        inf = math.inf
        self.L1, self.L1_note = [], []
        for k, (shape, f, _) in enumerate(l1e):
            R = (2 if shape == "bcx" else 1) * f * (N_K9 - 1)
            self.L1.append((s[f"L1.{2 * k + 1}"], R, s[f"L1.{2 * k + 2}"], -R if shape == "bcx" else inf))
            self.L1_note.append(f"{'glass biconvex' if shape == 'bcx' else 'K9 PCX'} D75 f{f:g}")
        # L2 'facing': flat, convex(+), gap, convex(-), flat; on the rx arm (path - fold)
        self.L2 = [(s["L2.1"], inf, s["L2.2"], -R2), (s["L2.3"], R2, s["L2.4"], inf)]
        c = sorted(cl.values())                             # -88, -79.5, -78.5, -70
        self.COL = [(c[0], Rc, c[1], -Rc), (c[2], Rc, c[3], -Rc)]
        self.D75 = V(p["L1"]["diameter_mm"])
        self.D40 = V(p["L2"]["diameter_mm"])
        self.CA75 = 72.0
        self.CA40 = V(p["L2"]["clear_aperture_mm"])
        # lip / channel bores: clear aperture + 0.4
        self.bore75 = self.CA75 + 0.4
        self.bore40 = self.CA40 + 0.4
        self.seat75 = self.D75 + 2 * self.fit
        self.seat40 = self.D40 + 2 * self.fit
        self.win = (80.0, 2.0)
        self.y_pix = s["sensor"] - self.sf_rx                # on the rx arm
        self.y_stop = s["stop"] - self.sf_rx
        self.y_srcA = self.sf_tx - self.s_src                # source on the tx arm (> 0)

    # path -> local point on the optical axis
    def P(self, s):
        if s < self.sf_tx:
            return np.array([self.sf_tx, self.sf_tx - s, self.za])
        if s > self.sf_rx:
            return np.array([self.sf_rx, s - self.sf_rx, self.za])
        return np.array([s, 0.0, self.za])


def contact_x(xv, R, r, toward):
    """x of a lens surface (vertex xv, signed R) at height r."""
    if math.isinf(R):
        return xv
    return xv + math.copysign(sag(R, r), R)


# -------------------------------------------------------------------------------------------
# 2D helpers (top view polygons)
# -------------------------------------------------------------------------------------------
def clip(poly, n, c):
    """Sutherland-Hodgman: keep the part of poly with n . p <= c."""
    out = []
    for i in range(len(poly)):
        a, b = np.asarray(poly[i - 1], float), np.asarray(poly[i], float)
        da, db = np.dot(n, a) - c, np.dot(n, b) - c
        if db <= 0:
            if da > 0:
                out.append(a + (b - a) * da / (da - db))
            out.append(b)
        elif da <= 0:
            out.append(a + (b - a) * da / (da - db))
    return [tuple(map(float, p)) for p in out]


def strip(poly, F, n, d, n0, n1, half):
    """poly clipped to n0 <= (p-F).n <= n1, |(p-F).d| <= half."""
    F = np.asarray(F, float)
    q = clip(poly, n, n1 + np.dot(n, F))
    q = clip(q, -n, -(n0 + np.dot(n, F)))
    q = clip(q, d, half + np.dot(d, F))
    q = clip(q, -d, half - np.dot(d, F))
    return q


def prism_z(P: Part, pts, z0, z1, op="join"):
    P.prism([0, 0, z0], [1, 0, 0], [0, 1, 0], pts, z1 - z0, op=op)


def rect(x0, x1, y0, y1):
    return [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]


# -------------------------------------------------------------------------------------------
# bought parts
# -------------------------------------------------------------------------------------------
def lens(name, el, D, note, axis="x"):
    """Lens element (x1, R1, x2, R2) along local +x (built with the axis on x, at y = z = 0)."""
    x1, R1, x2, R2 = el
    r = D / 2
    P = Part(name, kind="bought", color="#9fd3e6", opacity=0.45, material=note,
             notes=f"R {abs(R1 if not math.isinf(R1) else R2):.1f} mm (thin lens, n_d {N_K9})")
    a = contact_x(x1, R1, r, +1)
    b = contact_x(x2, R2, r, -1)
    segs = []
    if math.isinf(R1):
        segs.append(("line", [(x1, 0), (x1, r)]))
    else:
        segs.append(("arc", (x1, 0), (contact_x(x1, R1, r / 2, 1), r / 2), (a, r)))
    segs.append(("line", [(a, r), (b, r)]))
    if math.isinf(R2):
        segs.append(("line", [(b, r), (x2, 0)]))
    else:
        segs.append(("arc", (b, r), (contact_x(x2, R2, r / 2, -1), r / 2), (x2, 0)))
    segs.append(("line", [(x2, 0), (x1, 0)]))
    P.revolve([0, 0, 0], [1, 0, 0], [0, 1, 0], segs, [0, 0, 0], [1, 0, 0])
    return P


def on_axis(L: Lay, arm=None, y0=0.0):
    """Placement of a part built along +x about the x axis: on the beam line (arm None),
    or turned onto the rx arm (+y) / tx arm."""
    if arm is None:
        return mat(None, (0, 0, L.za))
    R = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]], float)     # x -> +y
    if arm == "rx":
        return mat(R, (L.sf_rx, 0, L.za))
    raise ValueError(arm)


# -------------------------------------------------------------------------------------------
# the printed body
# -------------------------------------------------------------------------------------------
def outlines(L: Lay):
    """Top-view outlines of the two towers with their arms (local frame)."""
    H, xw = L.H, L.xw
    tx_out = L.sf_tx - 30.0              # 3 mm behind the tx mirror's back corner
    rx_out = L.sf_rx + 30.0
    y_tx_end = L.y_srcA + 13.0           # stencil, diffuser well, LED end wall
    y_rx_end = L.y_pix + 7.3             # board slot + 3 mm wall
    at, ar = 27.0, 24.0                  # arm half widths: tx cone 23 + wall; L2 seat 20.3 + wall
    tx = [(tx_out, -H), (-xw, -H), (-xw, H), (L.sf_tx + at, H), (L.sf_tx + at, y_tx_end),
          (L.sf_tx - at, y_tx_end), (L.sf_tx - at, H), (tx_out, H)]
    rx = [(xw, -H), (rx_out, -H), (rx_out, H), (L.sf_rx + ar, H), (L.sf_rx + ar, y_rx_end),
          (L.sf_rx - ar, y_rx_end), (L.sf_rx - ar, H), (xw, H)]
    return dict(tx=tx, rx=rx, tx_out=tx_out, rx_out=rx_out, y_tx_end=y_tx_end, y_rx_end=y_rx_end, at=at, ar=ar)


def mirror_frame(L: Lay, side):
    """Fold point F, reflecting-face normal n (toward the beam) and in-plane direction d."""
    if side == "rx":   # +x in, +y out
        return np.array([L.sf_rx, 0.0]), np.array([-1.0, 1.0]) / SQ2, np.array([1.0, 1.0]) / SQ2
    return np.array([L.sf_tx, 0.0]), np.array([1.0, 1.0]) / SQ2, np.array([1.0, -1.0]) / SQ2


def body(L: Lay):
    P = Part("tls2_body", kind="printed", color="#3a3f47", material="PETG (black)",
             infill="15 % gyroid, 3 walls", orientation="as modelled: bridge underside on the bed, open tops up",
             notes="one-piece U body: both towers, both folded arms, bridge under the part")
    O = outlines(L)
    za, zf, zt, fit = L.za, L.zf, L.zt, L.fit
    # solids: two towers+arms, bridge
    prism_z(P, O["tx"], zf, zt)
    prism_z(P, O["rx"], zf, zt, op="join")
    P.box([O["tx_out"], L.yb0, L.zb0], [O["rx_out"], L.yb1, L.zb1])
    # ---- beam line channel (cylinder + open top), from the inner lip outward
    for sgn, x_end in ((-1, L.sf_tx - 30.0), (1, L.sf_rx + 30.0)):
        x0 = sgn * (L.xw - EPS)
        P.cyl([x0, 0, za], [sgn, 0, 0], L.bore75, abs(x_end - x0), op="cut")
        xa, xb = sorted((sgn * (L.xw + 2.0), x_end))
        P.box([xa, -L.bore75 / 2, za], [xb, L.bore75 / 2, zt + EPS], op="cut")
    # ---- windows (pocket behind a 2 mm lip, dropped in from the top)
    wg, tg = L.win
    for sgn in (-1, 1):
        xa, xb = sorted((sgn * (L.xw + 2.0), sgn * (L.xw + 2.0 + tg + fit)))
        P.box([xa, -wg / 2 - fit, za - wg / 2 - fit], [xb, wg / 2 + fit, zt + EPS], op="cut")
    # ---- lens seats (D + 2 fit) between the lip contacts at r = bore/2
    rb = L.bore75 / 2
    seats = [(contact_x(*L.L1[0][:2], rb, 1), L.L1[1][2]),                  # L1: front convex .. rear flat
             (contact_x(L.COL[0][2], L.COL[0][3], rb, -1), contact_x(L.COL[1][0], L.COL[1][1], rb, 1))]
    for xa, xb in seats:
        P.cyl([xa, 0, za], [1, 0, 0], L.seat75, xb - xa, op="cut")
        P.box([xa, -L.seat75 / 2, za], [xb, L.seat75 / 2, zt + EPS], op="cut")
    # ---- tx arm: cone channel, stencil slot, diffuser pocket, LED hole
    xt = L.sf_tx
    P.box([xt - 25, 0, za - 25], [xt + 25, L.y_srcA, zt + EPS], op="cut")
    P.box([xt - 22, L.y_srcA - 0.25, za - 25], [xt + 22, L.y_srcA + 0.25, zt + EPS], op="cut")   # source stencil
    ydf = L.y_srcA + 5.0
    P.box([xt - 16.5, L.y_srcA, za - 16.5], [xt + 16.5, ydf + 2.3, zt + EPS], op="cut")  # diffuser well
    P.cyl([xt, ydf + 2.3 - EPS, za], [0, 1, 0], 22.0, O["y_tx_end"] - ydf - 2.3 + 2 * EPS, op="cut")  # LED window
    # ---- rx arm: fold -> stop -> L2 -> sensor
    xr = L.sf_rx
    P.box([xr - 21, 0, za - 26], [xr + 21, L.y_stop + 20, zt + EPS], op="cut")
    P.box([xr - 21.6, L.y_stop - 0.25, za - 26], [xr + 21.6, L.y_stop + 0.25, zt + EPS], op="cut")  # stop foil slot
    l2a, l2b = L.L2[0][0] - L.sf_rx, L.L2[1][2] - L.sf_rx
    y_l2_0 = L.y_stop + 20
    P.cyl([xr, y_l2_0 - EPS, za], [0, 1, 0], L.bore40, (l2b + 3) - y_l2_0 + EPS, op="cut")
    P.box([xr - L.bore40 / 2, y_l2_0 - EPS, za], [xr + L.bore40 / 2, l2b + 3, zt + EPS], op="cut")
    P.cyl([xr, l2a, za], [0, 1, 0], L.seat40, l2b - l2a, op="cut")
    P.box([xr - L.seat40 / 2, l2a, za], [xr + L.seat40 / 2, l2b, zt + EPS], op="cut")
    y_glass = L.y_pix - 1.0
    y_bf = y_glass + 3.4
    P.box([xr - 13, l2b + 3 - EPS, za - 22], [xr + 13, y_bf, zt + EPS], op="cut")          # image channel + package
    P.box([xr - 17.5 - fit, y_bf - 0.2, za - 37.5 - fit], [xr + 17.5 + fit, y_bf + 1.6 + 0.2, zt + EPS], op="cut")
    # ---- fold mirrors: backing strip behind each face, then the drop-in pocket
    hm, lm, tm = L.mir
    for side in ("tx", "rx"):
        F, n, d = mirror_frame(L, side)
        bk = strip(O[side], F, n, d, -16.0, 0.0, lm / 2 + 2.0)
        prism_z(P, bk, za - 36.5, zt, op="join")
        pk = strip(rect(-400, 400, -400, 400), F, n, d, -tm - fit, 0.6, lm / 2 + fit)
        prism_z(P, pk, za - hm / 2 - fit, zt + EPS, op="cut")
    # ---- lightening pockets from the underside (3 mm walls)
    w = 3.0
    P.box([O["tx_out"] + w, -L.H + w, zf - EPS], [-L.xw - w, L.H - w, za - L.seat75 / 2 - 3.0], op="cut")
    P.box([L.xw + w, -L.H + w, zf - EPS], [O["rx_out"] - w, L.H - w, za - L.seat75 / 2 - 3.0], op="cut")
    P.box([xt - O["at"] + w, L.H + w, zf - EPS], [xt + O["at"] - w, O["y_tx_end"] - w, za - 25 - 3.0], op="cut")
    P.box([xr - O["ar"] + w, L.H + w, zf - EPS], [xr + O["ar"] - w, y_bf - 6.0, za - 26 - 3.0], op="cut")
    # ---- bracket bolts: 4 x M5 through the bridge (nuts on top), at the TLS-1 saddle bracket pads
    for sx in (-1, 1):
        for yw in (92.0, 104.0):
            P.thru([sx * 103.0, yw - L.zb_rest, L.zb0 - EPS], [0, 0, 1], 5.5, L.zb1 - L.zb0 + 2 * EPS)
    return P


def lid(L: Lay, side):
    O = outlines(L)
    P = Part(f"tls2_lid_{side}", kind="printed", color="#2b2f36", material="PETG (black)",
             infill="3 walls, 20 %", orientation="flat, top face down",
             notes="light-tight lid; presses lenses, window, mirror and foils through 1 mm foam strips")
    prism_z(P, O[side], L.zt, L.zt + 3.0)
    return P


def spacer(name, D_out, D_in, x0, x1, note):
    P = Part(name, kind="printed", color="#c0392b", material="PETG", infill="100 %",
             orientation="on its end face (STL already turned)", notes=note)
    P.print_matrix = mat(sclib.roty(-90))
    P.cyl([x0, 0, 0], [1, 0, 0], D_out, x1 - x0)
    P.cyl([x0 - EPS, 0, 0], [1, 0, 0], D_in, x1 - x0 + 2 * EPS, op="cut")
    return P


def bracket(L: Lay, sgn):
    """TLS-1 saddle bracket (assemblies.saddle_bracket) with its top at the bridge underside."""
    P = Part(f"tls2_bracket_{'pos' if sgn > 0 else 'neg'}", kind="machined", color="#8e98a5",
             material="aluminium 5083 plate 10 mm + 8 mm spacer",
             notes="as TLS-1 P2: 2x M5 into new tapped holes in the MiddlePlate side face (unverified)")
    z_top = L.zb0
    x0, x1 = sorted((sgn * 98.0, sgn * 108.0))
    P.box([x0, 35.0, -160.0], [x1, 110.0, -125.0])
    P.box([x0, 86.0, -125.0], [x1, 110.0, z_top])
    s0, s1 = sorted((sgn * 90.0, sgn * 98.0))
    P.box([s0, 40.0, -140.0], [s1, 75.0, -125.0])
    for y in (92.0, 104.0):
        P.thru([sgn * 103.0, y, z_top + EPS], [0, 0, -1], 5.5, 20.0)
    return P


def head(L: Lay):
    """List of (name, Part, M_local, group). M places the part in the head's local frame."""
    out = []
    I = mat()
    out.append(("tls2_body", body(L), I, "body"))
    out.append(("tls2_lid_tx", lid(L, "tx"), I, "lid"))
    out.append(("tls2_lid_rx", lid(L, "rx"), I, "lid"))
    # lenses
    for k, el in enumerate(L.COL):
        out.append((f"lens_col_{'ab'[k]}", lens(f"lens_col_{'ab'[k]}", el, L.D75, "K9 biconvex D75 f200"),
                    on_axis(L), "optics"))
    for k, el in enumerate(L.L1):
        out.append((f"lens_L1_{'ab'[k]}", lens(f"lens_L1_{'ab'[k]}", el, L.D75, L.L1_note[k]), on_axis(L), "optics"))
    for k, el in enumerate(L.L2):
        e = (el[0] - L.sf_rx, el[1], el[2] - L.sf_rx, el[3])
        out.append((f"lens_L2_{'ab'[k]}", lens(f"lens_L2_{'ab'[k]}", e, L.D40, "K9 PCX D40 f80"), on_axis(L, "rx"), "optics"))
    # spacers (contact the convex faces at the lip radius)
    rb = L.bore75 / 2
    a = contact_x(L.L1[0][2], L.L1[0][3], rb, -1)
    b = contact_x(L.L1[1][0], L.L1[1][1], rb, 1)
    L.spacers = {}
    L.spacers["L1"] = b - a
    out.append(("tls2_spacer_L1", spacer("tls2_spacer_L1", L.D75, L.bore75, a, b,
                                    f"L1 pair: {L.j['L1']['vertex_gap_mm']:g} mm vertex gap -> ring {b - a:.2f} mm long at r {rb:.1f}"), on_axis(L), "optics"))
    a = contact_x(L.COL[0][2], L.COL[0][3], rb, -1)
    b = contact_x(L.COL[1][0], L.COL[1][1], rb, 1)
    L.spacers["collimator"] = b - a
    out.append(("tls2_spacer_col", spacer("tls2_spacer_col", L.D75, L.bore75, a, b,
                                     f"collimator pair: 1 mm vertex gap -> ring {b - a:.2f} mm"), on_axis(L), "optics"))
    r4 = L.bore40 / 2
    a = contact_x(L.L2[0][2] - L.sf_rx, L.L2[0][3], r4, -1)
    b = contact_x(L.L2[1][0] - L.sf_rx, L.L2[1][1], r4, 1)
    L.spacers["L2"] = b - a
    out.append(("tls2_spacer_L2", spacer("tls2_spacer_L2", L.D40, L.bore40, a, b,
                                    f"L2 pair: 30 mm vertex gap -> ring {b - a:.2f} mm at r {r4:.1f}"), on_axis(L, "rx"), "optics"))
    # windows
    wg, tg = L.win
    for sgn, nm in ((-1, "tx"), (1, "rx")):
        P = Part(f"window_{nm}", kind="bought", color="#cfe8f0", opacity=0.35, material="float glass 80 x 80 x 2")
        xa, xb = sorted((sgn * (L.xw + 2.0), sgn * (L.xw + 2.0 + tg)))
        P.box([xa, -wg / 2, L.za - wg / 2], [xb, wg / 2, L.za + wg / 2])
        out.append((P.name, P, I, "optics"))
    # mirrors
    hm, lm, tm = L.mir
    for side in ("tx", "rx"):
        F, n, d = mirror_frame(L, side)
        pts = [F + d * lm / 2, F - d * lm / 2, F - d * lm / 2 - n * tm, F + d * lm / 2 - n * tm]
        P = Part(f"mirror_{side}", kind="bought", color="#e8eef5", opacity=0.7,
                 material=f"first-surface mirror {hm:g} x {lm:g} x {tm:g}")
        prism_z(P, [tuple(p) for p in pts], L.za - hm / 2, L.za + hm / 2)
        out.append((P.name, P, I, "optics"))
    # stop foil, source stencil, diffuser, LED, sensor
    xr, xt, za = L.sf_rx, L.sf_tx, L.za
    P = Part("stencil_stop", kind="bought", color="#b8bcc2", material="0.12 mm stainless stencil, 0.6 mm square stop")
    P.box([xr - 21.3, L.y_stop - 0.06, za - 25.5], [xr + 21.3, L.y_stop + 0.06, L.zt - 1])
    P.box([xr - 0.3, L.y_stop - 1, za - 0.3], [xr + 0.3, L.y_stop + 1, za + 0.3], op="cut")
    out.append((P.name, P, I, "optics"))
    P = Part("stencil_source", kind="bought", color="#b8bcc2",
             material=f"0.12 mm stainless stencil, slit {L.src_ap:.2f} (radial) x {L.src_az:.2f} mm")
    ys = L.y_srcA
    P.box([xt - 21.5, ys - 0.06, za - 24.5], [xt + 21.5, ys + 0.06, L.zt - 1])
    P.box([xt - L.src_az / 2, ys - 1, za - L.src_ap / 2], [xt + L.src_az / 2, ys + 1, za + L.src_ap / 2], op="cut")
    out.append((P.name, P, I, "optics"))
    P = Part("diffuser", kind="bought", color="#f4f4f4", opacity=0.6, material="opal diffuser 32 x 32 x 2")
    P.box([xt - 16, ys + 5.0, za - 16], [xt + 16, ys + 7.0, za + 16])
    out.append((P.name, P, I, "optics"))
    O = outlines(L)
    ye = O["y_tx_end"]
    P = Part("led_heatsink", kind="bought", color="#555b63", material="LED on 20 mm star + 40 x 40 x 20 heatsink")
    P.cyl([xt, ye, za], [0, 1, 0], 20.0, 1.6)
    P.box([xt - 20, ye + 1.6, za - 20], [xt + 20, ye + 21.6, za + 20])
    out.append((P.name, P, I, "optics"))
    y_glass = L.y_pix - 1.0
    y_bf = y_glass + 3.4
    P = Part("sensor_board", kind="bought", color="#1f6f43",
             material="TCD1304 board 75 x 35 x 1.6 (pixel line vertical), CDIP-22 package")
    P.box([xr - 17.5, y_bf, za - 37.5], [xr + 17.5, y_bf + 1.6, za + 37.5])
    P.box([xr - 5.1, y_glass, za - 20.8], [xr + 5.1, y_bf, za + 20.8])
    out.append((P.name, P, I, "optics"))
    return out


def beams(L: Lay):
    """Beam envelopes (round, so conservative across the thin line-sensor direction)."""
    za = L.za
    out = []

    def mk(n):
        return Part("beam_" + n, kind="beam", color="#38c172", opacity=0.30, material="beam envelope")

    def cut_behind(P, side):
        F, n, d = mirror_frame(L, side)
        q = strip(rect(-600, 600, -600, 600), F, n, d, -300, 0.0, 300)
        prism_z(P, q, za - 100, za + 100, op="cut")
    s_c = (L.COL[0][2] + L.COL[1][0]) / 2              # collimator pair centre
    t_c = s_c - L.s_src

    def dtx(s):
        return L.src_ap + (L.CA75 - L.src_ap) * (s - L.s_src) / t_c
    ft = L.sf_tx
    p = mk("tx_arm")
    p.cone([ft, L.y_srcA, za], [0, -1, 0], L.src_ap, dtx(ft + 30), L.y_srcA + 30)
    cut_behind(p, "tx")
    out.append(p)
    p = mk("tx_line")
    p.cone([ft - 30, 0, za], [1, 0, 0], dtx(ft - 30), L.CA75, s_c - (ft - 30))
    cut_behind(p, "tx")
    out.append(p)
    p = mk("object")
    p.cyl([s_c, 0, za], [1, 0, 0], L.CA75, L.L1[0][0] - s_c)
    out.append(p)
    fld = L.field[1] - L.field[0]
    s1 = (L.L1[0][2] + L.L1[1][0]) / 2
    d1 = fld + 1.0
    d_st = L.j["stop_mm"] + 0.1
    st = L.s["stop"]

    def drx(s):
        return d1 + (d_st - d1) * (s - s1) / (st - s1)
    fr = L.sf_rx
    p = mk("rx_line")
    p.cone([L.L1[1][2], 0, za], [1, 0, 0], drx(L.L1[1][2]), drx(fr + 30), fr + 30 - L.L1[1][2])
    cut_behind(p, "rx")
    out.append(p)
    p = mk("rx_arm")
    p.cone([fr, -30, za], [0, 1, 0], drx(fr - 30), d_st, L.y_stop + 30)
    cut_behind(p, "rx")
    out.append(p)
    d2 = fld * abs(L.m) + 1.0
    l2a = L.L2[0][0] - fr
    p = mk("rx_l2")
    p.cone([fr, L.y_stop, za], [0, 1, 0], d_st, d2, l2a - L.y_stop)
    out.append(p)
    l2b = L.L2[1][2] - fr
    p = mk("rx_image")
    p.box([fr - 1.0, l2b, za - d2 / 2], [fr + 1.0, L.y_pix - 1.0 - 0.01, za + d2 / 2])
    out.append(p)
    return out


# -------------------------------------------------------------------------------------------
# lathe
# -------------------------------------------------------------------------------------------
def lathe(L: Lay, plate=None):
    """(name, Part, group) in world: ModuLathe v2 bounding boxes (cad/gen/lathe_envelope.json,
    as P2), the D100 chuck, the D125 chuck (TLS-1's) and a D100 x 200 workpiece.
    plate = (diameter, front face Z): a reference plate on the spindle flange (Z -80.3, issue #61);
    the D100 chuck and the work then sit on its front face."""
    import assemblies as asm
    rows = json.load(open(os.path.join(HERE, "lathe_envelope.json")))["instances"]
    out = []
    for P, g in asm.lathe_parts(None, rows):
        out.append((P.name, P, g))
    c = L.p["chuck100"]
    Db, Lb = V(c["body_mm"])
    z0 = -80.3
    if plate is not None:
        Dp, zf = plate
        pl = Part("lathe_ref_plate", kind="lathe", color="#9aa3ad", opacity=0.6, material="steel reference plate")
        pl.cyl([0, z0, 0], [0, 1, 0], Dp, zf - z0)
        out.append((pl.name, pl, "spindle"))
        z0 = zf
    zj = V(c["jaws_front_z_mm"]) + (z0 + 80.3)
    ch = Part("lathe_chuck100", kind="lathe", color="#7d838b", opacity=0.6, material="chuck D100 (assumed outline)")
    ch.cyl([0, z0, 0], [0, 1, 0], Db, Lb)
    ch.cyl([0, z0 + Lb - EPS, 0], [0, 1, 0], Db, zj - (z0 + Lb) + EPS)
    out.append((ch.name, ch, "spindle"))
    wp = Part("work_d100", kind="lathe", color="#c9a86a", opacity=0.5, material="workpiece D100 x 200")
    wp.cyl([0, zj, 0], [0, 1, 0], 100.0, 200.0)
    out.append((wp.name, wp, "work"))
    return out


# -------------------------------------------------------------------------------------------
# build
# -------------------------------------------------------------------------------------------
def world(M_local, zb):
    M = np.array(M_local, float).copy()
    M[1, 3] += zb
    return M


def shift(dy=0.0, dx=0.0):
    return mat(None, (dx, dy, 0))


def run(render=True):
    L = Lay()
    zb = V(L.p["beam_plane_rest_z_mm"])
    L.zb_rest = zb
    zs = V(L.p["chuck_scan_z_mm"])
    H = head(L)
    B = beams(L)
    LT = lathe(L)
    br = [(f"tls2_bracket_{nm}", bracket(L, s), "frame") for s, nm in ((1, "pos"), (-1, "neg"))]
    cmds = []
    solids, printed, bought = [], [], []
    for n, P, M, g in H:
        cmds += emit(P, n, world(M, zb))
        solids.append(n)
        (printed if P.kind == "printed" else bought).append(n)
    for n, P, g in br:
        cmds += emit(P, n)
        solids.append(n)
    beam_names = []
    for P in B:
        cmds += emit(P, P.name, world(mat(), zb))
        beam_names.append(P.name)
    # rest pose: whole lathe; scan pose: carriage moved to put the beam plane at zs, i.e.
    # static, spindle, chucks and work move by zb - zs relative to the carriage (+ head)
    lat_rest, lat_scan, d125 = [], [], []
    dz = zb - zs
    xs_moves = {"m100": -100.0, "p100": 100.0}
    for n, P, g in LT:
        if n == "lathe_chuck125":
            cmds += emit(P, n)
            d125.append(n)
            cmds += emit(P, n + "_scan", shift(dz))
            continue
        cmds += emit(P, n)
        lat_rest.append(n)
        if g in ("static", "spindle", "work", "tailstock"):
            cmds += emit(P, n + "_scan", shift(dz))
            lat_scan.append(n + "_scan")
        if g == "cross_slide_x":       # cross-slide travel: same boxes at X -100 / +100
            for k, dx in xs_moves.items():
                cmds += emit(P, f"{n}_x{k}", shift(0, dx))
                lat_rest.append(f"{n}_x{k}")
    q = []
    q.append(("solid_vs_solid", {"command": "inspect.interference", "params": {"bodies": solids}}))
    q.append(("beam_vs_head", {"command": "inspect.interference", "params": {"bodies": beam_names, "against": solids}}))
    q.append(("head_vs_lathe_rest", {"command": "inspect.interference", "params": {"bodies": solids, "against": lat_rest}}))
    q.append(("beam_vs_lathe_rest", {"command": "inspect.interference",
                                      "params": {"bodies": beam_names, "against": [n for n in lat_rest if n != "work_d100"]}}))
    q.append(("head_vs_lathe_scan", {"command": "inspect.interference", "params": {"bodies": solids, "against": lat_scan}}))
    q.append(("head_vs_d125", {"command": "inspect.interference",
                                "params": {"bodies": solids, "against": ["lathe_chuck125", "lathe_chuck125_scan"]}}))
    q.append(("clearance_rest", {"command": "inspect.clearance",
                                 "params": {"bodies": solids, "against": lat_rest, "clearance": 15.0}}))
    q.append(("clearance_scan", {"command": "inspect.clearance",
                                 "params": {"bodies": solids, "against": lat_scan, "clearance": 15.0}}))
    q.append(("measure", {"command": "inspect.measure", "params": {"bodies": solids}}))
    step = os.path.join(CAD, "step", "tls2_head.step")
    cmds.append({"command": "file.export", "params": {"format": "step", "path": step, "bodies": solids}})
    os.makedirs(os.path.join(CAD, "stl"), exist_ok=True)
    stl_names = []
    seen = set()
    for n, P, M, g in H:
        if P.kind == "printed" and P.name not in seen:
            seen.add(P.name)
            stl_names.append(n)
    # STL in the part's own frame (print orientation) -> build a second, unplaced copy
    for n, P, M, g in H:
        if n in stl_names:
            cmds += emit(P, n + "_print", P.print_matrix)
            cmds.append({"command": "file.export", "params": {"format": "stl", "path": os.path.join(CAD, "stl", n + ".stl"),
                                                              "bodies": [n + "_print"], "quality": "standard",
                                                              "flat_faces": "compact"}})
    cmds += [c for _, c in q]
    os.makedirs(TMP, exist_ok=True)
    sc = os.path.join(CAD, "sc", "tls2_head.sc")
    res = sclib.run_script(cmds, os.path.join(TMP, "tls2.json"), save=sc, results=True)
    if not isinstance(res, list):
        raise SystemExit(json.dumps(res)[:3000])
    res = res[-len(q):]
    R = {k: r for (k, _), r in zip(q, res)}
    kind = {n: P.kind for n, P, M, g in H}
    kind.update({n: "machined" for n, _, _ in br})
    rep = report(L, R, kind, zb, zs)
    info = {n: (P.kind, P.material) for n, P, M, g in H}
    info.update({n: (P.kind, P.material) for n, P, _ in br})
    for n, b in rep["bodies"].items():
        b["kind"], b["material"] = info.get(n, ("", ""))
    with open(os.path.join(CAD, "reports", "interference_tls2.json"), "w") as f:
        json.dump(rep, f, indent=1)
    write_md(L, rep, zb, zs)
    if render:
        renders(L, sc, H, B, LT, br, zb, zs)
    return rep


OPTICAL = ("lens", "window", "stencil", "mirror", "sensor", "diffuser", "led")


def pairs(r, keep=lambda x: True):
    return [dict(a=x["a"], b=x["b"], volume_mm3=round(x["volume_mm3"], 2))
            for x in r.get("interferences", []) if x["volume_mm3"] >= 1.0 and keep(x)]


def report(L, R, kind, zb, zs):
    rep = dict(note="fit check of modelled geometry (SolidCraft exact booleans); overlaps < 1 mm3 = face contact",
               rest_beam_plane_Z=zb, chuck_scan_beam_plane_Z=zs)
    rep["solid_vs_solid"] = pairs(R["solid_vs_solid"])
    bc = []
    for x in R["beam_vs_head"].get("interferences", []):
        if x["volume_mm3"] < 1.0:
            continue
        other = x["b"] if x["a"].startswith("beam_") else x["a"]
        beam = x["a"] if other == x["b"] else x["b"]
        intended = kind.get(other) == "bought" and other.startswith(OPTICAL)
        bc.append(dict(body=other, beam=beam, volume_mm3=round(x["volume_mm3"], 1), intended=intended))
    rep["beam_contacts"] = bc
    rep["head_vs_lathe_rest"] = pairs(R["head_vs_lathe_rest"])
    rep["beam_vs_lathe_rest"] = pairs(R["beam_vs_lathe_rest"])
    rep["head_vs_lathe_chuck_scan"] = pairs(R["head_vs_lathe_scan"])
    rep["head_vs_d125_chuck"] = pairs(R["head_vs_d125"])

    def near(r):
        n = r.get("near", r.get("pairs", []))
        return sorted([dict(a=x.get("a"), b=x.get("b"), d=round(x.get("distance_mm", x.get("distance", 0)), 2)) for x in n],
                      key=lambda x: x["d"])[:12]
    rep["near_rest"] = near(R["clearance_rest"])
    rep["near_scan"] = near(R["clearance_scan"])
    meas = {b["name"]: b for b in R["measure"].get("bodies", [])}
    rep["bodies"] = {n: dict(volume_cm3=round(b.get("volume_mm3", 0) / 1000, 1),
                             bbox=b.get("bbox")) for n, b in meas.items()}
    lo = np.min([b["bbox"]["min"] for n, b in meas.items() if kind.get(n) in ("printed", "bought")], axis=0)
    hi = np.max([b["bbox"]["max"] for n, b in meas.items() if kind.get(n) in ("printed", "bought")], axis=0)
    rep["head_envelope_world"] = dict(min=[round(float(v), 1) for v in lo], max=[round(float(v), 1) for v in hi],
                                      size=[round(float(h - l), 1) for l, h in zip(lo, hi)])
    rho, ff = V(L.p["petg_density_g_cm3"]), V(L.p["print_fill_fraction"])
    pv = sum(b["volume_cm3"] for n, b in rep["bodies"].items() if kind.get(n) == "printed")
    rep["printed_volume_cm3"] = round(pv, 1)
    rep["printed_mass_g_estimate"] = dict(solid=round(pv * rho), as_printed=round(pv * rho * ff),
                                          note=f"PETG {rho} g/cm3; as printed = solid x {ff} (assumed fill)")
    if "tls2_body" in meas:
        bb = meas["tls2_body"]["bbox"]
        rep["body_print_footprint_mm"] = [round(bb["max"][k] - bb["min"][k], 1) for k in range(3)]
    return rep


def write_md(L, rep, zb, zs):
    p = os.path.join(ROOT, "docs", "cad", "tls2.md")
    e = rep["head_envelope_world"]
    bad_beam = [b for b in rep["beam_contacts"] if not b["intended"]]
    with open(p, "w") as f:
        f.write("# TLS-2 head: one printed U body (CAD)\n\n"
                "Generated by `python3 cad/gen/tls2.py` (do not edit). Status: **modelled only**; nothing printed or "
                "fitted. Optical positions are predictions of the ray-trace model (`cad/reports/tls2_layout.json`, "
                "from `cad/gen/tls2_layout.py`), with L2 = 2 x D40 f80 K9 PCX at a 30 mm vertex gap.\n\n")
        f.write("![TLS-2 head on the ModuLathe at the chuck-scan pose](../figures/cad/tls2_lathe_scan.png)\n\n")
        sp = ", ".join(f"{k} {v:.2f} mm" for k, v in L.spacers.items())
        f.write("## Design\n\n"
                f"- **Beam line** across the bed (world x) at X_axis {L.za:g} mm above the spindle axis; the radial field "
                f"{L.field[0]:g} .. {L.field[1]:g} mm is vertical, as in TLS-1. Both arms are folded by 45 deg first-surface "
                "mirrors toward the tailstock (+Z), so between the towers there is only the bridge plate, 4 mm under a D100 "
                "part.\n"
                f"- **Folds** at path Y {L.sf_tx:g} (tx) and {L.sf_rx:g} (rx). The study sketch put the rx fold 14 mm behind "
                "L1 (Y 135) and the tx fold at -100; with a 50 x 70 mirror at 45 deg its ends then cut into the L1 and "
                "collimator rims, so both folds moved out (tx arm "
                f"{L.y_srcA:.1f} mm fold to source, rx arm {L.y_pix:.1f} mm fold to pixel line).\n"
                f"- **Mirrors** {L.mir[0]:g} mm along the radial (vertical) direction x {L.mir[1]:g} mm along the 45 deg line; "
                "the round tx cone is 46 mm across at its fold, the rx field beam about 36 mm high at its fold.\n"
                f"- **Lens seats** printed into the body, dropped in from the top: bore D + {2 * L.fit:g} mm, lips at the clear "
                f"aperture + 0.4 mm. Printed spacer rings contact the convex faces at the lip radius, so their length is the "
                f"vertex gap plus the sags: {sp}. Lids press lenses, windows, mirrors and foils through foam strips (not "
                "modelled).\n"
                "- **Stop** (0.6 mm square in a 0.12 mm stencil foil) and **source slit** foil sit in 0.5 mm slots; the "
                "TCD1304 board slides into a slot at the end of the rx arm.\n"
                "- **Mounting**: the TLS-1 aluminium saddle brackets (bolted to the carriage MiddlePlate side faces, rising "
                "behind the cross slide), 4 x M5 through the bridge with nuts on top.\n\n")
        f.write("## Parts\n\n| Body | Kind | Material | Volume cm3 |\n|---|---|---|---|\n")
        for n, b in rep["bodies"].items():
            f.write(f"| `{n}` | {b.get('kind', '')} | {b.get('material', '')} | {b['volume_cm3']} |\n")
        m = rep["printed_mass_g_estimate"]
        f.write(f"\nPrinted parts: {rep['printed_volume_cm3']} cm3 solid, {m['solid']} g solid, about "
                f"**{m['as_printed']} g as printed** ({m['note']}; estimate).\n")
        fp = rep.get("body_print_footprint_mm")
        if fp:
            f.write(f"\nBody bounding box (print footprint x height): **{fp[0]} x {fp[1]} x {fp[2]} mm**.\n")
        f.write(f"\nHead envelope (world, rest pose, all head bodies but the brackets): x {e['min'][0]} .. {e['max'][0]}, "
                f"y (Z) {e['min'][1]} .. {e['max'][1]}, z (-Y) {e['min'][2]} .. {e['max'][2]} mm "
                f"(size {e['size'][0]} x {e['size'][1]} x {e['size'][2]}).\n\n")
        f.write("## Interference\n\n"
                f"Poses: rest (beam plane Z {zb:g}, the TLS-1 P2 pose) and chuck scan (beam plane Z {zs:g}, over the "
                "D100 chuck body). Cross slide also checked at X -100 and +100 mm. Lathe = ModuLathe v2 bounding boxes "
                "(`cad/gen/lathe_envelope.json`), D100 chuck (assumed outline), D100 x 200 workpiece; the D125 chuck of "
                "TLS-1 is reported separately.\n\n")
        rows = [("solid vs solid (head)", rep["solid_vs_solid"]), ("beam vs non-optical head parts", bad_beam),
                ("head vs lathe, rest", rep["head_vs_lathe_rest"]), ("beam vs lathe, rest", rep["beam_vs_lathe_rest"]),
                ("head vs lathe + D100 chuck, chuck-scan pose", rep["head_vs_lathe_chuck_scan"]),
                ("head vs D125 chuck (rest and scan)", rep["head_vs_d125_chuck"])]
        f.write("| Check | Overlaps |\n|---|---|\n")
        for k, v in rows:
            f.write(f"| {k} | **{len(v)}** {'; '.join(x.get('a', x.get('body', '')) + ' / ' + x.get('b', x.get('beam', '')) + ' ' + str(x['volume_mm3']) + ' mm3' for x in v)} |\n")
        f.write(f"\nIntended beam contacts (lenses, windows, mirrors, foils, sensor): "
                f"{len(rep['beam_contacts']) - len(bad_beam)}.\n\n")
        f.write("## Shortfalls and gaps\n\n"
                "- The body is too long for a 256 mm print bed (#25).\n"
                "- The towers cannot straddle the D125 chuck in the chuck-scan pose; the D100 chuck outline is assumed (#26). "
                "In that pose the tower fronts are 4.3 mm from the spindle nose.\n"
                "- No X/Z adjustment of the stop and no sensor focus travel (#27).\n"
                "- Estimated printed mass is above the study's 0.6 kg; foam strips, cable exits, cover screws and print "
                "tolerances are not modelled or tested. The cross-slide check is a box envelope at X -100 / 0 / +100.\n"
                "- L2 = 2 x D40 f80 raises the traced distortion at the field edge from 0.29 % (f100 pair) to "
                f"{L.j['metrics']['distortion_pct']:.2f} % (prediction); calibration takes it out, but it is no longer the "
                "study's figure.\n\n")
        for k, t in (("near_rest", "Nearest lathe parts, rest pose"), ("near_scan", "Nearest lathe parts, chuck-scan pose")):
            f.write(f"{t} (mm):\n\n")
            for x in rep[k][:8]:
                f.write(f"- {x['a']} to {x['b']}: {x['d']}\n")
            f.write("\n")


# -------------------------------------------------------------------------------------------
# renders
# -------------------------------------------------------------------------------------------
def renders(L, sc, H, B, LT, br, zb, zs):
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
    head_items = [(n, P, world(M, zb), 0.15 if g == "lid" else None, None) for n, P, M, g in H]
    nolid = [(n, P, world(M, zb), None, None) for n, P, M, g in H if g != "lid"]
    beam_items = [(P.name, P, world(mat(), zb), None, None) for P in B]
    brk = [(n, P, mat(), None, None) for n, P, g in br]
    lat = [(n, P, mat()) + lat_style(n) for n, P, g in LT if n != "lathe_chuck125"]
    lat_scan = [(n, P, shift(zb - zs) if g in ("static", "spindle", "work", "tailstock") else mat()) + lat_style(n)
                for n, P, g in LT if n not in ("lathe_chuck125", "work_d100")]
    c0 = [20, zb + 60, 10]
    shoot("tls2_head_iso", nolid + beam_items + brk, cam(c0, 0.7, 0.55, 640))
    shoot("tls2_head_iso_back", nolid + beam_items + brk, cam(c0, 2.5, 0.6, 640))
    shoot("tls2_head_top", nolid + beam_items, cam(c0, 0.0, 1.5707, 560), h=900)
    shoot("tls2_head_closed", [x for x in head_items if x[0] == "tls2_body"]
          + [(n, P, M, None, None) for n, P, M, _, _ in head_items if n.startswith("tls2_lid")] + brk,
          cam(c0, 0.7, 0.55, 640))
    shoot("tls2_lathe_rest", head_items + brk + lat, cam([0, zb + 20, -20], 0.75, 0.5, 1100), w=1700, h=1100)
    shoot("tls2_lathe_scan", head_items + brk + lat_scan, cam([0, zb - 40, 0], 0.75, 0.5, 800), w=1700, h=1100)
    shoot("tls2_lathe_scan_top", head_items + brk + lat_scan, cam([0, zb - 40, 0], 0.0, 1.5707, 760), w=1700, h=1000)
    shoot("tls2_end_view", head_items + brk + lat_scan, cam([0, zb, -20], 0.0, 0.0, 800), w=1600, h=900)
    body_only = [(n, P, mat(), None, None) for n, P, M, g in H if n == "tls2_body"]
    shoot("tls2_body_print", body_only, cam([10, 40, 0], 0.6, 0.6, 600))


if __name__ == "__main__":
    rep = run(render="--no-render" not in sys.argv)
    print(json.dumps({k: v for k, v in rep.items() if k not in ("bodies",)}, indent=1)[:4000])
