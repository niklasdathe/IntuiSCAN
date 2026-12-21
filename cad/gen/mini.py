"""TLS-mini CAD: 1:1 bi-telecentric 4f relay, three identical K9 plano-convex singlets.

Arm frame (a, b, c): a along the beam away from the object plane (a = 0), b along the
spindle (lathe Y), c up (lathe Z), origin on the optical axis in the object plane.
Rx arm: a -> +x.  Tx arm: rotated 180 deg about the vertical axis through the beam
plane (a -> -x, b -> -y).  World = lathe frame of docs/cad/README.md (x across the bed,
y along the spindle, z up, spindle axis = (0, y, 0)).
All dimensions are the generator's own and `assumed` until a part is in hand; the lens
(f, D, CT, n) is read from params/tlsmini.yaml when it exists, else the defaults below.
Reference for the 4f geometry: Hecht, Optics 5th ed., sec. 5.2 (thin/thick lens),
PCX back focal length BFL = f - CT/n (convex side towards the collimated beam).
"""
from __future__ import annotations

import json
import math
import os

import numpy as np
import yaml

import sclib
from assemblies import Assembly
from sclib import EPS, Part, emit, frame, mat, rotz

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
CAD = os.path.join(ROOT, "cad")
FIG = os.path.join(ROOT, "docs", "figures", "cad")
TMP = os.environ.get("INTUICAD_TMP", "/tmp/intuicad")


def T(x=0.0, y=0.0, z=0.0, R=None):
    return mat(R, (x, y, z))


# ----------------------------------------------------------------------------------------
def load_params():
    """Lens and layout numbers from params/tlsmini.yaml (optics workstream); defaults if absent."""
    p = dict(f=80.0, D=40.0, CT=8.0, n=1.5168, R=81.3, L1_y=76.872, stop_y=158.44, sensor_y=317.57,
             col_vtx=40.0, src_y=121.6, zax=11.5, win=33.0, stop_mm=0.64, src_mm=(1.9, 1.4), field=(-3.1, 26.1),
             src="defaults (params/tlsmini.yaml not found)")
    path = os.path.join(ROOT, "params", "tlsmini.yaml")
    if os.path.exists(path):
        d = yaml.safe_load(open(path))
        v = lambda *k: (lambda x: x["value"] if isinstance(x, dict) and "value" in x else x)(
            __import__("functools").reduce(lambda a, b: a[b], k, d))
        r = d["receiver"]
        val = lambda n: r[n]["value"]
        p.update(f=float(val("L1_focal_mm")), D=float(val("L1_diameter_mm")), CT=float(val("L1_tc_mm")),
                 R=float(val("L1_R_mm")), L1_y=float(val("L1_y_mm")), zax=float(val("optical_axis_X_mm")),
                 stop_mm=float(val("stop_x_mm")), field=tuple(val("field_X_mm")),
                 col_vtx=abs(float(d["collimator"]["y_mm"]["value"])), src_y=abs(float(d["source"]["aperture_y_mm"]["value"])),
                 src_mm=(float(d["source"]["aperture_x_mm"]["value"]), float(d["source"]["aperture_z_mm"]["value"])),
                 win=float(d["object"]["clearance_window_y_mm"]["value"]))
        # stop plane Y and sensor Y are given in the notes only; recompute from the symmetric 4f relation
        import re
        m = re.search(r"stop plane Y = ([0-9.]+)", r["stop_shift_mm"]["note"])
        if m:
            p["stop_y"] = float(m.group(1))
        m = re.search(r"\(Y = ([0-9.]+)\)", r["sensor_shift_mm"]["note"])
        if m:
            p["sensor_y"] = float(m.group(1))
        p["src"] = "params/tlsmini.yaml (" + str(d.get("version")) + ")"
    return p


def sag(R, r):
    return R - math.sqrt(R * R - r * r)


class G:
    """Geometry numbers of the arm (all in the arm frame, mm)."""

    def __init__(self, p):
        self.p = p
        f, CT, D, R = p["f"], p["CT"], p["D"], p["R"]
        self.f, self.CT, self.D, self.R = f, CT, D, R
        self.bore = D + 0.6
        self.rl = 18.5                                    # seat / retainer ring radius on the curved faces
        self.sag_l = sag(R, self.rl)
        self.W = 28.0          # half width of the housing in b (and a at the folds)
        self.HC = 30.0         # half height of the horizontal leg in c
        self.CH = 22.0         # half width of the cavity
        self.aw = p["win"]     # window glass front face (object side)
        self.a0 = self.aw + 2.5
        self.zax = p["zax"]    # beam axis above the spindle axis
        self.yb = 36.0         # beam plane on the lathe (chuck face at y = 3.0)
        self.leg0 = -62.0 - self.zax                      # leg bottom (c) on the bridge top z = -62
        self.k = 3.0           # mirror-wall offset behind the reflecting plane
        # receiver (path positions from the object plane; vertical leg c measured from the fold centre)
        self.rx_vtx = p["L1_y"]
        self.rx_v2 = self.rx_vtx + CT
        self.rx_lip = self.rx_vtx + self.sag_l
        self.rx_ret = self.rx_v2 - self.sag_l + 0.5       # retainer ring start (4 mm thick)
        self.rx_cav0 = self.rx_v2 + 3.2
        self.rx_af = self.rx_v2 + 40.0
        self.rx_stop = p["stop_y"] - self.rx_af
        L2v1 = p["stop_y"] + (p["stop_y"] - self.rx_v2)
        self.rx_L2v1 = L2v1 - self.rx_af
        self.rx_L2v2 = self.rx_L2v1 + CT
        self.rx_sens = p["sensor_y"] - self.rx_af
        self.rx_ntop = 62.0
        self.rx_tt = self.rx_sens - 0.5
        # transmitter
        self.tx_vtx = p["col_vtx"]
        self.tx_v2 = self.tx_vtx + CT
        self.tx_lip = self.tx_vtx + self.sag_l
        self.tx_ret = self.tx_v2 - self.sag_l + 0.5
        self.tx_cav0 = self.tx_v2 + 3.2
        self.tx_af = self.tx_v2 + 22.0
        self.tx_src = p["src_y"] - self.tx_af


def poly_ac(P, pts, b0, b1, op="cut"):
    """Polygon in (a, c), extruded between b0 < b1."""
    P.prism([0, b1, 0], [1, 0, 0], [0, 0, 1], pts, b1 - b0, op=op)


def cavity_poly(g, a_cav0, a_f, c_top):
    k, h = g.k, g.CH
    pts = []
    if a_cav0 < a_f - h + k:
        pts += [(a_cav0, -h), (a_f - h + k, -h)]
    else:
        pts += [(a_cav0, a_cav0 - a_f - k)]
    pts += [(a_f + h, h - k), (a_f + h, c_top), (a_f - h, c_top), (a_f - h, h), (a_cav0, h)]
    return pts


def housing_outer(P, g, a_f, c_top):
    W, HC = g.W, g.HC
    P.box([g.a0, -W, -HC], [a_f + W, W, HC])
    P.box([a_f - W, -W, HC - 0.01], [a_f + W, W, c_top])
    P.box([a_f - W, -W, g.leg0], [a_f + W, W, -HC + 0.01])


def lens_seat(P, g, a_lip, a_b1, a_flat):
    """Bore along a (retainer end open into the cavity), corridor to the object side, set screws."""
    P.cyl([a_lip - 0.0, 0, 0], [1, 0, 0], g.bore, a_b1 - a_lip + 0.01, op="cut")
    # corridor with two baffle pockets (the material between them is the baffle)
    P.box([g.a0 - EPS, -8, -17], [a_lip + 0.01, 8, 17], op="cut")
    P.cyl([a_lip - 2.9, 0, 0], [1, 0, 0], 2 * g.rl, 3.0, op="cut")      # room for the convex dome inside the seat ring
    if a_lip - g.a0 > 36:
        for s in (10.0, 26.0):
            P.box([g.a0 + s, -14, -24], [g.a0 + s + 6, 14, 24], op="cut")
    # three radial M3 set screws on the retainer ring (+b, -b, +c)
    am = a_flat
    P.cyl([am, 28 + 0.5, 0], [0, -1, 0], 3.2, 9.0, op="cut")
    P.cyl([am, -28 - 0.5, 0], [0, 1, 0], 3.2, 9.0, op="cut")
    P.cyl([am, 0, g.HC + 0.5], [0, 0, -1], 3.2, 11.0, op="cut")


def window_frame_holes(P, g):
    for sb in (-1, 1):
        for sc in (-1, 1):
            P.hole([g.a0, sb * 22.0, sc * 26.0], [1, 0, 0], 4.0, 5.0)


def rx_nose(g):
    P = Part("mini_rx_nose", color="#2b2f36", material="PETG/ASA (black)", infill="25 %, 4 walls",
             orientation="on the b = -28 side face (the L lies flat); bores and cavity need supports",
             notes="receiver nose: window frame seat, L1 seat (convex rim on a lip), 45 deg fold wall, stop holder slot, leg to the bridge")
    af = g.rx_af
    housing_outer(P, g, af, g.rx_ntop)
    lens_seat(P, g, g.rx_lip, g.rx_cav0, g.rx_ret + 2.0)
    poly_ac(P, cavity_poly(g, g.rx_cav0, af, g.rx_ntop + EPS), -g.CH, g.CH)
    window_frame_holes(P, g)
    # stop strip slot (+b side) and mounting inserts of the stop holder
    cs = g.rx_stop
    P.box([af - 9, 18, cs - 2.6], [af + 9, 28 + EPS, cs + 2.6], op="cut")
    for s in (-1, 1):
        P.hole([af + s * 11, 28.0, cs], [0, -1, 0], 4.0, 5.0)
    # tube joint ears (+-b) with inserts
    for s in (-1, 1):
        P.box([af - 12, s * 28 if s > 0 else -36, g.rx_ntop - 8], [af + 12, 36 if s > 0 else -28, g.rx_ntop])
        P.hole([af, s * 32.0, g.rx_ntop], [0, 0, -1], 4.0, 6.0)
    # leg: M4 clearance to the bridge
    for sa in (-20, 20):
        for sb in (-20, 20):
            P.cyl([af + sa, sb, g.leg0 - EPS], [0, 0, 1], 4.5, 44.0, op="cut")
    return P


def rx_tube(g):
    P = Part("mini_rx_tube", color="#2b2f36", material="PETG/ASA (black)", infill="25 %, 4 walls",
             orientation="standing on the joint end; L2 seat prints as a horizontal bore with a downward lip",
             notes="receiver tube: L2 seat (convex rim on a lip, flat side retained from below), baffled corridor to the sensor, 3 push-pull ears")
    af, W = g.rx_af, g.W
    c0, c1 = g.rx_ntop, g.rx_tt
    P.box([af - W, -W, c0], [af + W, W, c1])
    for s in (-1, 1):
        P.box([af - 12, s * 28 if s > 0 else -36, c0], [af + 12, 36 if s > 0 else -28, c0 + 8])
        P.thru([af, s * 32.0, c0 + 9.0], [0, 0, -1], 3.4, 10.0)
    # cavity (square) up to the retainer, bore for the lens, lip, corridor above
    lipc = g.rx_L2v2 - g.sag_l
    cb0 = g.rx_L2v1 + g.sag_l - 5.0
    P.box([af - g.CH, -g.CH, c0 - EPS], [af + g.CH, g.CH, cb0], op="cut")
    P.cyl([af, 0, cb0 - 0.01], [0, 0, 1], g.bore, lipc - cb0 + 0.01, op="cut")
    P.box([af - 17.5, -8, lipc - 0.01], [af + 17.5, 8, c1 + EPS], op="cut")
    P.cyl([af, 0, lipc - 0.01], [0, 0, 1], 2 * g.rl, 3.0, op="cut")
    P.box([af - 22.3, -9, c1 - 8.0], [af + 22.3, 9, c1 + EPS], op="cut")      # room for the CDIP-22 package and the mask clip
    for s in (10.0, 26.0, 42.0):                      # baffle pockets
        if lipc + s + 6 < c1 - 6:
            P.box([af - 24, -14, lipc + s], [af + 24, 14, lipc + s + 6], op="cut")
    am = g.rx_L2v1 + g.sag_l - 2.5
    P.cyl([af, 28.5, am], [0, -1, 0], 3.2, 9.0, op="cut")
    P.cyl([af, -28.5, am], [0, 1, 0], 3.2, 9.0, op="cut")
    P.cyl([af + 28.5, 0, am], [-1, 0, 0], 3.2, 9.0, op="cut")
    # three push-pull ears for the sensor carrier (focus and tilt)
    for (ea, eb) in ((-40, 0), (40, 20), (40, -20)):
        P.box([af + ea - 7, eb - 7, c1 - 8], [af + ea + 7, eb + 7, c1])
        P.hole([af + ea, eb, c1], [0, 0, -1], 4.0, 6.0)
    return P


def tx_nose(g):
    P = Part("mini_tx_nose", color="#2b2f36", material="PETG/ASA (black)", infill="25 %, 4 walls",
             orientation="on the b = -28 side face (the L lies flat)",
             notes="transmitter nose: window frame seat, collimator seat, 45 deg fold in the diverging cone, source stencil seat on top, leg")
    af = g.tx_af
    housing_outer(P, g, af, g.tx_src)
    lens_seat(P, g, g.tx_lip, g.tx_cav0, g.tx_ret + 2.0)
    poly_ac(P, cavity_poly(g, g.tx_cav0, af, g.tx_src + EPS), -g.CH, g.CH)
    window_frame_holes(P, g)
    for sa in (-1, 1):                                  # led cap inserts on the top face
        for sb in (-1, 1):
            P.hole([af + sa * 25, sb * 25, g.tx_src], [0, 0, -1], 4.0, 6.0)
    for sa in (-20, 20):
        for sb in (-20, 20):
            P.cyl([af + sa, sb, g.leg0 - EPS], [0, 0, 1], 4.5, 44.0, op="cut")
    return P


def led_cap(g):
    af, cs = g.tx_af, g.tx_src
    P = Part("mini_led_cap", color="#2b2f36", material="PETG/ASA (black)", infill="40 %, 4 walls",
             orientation="top face down", notes="holds the opal diffuser on a ledge; LED star and heatsink on top; clamps the source stencil strip to the nose")
    P.box([af - 28, -28, cs + 0.2], [af + 28, 28, cs + 8.0])
    P.cyl([af, 0, cs + 0.2 - EPS], [0, 0, 1], 22.0, 3.0 + EPS, op="cut")
    P.cyl([af, 0, cs + 3.0], [0, 0, 1], 25.6, 4.6, op="cut")
    P.cyl([af, 0, cs + 7.0], [0, 0, 1], 12.0, 1.0 + EPS, op="cut")
    for sa in (-1, 1):
        for sb in (-1, 1):
            P.cyl([af + sa * 25, sb * 25, cs], [0, 0, 1], 3.4, 9.0, op="cut")
    return P


def window_frame(g):
    P = Part("mini_window_frame", color="#2b2f36", material="PETG/ASA (black)", infill="50 %",
             orientation="front face down", notes="holds the 25 x 50 x 1 mm slide-glass window against the nose face; 4 x M3")
    P.box([g.aw - 3.0, -g.W, -g.HC], [g.a0, g.W, g.HC])
    P.box([g.aw - 3.0 - EPS, -11, -22], [g.aw + 0.01, 11, 22], op="cut")
    P.box([g.aw, -12.9, -25.3], [g.a0 + EPS, 12.9, 25.3], op="cut")
    for sb in (-1, 1):
        for sc in (-1, 1):
            P.cyl([g.aw - 4.0, sb * 22.0, sc * 26.0], [1, 0, 0], 3.4, 8.0, op="cut")
    return P


def lens_retainer(g):
    P = Part("mini_lens_retainer", color="#596170", material="PETG", infill="100 %", orientation="flat",
             notes="ring OD 40.2, ID 35, 4 mm; pressed on the lens flat through 1 mm foam, locked by 3 radial M3 set screws (3 per arm lens)")
    P.cyl([0, 0, 0], [1, 0, 0], 40.2, 4.0)
    P.cyl([-EPS, 0, 0], [1, 0, 0], 35.0, 4.0 + 2 * EPS, op="cut")
    return P


def stop_holder(g):
    af, cs = g.rx_af, g.rx_stop
    P = Part("mini_stop_holder", color="#596170", material="PETG", infill="60 %", orientation="mounting face down",
             notes="2 x M3 in 7 mm holes: a/c adjust +-1.8 mm; stencil strip slid in b and locked by one M3; shims give the focus")
    P.box([af - 15, 28.0, cs - 7], [af + 15, 52.0, cs + 7])
    P.box([af - 8.5, 28.0 - EPS, cs - 0.35], [af + 8.5, 52.0 + EPS, cs + 0.35], op="cut")
    for s in (-1, 1):
        P.cyl([af + s * 11, 29.0 + 25.0, cs], [0, -1, 0], 7.0, 26.0, op="cut")
    P.hole([af, 44.0, cs + 7.0], [0, 0, -1], 4.0, 5.0)
    return P


def sensor_carrier(g):
    af, cs = g.rx_af, g.rx_sens
    P = Part("mini_sensor_carrier", color="#596170", material="PETG", infill="60 %", orientation="flat, board side up",
             notes="3 push-pull M3 points (focus c and tilt about a and b); TCD1304 board hangs below on 4 inserts")
    P.box([af - 47, -28, cs + 4.6], [af + 47, 28, cs + 11.0])
    for sa in (-34.5, 34.5):
        for sb in (-14.5, 14.5):
            P.hole([af + sa, sb, cs + 4.6], [0, 0, 1], 4.0, 5.0)
    for (ea, eb) in ((-40, 0), (40, 20), (40, -20)):
        P.cyl([af + ea, eb, cs + 4.0], [0, 0, 1], 3.4, 8.0, op="cut")
    return P


def mask_clip(g):
    af, cs = g.rx_af, g.rx_sens
    P = Part("mini_mask_clip", color="#596170", material="PETG", infill="100 %", orientation="flat",
             notes="holds the 90 um field-mask strip on the sensor window; clipped to the package, slot 32 mm")
    P.box([af - 21.5, -8, cs - 3.4], [af + 21.5, 8, cs - 1.3])
    P.box([af - 17, -3.5, cs - 3.4 - EPS], [af + 17, 3.5, cs - 1.3 + EPS], op="cut")
    return P


# ---------------------------------------------------------------- bought bodies (fit only)
def lens_body(g, name="lens"):
    f, CT, R, D = g.f, g.CT, g.R, g.D
    P = Part(name, kind="bought", color="#9fd3e6", opacity=0.45, material=f"K9/N-BK7 double-convex D{D:g} f{f:g}",
             notes=f"R1=R2={R:.1f}, CT={CT:g}; first vertex at the origin, axis +a")
    r, rm = D / 2, D / 4
    sr, sm = sag(R, r), sag(R, rm)
    P.revolve([0, 0, 0], [1, 0, 0], [0, 0, 1],
              [("arc", (0, 0), (sm, rm), (sr, r)), ("line", [(sr, r), (CT - sr, r)]),
               ("arc", (CT - sr, r), (CT - sm, rm), (CT, 0)), ("line", [(CT, 0), (0, 0)])],
              [0, 0, 0], [1, 0, 0])
    return P


def box_part(name, lo, hi, kind="bought", color="#cfd8dc", opacity=1.0, material=""):
    P = Part(name, kind=kind, color=color, opacity=opacity, material=material)
    P.box(lo, hi)
    return P


def mirror_glass(g):
    P = Part("mirror", kind="bought", color="#e8eef2", opacity=0.9, material="first-surface Al mirror 40 x 30 x 2")
    d = np.array([1, 1]) / math.sqrt(2)
    b = np.array([1, -1]) / math.sqrt(2)
    pt = lambda sd, sb: (float(sd * d[0] + sb * b[0]), float(sd * d[1] + sb * b[1]))
    P.prism([0, 15, 0], [1, 0, 0], [0, 0, 1], [pt(-20, 0), pt(20, 0), pt(20, -2), pt(-20, -2)], 30.0)
    return P


def beam_slab(g, name, a_f, c_end):
    """Field +-16 mm in c, +-3 mm in b; clipped at the 45 deg mirror plane c = a - a_f."""
    P = Part(name, kind="beam", color="#e0c030", opacity=0.35, material="imaging slab b +-3, field +-16")
    poly_ac(P, [(0, -16), (a_f - 16, -16), (a_f + 16, 16), (0, 16)], -3, 3, op="join")
    poly_ac(P, [(a_f - 16, -16), (a_f + 16, 16), (a_f + 16, c_end), (a_f - 16, c_end)], -3, 3, op="join")
    return P


def saddle_bracket(sgn, z_top):
    P = Part("mini_saddle_bracket_" + ("rx" if sgn > 0 else "tx"), kind="machined", color="#8e98a5",
             material="aluminium 5083 plate 10 mm + 8 mm spacer (as TLS-1)",
             notes="2x M5 into new tapped holes in the MiddlePlate side face (to be drilled; unverified)")
    x0, x1 = sorted((sgn * 98.0, sgn * 108.0))
    P.box([x0, 35.0, -160.0], [x1, 110.0, -125.0])
    P.box([x0, 86.0, -125.0], [x1, 110.0, z_top])
    s0, s1 = sorted((sgn * 90.0, sgn * 98.0))
    P.box([s0, 40.0, -140.0], [s1, 75.0, -125.0])
    for y in (47.0, 68.0):
        P.thru([sgn * 89.0 if sgn > 0 else -109.0, y, -132.5], [1, 0, 0], 5.5, 20.0)
    for y in (92.0, 104.0):
        P.hole([sgn * 103.0, y, z_top], [0, 0, -1], 4.2, 12.0)
    return P


# ----------------------------------------------------------------------------------------
def build_head(g):
    A = Assembly("mini_head")
    zax, yb = g.zax, g.yb
    Mrx = T(0, yb, zax)
    Mtx = mat(rotz(180), (0, yb, zax))
    f, CT = g.f, g.CT
    lens = lens_body(g)
    ret = lens_retainer(g)
    wf = window_frame(g)
    win = box_part("window", [g.aw, -12.5, -25], [g.aw + 1.0, 12.5, 25], color="#cfe8f0", material="slide glass 25 x 50 x 1")
    mir = mirror_glass(g)
    RR2 = frame((0, 0, -1), (0, 1, 0), (1, 0, 0))
    L2R = frame((0, 0, 1), (0, 1, 0), (-1, 0, 0))

    def at(nm, part, arm, a=0.0, b=0.0, c=0.0, R=None, group="", ex=(0, 0, 0)):
        loc = mat(R, (a, b, c))
        M0 = Mrx if arm == "rx" else Mtx
        A.add(f"{arm}_{nm}", part, sclib.compose(M0, loc), explode=(ex[0] * (1 if arm == "rx" else -1), ex[1] * (1 if arm == "rx" else -1), ex[2]),
              group=group)
    # receiver
    at("nose", rx_nose(g), "rx", ex=(0, 0, 0))
    at("tube", rx_tube(g), "rx", ex=(0, 0, 55))
    at("window_frame", wf, "rx", ex=(-40, 0, 0))
    at("window", win, "rx", ex=(-25, 0, 0))
    at("L1", lens, "rx", a=g.rx_vtx, ex=(-15, 0, 35))
    at("L1_ret", ret, "rx", a=g.rx_ret, ex=(10, 0, 35))
    at("mirror", mir, "rx", a=g.rx_af, ex=(0, 0, 30))
    at("stop_holder", stop_holder(g), "rx", ex=(0, 60, 0))
    at("stop", box_part("stop_strip", [g.rx_af - 7, -20, g.rx_stop - 0.06], [g.rx_af + 7, 36, g.rx_stop + 0.06], material="stencil strip 14 x 56, stop aperture"),
       "rx", ex=(0, 90, 0))
    at("L2", lens, "rx", a=g.rx_af, c=g.rx_L2v1, R=L2R, ex=(0, 0, 90))
    at("L2_ret", ret, "rx", a=g.rx_af, c=g.rx_L2v1 + g.sag_l - 0.5, R=RR2, ex=(0, 0, 70))
    at("sensor_carrier", sensor_carrier(g), "rx", ex=(0, 0, 150))
    cs = g.rx_sens
    brd = Part("sensor_board", kind="bought", color="#2e6b3a", material="TCD1304 module 75 x 35 x 1.6 + CDIP-22 package (dims unverified)")
    brd.box([g.rx_af - 37.5, -17.5, cs + 3.0], [g.rx_af + 37.5, 17.5, cs + 4.6])
    brd.box([g.rx_af - 20.8, -5.1, cs - 1.0], [g.rx_af + 20.8, 5.1, cs + 3.0])
    at("sensor", brd, "rx", ex=(0, 0, 130))
    at("mask_clip", mask_clip(g), "rx", ex=(0, 0, 100))
    at("field_mask", box_part("field_mask", [g.rx_af - 16, -2, cs - 1.22], [g.rx_af + 16, 2, cs - 1.1],
                              material="stencil strip, 90 um slot"), "rx", ex=(0, 0, 105))
    # transmitter
    at("nose", tx_nose(g), "tx")
    at("window_frame", wf, "tx", ex=(-40, 0, 0))
    at("window", win, "tx", ex=(-25, 0, 0))
    at("collimator", lens, "tx", a=g.tx_vtx, ex=(-15, 0, 35))
    at("collimator_ret", ret, "tx", a=g.tx_ret, ex=(10, 0, 35))
    at("mirror", mir, "tx", a=g.tx_af, ex=(0, 0, 30))
    cs2 = g.tx_src
    at("src_stencil", box_part("src_stencil", [g.tx_af - 28, -7, cs2], [g.tx_af + 28, 7, cs2 + 0.12], material="stencil strip, source aperture"),
       "tx", ex=(0, 0, 60))
    at("led_cap", led_cap(g), "tx", ex=(0, 0, 110))
    dif = Part("diffuser", kind="bought", color="#f3f3ee", opacity=0.8, material="opal PMMA D25 x 2")
    dif.cyl([g.tx_af, 0, cs2 + 3.2], [0, 0, 1], 25.0, 2.0)
    at("diffuser", dif, "tx", ex=(0, 0, 85))
    led = Part("led_star", kind="bought", color="#8f959c", material="LED star 20 mm + 25x25x10 heatsink")
    led.cyl([g.tx_af, 0, cs2 + 8.0], [0, 0, 1], 20.0, 1.6)
    led.box([g.tx_af - 12.5, -12.5, cs2 + 9.6], [g.tx_af + 12.5, 12.5, cs2 + 19.6])
    at("led", led, "tx", ex=(0, 0, 150))
    # beams
    A.add("beam_rx", beam_slab(g, "beam_rx", g.rx_af, g.rx_sens), Mrx, group="beam")
    A.add("beam_tx", beam_slab(g, "beam_tx", g.tx_af, g.tx_src), Mtx, group="beam")
    # bridge and brackets
    x0, x1 = -112.0, g.rx_af + 32.0
    br = Part("mini_bridge", kind="machined", color="#aab2bd", material="aluminium 6061 plate 10 mm (saw / JLCCNC)",
              notes="U-frame bridge below the part; legs of both arms on 4 x M4 each; brackets M5 at x = +-103")
    br.box([x0, 8.0, -72.0], [x1, 110.0, -62.0])
    for arm, af, sg in (("rx", g.rx_af, 1), ("tx", g.tx_af, -1)):
        for sa in (-20, 20):
            for sb in (-20, 20):
                br.hole([sg * (af + sa), yb + sb, -62.0], [0, 0, -1], 3.3, 8.0)
    for sg in (-1, 1):
        for y in (92.0, 104.0):
            br.hole([sg * 103.0, y, -72.0], [0, 0, 1], 4.2, 8.0)
    A.add("bridge", br, group="frame")
    A.add("bracket_rx", saddle_bracket(1, -72.0), group="frame")
    A.add("bracket_tx", saddle_bracket(-1, -72.0), group="frame")
    A.info["g"] = g.__dict__.copy()
    return A


def p1_mini(g):
    """Bench: head standing on its bridge on four rubber feet, V-blocks for pins, no lathe."""
    A = build_head(g)
    A.name = "mini_p1_bench"
    A.insts = [i for i in A.insts if not i.name.startswith("bracket_")]
    yb = g.yb
    d_nom = 10.0
    z_apex = g.zax - d_nom / 2 * math.sqrt(2)
    for k, dy in enumerate((-15.0, 15.0)):
        P = Part("mini_vblock", color="#3b4350", material="PETG, 100 % walls", infill="40 %", orientation="base down",
                 notes="90 deg V, apex height set for a D10 pin centred on the beam axis (pins D4-D16 shift by r*1.41); measured slice y = beam plane stays free")
        w = 30.0
        P.box([-w / 2, -8, -62.0], [w / 2, 8, z_apex + 10.0])
        # 90 degree V from the top: depth 10 above the apex
        P.prism([0, 8 + EPS, 0], [1, 0, 0], [0, 0, 1], [(0, z_apex), (12.0, z_apex + 12.0), (-12.0, z_apex + 12.0)], 16 + 2 * EPS, op="cut")
        A.add(f"vblock{k}", P, T(0, yb + dy, 0), explode=(0, dy * 3, 20), group="stage")
    pin = Part("gauge_pin", kind="bought", color="#d0d4d8", material="DIN 2269 class 1 pin D10 x 70 (certified)")
    pin.cyl([0, -35.0, 0], [0, 1, 0], 10.0, 70.0)
    A.add("gauge_pin", pin, T(0, yb, g.zax), explode=(0, 0, 70), group="stage")
    return A


def p2_mini(g):
    A = build_head(g)
    A.name = "mini_p2_lathe"
    import assemblies as asm
    rows = asm.lathe_envelope(None, "/nonexistent", os.path.join(CAD, "gen", "lathe_envelope.json"))
    for P, grp in asm.lathe_parts(None, rows):
        A.add(P.name, P, group="lathe_" + grp)
    w = Part("workpiece_d50", kind="lathe", color="#c9a46a", opacity=0.9, material="test part D50 x 150 from the chuck face")
    w.cyl([0, 3.0, 0], [0, 1, 0], 50.0, 150.0)
    A.add("workpiece_d50", w, group="lathe_part")
    return A


# ----------------------------------------------------------------------------------------
def cmds_of(A, skip=lambda i: False):
    out = []
    for i in A.insts:
        if not skip(i):
            out += emit(i.part, i.name, i.M)
    return out


def run_checks(A, tag, lathe_check=False):
    os.makedirs(TMP, exist_ok=True)
    kind = {i.name: i.part.kind for i in A.insts}
    solids = [n for n, k in kind.items() if k in ("printed", "bought", "machined")]
    beams = [n for n, k in kind.items() if k == "beam"]
    lat = [n for n, k in kind.items() if k == "lathe"]
    cmds = cmds_of(A)
    step = os.path.join(CAD, "step", f"{tag}.step")
    cmds.append({"command": "file.export", "params": {"format": "step", "path": step, "bodies": solids}})
    q = [{"command": "inspect.interference", "params": {"bodies": solids}},
         {"command": "inspect.interference", "params": {"bodies": beams, "against": solids + lat}}]
    if lat:
        q += [{"command": "inspect.interference", "params": {"bodies": solids, "against": lat}},
              {"command": "inspect.clearance", "params": {"bodies": solids, "against": lat, "clearance": 15.0}}]
    q.append({"command": "inspect.measure", "params": {}})
    cmds += q
    sc = os.path.join(CAD, "sc", f"{tag}.sc")
    res = sclib.run_script(cmds, os.path.join(TMP, f"{tag}.json"), save=sc, results=True)[-len(q):]
    OPT = ("lens", "L1", "L2", "collimator", "window", "stencil", "mirror", "stop", "mask", "sensor", "diffuser", "led", "pin")
    pairs = lambda r: [dict(a=x["a"], b=x["b"], volume_mm3=round(x["volume_mm3"], 2)) for x in r["interferences"] if x["volume_mm3"] >= 1.0]
    rep = dict(assembly=tag, solid_vs_solid=pairs(res[0]), beam_contacts=[], lathe_vs_solid=[], near_lathe_mm=[])
    for x in res[1]["interferences"]:
        if x["volume_mm3"] < 1.0:
            continue
        other = x["b"] if x["a"] in beams else x["a"]
        intended = (kind[other] == "bought" and any(s in other for s in OPT)) or other.startswith("workpiece")
        rep["beam_contacts"].append(dict(body=other, beam=x["a"] if x["a"] in beams else x["b"], volume_mm3=round(x["volume_mm3"], 1), intended=intended))
    k = 2
    if lat:
        rep["lathe_vs_solid"] = pairs(res[2])
        near = res[3].get("near", [])
        rep["near_lathe_mm"] = sorted([dict(a=x.get("a"), b=x.get("b"), d=round(x.get("distance_mm", x.get("distance", 0)), 2)) for x in near],
                                      key=lambda x: x["d"])[:20]
        k = 4
    bb = {b["name"]: b["bbox"] for b in res[k].get("bodies", [])}
    sol = {n: v for n, v in bb.items() if kind.get(n) in ("printed", "bought", "machined")}
    lo = np.min([v["min"] for v in sol.values()], axis=0)
    hi = np.max([v["max"] for v in sol.values()], axis=0)
    rep["envelope"] = dict(min=[round(float(x), 1) for x in lo], max=[round(float(x), 1) for x in hi],
                           size=[round(float(h - l), 1) for l, h in zip(lo, hi)])
    rep["bboxes"] = {n: v for n, v in sol.items()}
    rep["n_solids"] = len(solids)
    os.makedirs(os.path.join(CAD, "reports"), exist_ok=True)
    json.dump(rep, open(os.path.join(CAD, "reports", f"interference_{tag}.json"), "w"), indent=1)
    unint = [p for p in rep["beam_contacts"] if not p["intended"]]
    print(f"{tag}: solid-solid {len(rep['solid_vs_solid'])}, beam contacts {len(rep['beam_contacts'])} (unintended {len(unint)}), "
          f"lathe {len(rep['lathe_vs_solid'])}; envelope {rep['envelope']['size']}")
    for p in rep["solid_vs_solid"] + unint + rep["lathe_vs_solid"]:
        print("   ", p)
    return rep


def export_stl(g):
    A = p1_mini(g)
    os.makedirs(os.path.join(CAD, "mini"), exist_ok=True)
    seen, cmds, names, qty = {}, [], [], {}
    for AA in (A, p2_mini(g)):
        for i in AA.insts:
            if i.part.kind == "printed":
                qty.setdefault(i.part.name, {}).setdefault(AA.name, 0)
                qty[i.part.name][AA.name] += 1
                if i.part.name not in seen:
                    seen[i.part.name] = i.part
    for n, P in seen.items():
        cmds += emit(P, n)
        names.append(n)
    for n in names:
        cmds.append({"command": "file.export", "params": {"format": "stl", "path": os.path.join(CAD, "mini", n + ".stl"),
                                                          "bodies": [n], "quality": "standard", "flat_faces": "compact"}})
    rep = sclib.run_script(cmds, os.path.join(TMP, "mini_stl.json"))
    vol = {b["name"]: b for b in rep.get("bodies", [])}
    rows = []
    for n in names:
        P, b = seen[n], vol.get(n, {})
        bb = b.get("bbox", {})
        dims = [round(bb["max"][k] - bb["min"][k], 1) for k in range(3)] if bb else []
        rows.append(dict(name=n, qty=qty[n], material=P.material, infill=P.infill, orientation=P.orientation, notes=P.notes,
                         volume_cm3=round(b.get("volume_mm3", 0) / 1000, 1), bbox=dims))
    json.dump(rows, open(os.path.join(CAD, "reports", "mini_printed_parts.json"), "w"), indent=1)
    with open(os.path.join(ROOT, "docs", "cad", "mini-printed-parts.md"), "w") as fh:
        fh.write("# TLS-mini printed parts\n\nGenerated by `python3 cad/gen/build.py mini-stl` (do not edit). STL in `cad/mini/`. "
                 "Assumptions as in `mini.md`: 0.4 mm nozzle, 0.2 mm layers, black PETG or ASA, M3 heat-set inserts (hole 4.0 mm). "
                 "Volumes and boxes are modelled, not sliced.\n\n| Part | Qty (bench, lathe) | Material | Infill | Orientation | cm3 | Box mm | Notes |\n|---|---|---|---|---|---|---|---|\n")
        for r in rows:
            fh.write(f"| `{r['name']}` | {', '.join(f'{k}: {v}' for k, v in r['qty'].items())} | {r['material']} | {r['infill']} | "
                     f"{r['orientation']} | {r['volume_cm3']} | {' x '.join(map(str, r['bbox']))} | {r['notes']} |\n")
    print("STL:", len(names), "printed parts")


def render_all(g, which=("p1", "p2")):
    import render
    cam = render.cam
    nobeam = lambda i: i.part.kind != "beam"
    if "p1" in which:
        A = p1_mini(g)
        shoot = lambda *a, **k: render.shoot(A, *a, **k)
        shoot("mini_p1_iso", cam([60, 40, 90], 0.6, 0.45, 700), nobeam)
        shoot("mini_exploded", cam([60, 40, 140], 0.6, 0.4, 1000), nobeam, explode=1.0, w=1700, h=1100)
        shoot("mini_beam", cam([60, 40, 90], 0.6, 0.45, 700), lambda i: True, ghost=tuple(i.name for i in A.insts if i.part.kind == "printed"))
        shoot("mini_p1_side", cam([60, 40, 90], 0.0, 0.0, 700), nobeam, h=1000)
    if "p2" in which:
        A = p2_mini(g)
        shoot = lambda *a, **k: render.shoot(A, *a, **k)
        ghost = tuple(i.name for i in A.insts if i.part.kind == "lathe")
        shoot("mini_p2_iso", cam([20, 60, 20], 0.8, 0.4, 900), nobeam, ghost=ghost)
        shoot("mini_p2_end", cam([20, 60, 20], 0.0, 0.0, 900), nobeam, ghost=ghost, h=1100)
        shoot("mini_p2_top", cam([20, 60, 20], 0.0, 1.5707, 900), nobeam, ghost=ghost, h=1000)
        shoot("mini_p2_chuck", cam([40, 40, 0], 1.9, 0.35, 600), nobeam, ghost=ghost)
