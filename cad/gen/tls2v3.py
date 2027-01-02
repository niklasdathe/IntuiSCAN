#!/usr/bin/env python3
"""TLS-2 v3 head: both modules in one size of plain aluminium tube, 80 x 80 x 2 (issue #101).

python3 cad/gen/tls2v3.py [--no-render] [--no-fe] | --fe-only

Writes cad/sc/tls2v3_head.sc, cad/step/tls2v3_head.step, cad/reports/tls2v3.json,
docs/cad/tls2v3.md and docs/figures/cad/tls2v3_*.png.

Same optics as v2.7 (TLS-2e, params/tls2.yaml), same frames as cad/gen/tls2v2.py: local x across
the bed (beam), y = machine Z minus the beam plane, z up with the spindle axis at z = 0.

Design for cost (the concept study docs/cad/concepts.md, K1 shrunk to the smallest listed tube):
- each module is an 80 x 80 x 2 EN AW-6060 tube (Lemu ARK5802), cut on a tube laser in
  one pass: both ends, one window slot and a few holes;
- one optics plate per module from two laser-cut sheets bonded together, nothing milled: 5 mm with the
  tapped holes, 2 mm on top with the lens slots cut through (issue #173); the L1 and collimator strips are cut to 66 mm along the field
  (the field uses 60 mm, sim/optics/tests/test_l1_crop.py) and bonded into their slots;
- the stop, sensor and slit carriers are laser-cut from 4 mm sheet and bent once (issue #173); the mirror
  mounts are pieces of 50 x 50 x 3 equal angle (EN 755-9), sawn and drilled; the L2 pair sits in a sawn 24 x 12 flat bar;
- two 4 mm end caps per module (2-D cut) on 1 mm EPDM gaskets, clamped by four M3 tie rods in the
  inner corners; the window is bonded to the inside of the tube wall (neutral-cure silicone);
- every screw head faces down or sideways; the outside has no ledge or pocket (pour test).
- the sensor sits on our own 26 x 50 mm TCD1304 board (electronics/sensor_board, issue #105).
"""
from __future__ import annotations

import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))

import sclib                        # noqa: E402
from sclib import Part, emit, mat   # noqa: E402
import tls2 as t1                   # noqa: E402
import tls2v2 as T                  # noqa: E402
import concepts as K                # noqa: E402
import dfm                          # noqa: E402
import meshpour                     # noqa: E402

sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "electronics", "sensor_board")))
import design as SB                 # noqa: E402  (sensor board: size, holes, parts)


def _temp_board():
    """electronics/temp_board/design.py, which has the same module name as the sensor board's."""
    import importlib.util
    s = importlib.util.spec_from_file_location("temp_board_design", os.path.join(HERE, "..", "..", "electronics", "temp_board", "design.py"))
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m


TB = _temp_board()                  # temperature board: size

V = T.V
CAD, FIG, TMP, ROOT = t1.CAD, t1.FIG, t1.TMP, t1.ROOT

# ------------------------------------------------------------------ dimensions (mm)
TUBE = (80.0, 80.0, 2.0)           # Lemu ARK5802, EN AW-6060/6063 (EN 755-9 tolerances)
XW = K.XW + 2.0                    # 68.5: tube outer face; the window glass bonded on it reaches K.XW = 66.5,
                                   # the study's clearance face (r 62.5 + 4 at any Z)
ZA = 23.5
ZB = ZA - TUBE[1] / 2              # -16.5 tube underside
TW = TUBE[2]
ZF = ZB + TW                       # -14.5 inner floor
ZT = ZB + TUBE[1] - TW             # 61.5 inner ceiling
PT_BASE, PT_TOP = 5.0, 2.0         # optics plate: tapped base sheet, and the sheet with the lens slots on it (issue #173)
PT = PT_BASE + PT_TOP
ZP = ZF + PT                       # -7.5 plate top
CROP = 66.0                        # L1 / collimator strip height along the field
SLOT = ZA - CROP / 2               # -9.5 lens slot floor (= cropped lens bottom)
ANG60, ANG50 = (60.0, 4.0), (50.0, 4.0)     # bent carriers (height, sheet thickness)
BEND_R = 4.0                       # inside bend radius of the carriers: 1 x t, the least for EN AW-5754 H22 (assumed, ask the shop)
MIR_FOOT, MIR_PULL, MIR_PUSH = -17.5, -9.2, -14.5    # mirror mount foot behind the mirror: rear edge, pull and push screws
MIR_ANGLE = (50.0, 3.0)   # mirror mounts: foot top at the mirror bottom (za - 28)
MIR_GRIP = 2.5            # the angle is longer than the glass by this at each end: its sawn ends are the flats a gripper holds (issue #242)
GRIP = (6.0, 1.5)         # notches in the two long edges of a carrier foot (length along the beam, depth): a jaw in them
                          # cannot slip along the beam (issue #242)
CAP_T, GASKET_T = 4.0, 1.0
YFULL = 60.0                       # optics plate full width up to here (bracket bolts at y 40/52), then the arm
TUBE_RO, TUBE_RI = 1.0, 0.5        # tube corner radii (EN 755-9 allows up to ~1.5 x t; Lemu value unverified)
SLOT_W, SLOT_H = 20.0, 64.5       # window slot (y, z): the traced light is +-31.6 high here, 0.6 each side (issues #132, #167)
WIN = (24.0, 68.5, 2.0)           # window (y, z, t): 2 mm bond lands all round the slot
RELIEF_D = 2.0                     # dogbone cutter for the slots in the L2 bar
NUT_CB_D, NUT_CB_H, NUT_M = 9.0, 2.0, 1.8   # rear-cap counterbore (fits a 5.5 mm nut driver, OD about 8) and thin-nut height
ROD_D = 3.0                        # M3 A2 threaded rod
ROD_IN = 3.25                      # rod axis from the inner walls: clears the window and the cropped lenses (0.25 mm)
BOARD = (SB.BOARD_W, SB.BOARD_H, SB.BOARD_T)   # TCD1304 board (x, z, thickness), electronics/sensor_board
CCD_FRONT = SB.CCD_PKG[2] + SB.SOCKET_H        # glass front above the board: package height + turned-pin sockets
PIX_DEPTH = SB.glass_to_pixel()[1]              # glass front to the traced image plane (window included)
STANDOFF = 3.0                     # board to carrier: clears the socket tails (SB.TAIL) behind the board
STOP_SCREW = 18.5                  # foot screws in front of the stop: at +6 mm the 9 mm washer still lies on the flat foot, before the bend
STOP_WIN = (8.0, 10.0)             # light window in the stop carrier (x, z): passes the whole cone at both ends of the travel (issue #242)
SC_FOOT = 28.5                     # sensor carrier foot: 5 mm of focus travel towards the L2 bar
# Cable glands, both in the outer side walls (issue #126), LAPP SKINTOP ST-M (catalogue table): length, thread, spanner
# size; hole = thread + 0.5; locknut envelope (across corners, height): assumed.
GLAND_M16 = dict(name="M16x1.5", d=16.0, length=34.0, thread=8.0, af=19.0, hole=16.5, nut=(26.0, 5.0))    # cable 4-10 mm
GLAND_M12 = dict(name="M12x1.5", d=12.0, length=30.0, thread=8.0, af=15.0, hole=12.5, nut=(20.0, 5.0))    # cable 3.5-7 mm
# Cables: igus chainflex CF240.PUR, data sheet 11/2025 (shielded 0.14 mm2 cores, PUR jacket): largest outside
# diameter; minimum bend radius 5 x d fixed, 10 x d in a cable chain. The receiver takes 14 cores: the 8 of the sensor
# board, 4 for the temperature sensor (#140), 2 spare grounds. The LED takes 4, two per pole.
CABLE_RX = ("igus chainflex CF240.PUR.01.14, 14 x 0.14 mm2 shielded", 7.5)
CABLE_TX = ("igus chainflex CF240.PUR.01.04, 4 x 0.14 mm2 shielded", 5.5)
BEND_FIXED = 5.0                   # x d
CORE_D = 1.0                       # one 0.14 mm2 core with its insulation: assumed
BUNDLE_D = 4.0                     # the cores between the plug and the end of the jacket: assumed
TEMP_BOARD = TB.SIZE                # our own TMP117 board (issue #162): length along y, height, thickness over all
TEMP_TOP = 5.0                     # its upper edge above the plate: half on the plate, half on the L2 bar
TEMP_Y = 93.5                      # its front end; bonded to the side of the plate arm and the L2 bar (issue #140)
BUNDLE_T = 2.5                     # its four cores: assumed
RX_GLAND = (130.0, 40.0)           # y, z: between the L2 bar and the sensor, clear of the rod and the image cone
TX_GLAND = (85.0, 9.5)             # y, z: beside the LED; low, so the cable's turn stays under the lathe's lid
# IntuiLATHE's scanner post in the head frame (its mechanics/design/concept.py and methods/machine.py). The head sits on
# it as built here, not mirrored: x = machine X, y = beam plane - machine Z, z = machine Y (issue #126).
BRIDGE = dict(y=(70.0, 100.0), top=72.0, t=6.0, post=194.0)
BRIDGE_END = -158.0                # the bridge has to end here (-170 in the lathe today) for the LED cable's turn
BOX_X, BOX_Y = 212.0, 44.2         # cable entry face of the electronics box: middle x, y (issue #128); 14.2 mm further from the turret since the
#                                    lathe carries the head 109 instead of 125 mm in front of the tools (IntuiLATHE issue 91)
TX_TURN_Y = 95.0                   # where the LED cable turns down to the box, so that its last bend fits
BOX_RX_Z, BOX_TX_Z = -40.0, 2.0    # its two glands (cad/gen/saddle_box.py)
BOX_CHAIN_Z, BOX_USB_Z = -70.0, -19.0   # the two outgoing ones on the same face: the boring bars pass the other (issue #170)
LED_STAR_T = 1.6                   # 20 mm star board
LED_DIE_H = 0.9                    # LED chip above the star: assumed, read it on the part
LED_GAP = 5.0                      # chip to diffuser, as the light model assumes (sim/optics/transmitter.py led_gap_mm)
SPACER = (40.0, 2.0)               # LED spacer: 40 x 40 x 2 square tube, sawn (issue #127)
AL_ANGLE = "aluminium EN AW-6060 T66 equal angle (EN 755-9)"
TAP_DRILL = {"M2.5": 2.05, "M3": 2.5, "M5": 4.2}       # tapping drill (coarse thread: diameter - pitch)
AL_SHEET = "aluminium EN AW-5754 H22 sheet, laser cut"


class VPart(Part):
    """Part that also logs its 2.5-D prisms for the voxel FE and pour test (concepts.py)."""

    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        self.vlog = []
        self.cuts, self.taps, self.sinks, self.bends = [], 0, 0, 0      # laser contours (mm each) and drill-press work (issue #173)

    def thru(self, p, u, d, depth, **k):
        self.cuts.append(math.pi * d)
        super().thru(p, u, d, depth, **k)

    def std_hole(self, p, u, **k):
        if k.get("thread"):
            self.cuts.append(math.pi * TAP_DRILL[k["thread"]])
            self.taps += 1
        super().std_hole(p, u, **k)

    def vbox(self, lo, hi, op="join"):
        self.box(lo, hi, op=op)
        self.vlog.append((K.rect(lo[0], hi[0], lo[1], hi[1]), float(lo[2]), float(hi[2]), op))

    def vz(self, pts, z0, z1, op="join"):
        pts = [tuple(map(float, p)) for p in pts]
        self.prism([0, 0, z0], [1, 0, 0], [0, 1, 0], pts, z1 - z0, op=op)
        self.vlog.append((np.asarray(pts), float(z0), float(z1), op))

    def vxz(self, pts, y0, y1, op="join"):
        """x-z section from y0 to y1 (sketch on y = y1, extruded to -y, as dfm.rprism_y)."""
        pts = [tuple(map(float, p)) for p in pts]
        self.prism([0, y1, 0], [1, 0, 0], [0, 0, 1], pts, y1 - y0, op=op)
        self.vlog.append((np.asarray(pts), float(y0), float(y1), "xz" + op))


def rect(x0, x1, y0, y1):
    return [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]


def slot_z(P, x0, x1, y0, y1, z0, z1, r=None):
    """Through slot along z, with full end radii unless the corner radius r is given."""
    r = r or 0.48 * min(x1 - x0, y1 - y0)
    dfm.rprism_z(P, rect(x0, x1, y0, y1), z0, z1, [r] * 4, op="cut")
    P.cuts.append(2 * (x1 - x0 + y1 - y0))


def layout():
    L = K.layout()
    L.zt0 = ZB
    return L


def ext(L, s):
    """Tube x span and y span of a module."""
    a, b = sorted((s * XW, s * (XW + TUBE[0])))
    if s > 0:
        yu = L.y_pix - PIX_DEPTH + CCD_FRONT + BOARD[2] + STANDOFF
        y1 = yu + ANG60[1] + L.tr["sensor_focus"] + 2.1
    else:
        ya = L.y_srcA + K.TX_SHIFT
        y1 = ya + 27.66 + spacer_len() - LED_STAR_T + L.tr["source_focus"] + 1.84
    return a, b, -16.0, round(y1, 1)


# ------------------------------------------------------------------ shared parts
def tube_part(L, mod, s, kit):
    a, b, y0, y1 = ext(L, s)
    P = VPart(f"tls2v3_{mod}_tube", kind="machined", color="#aab3bf", opacity=1.0,
              material="aluminium tube 80 x 80 x 2, EN AW-6060 T66 (Lemu ARK5802)",
              notes=f"{y1 - y0:.0f} mm long; ends, window slot {SLOT_H:g} x {SLOT_W:g}, floor and gland holes cut in "
                    "one pass on a tube laser (issue #173)")
    pts_o, pts_i = rect(a, b, ZB, ZB + TUBE[1]), rect(a + TW, b - TW, ZF, ZT)
    dfm.rprism_y(P, pts_o, y0, y1, [TUBE_RO] * 4)
    dfm.rprism_y(P, pts_i, y0 - 1, y1 + 1, [TUBE_RI] * 4, op="cut")
    P.vlog += [(np.asarray(pts_o, float), y0, y1, "xzjoin"), (np.asarray(pts_i, float), y0 - 1, y1 + 1, "xzcut")]
    xs = a if s > 0 else b                     # window slot: Ø6 end mill from outside, R3 corners
    x0 = xs - s * 1.0
    dfm.rprism(P, rect(-SLOT_W / 2, SLOT_W / 2, ZA - SLOT_H / 2, ZA + SLOT_H / 2), [x0, 0, 0], [0, s * 1.0, 0], [0, 0, 1],
               TW + 2.0, [3.0] * 4, op="cut")
    P.cuts += [2 * (TUBE[0] + TUBE[1])] * 2 + [2 * (SLOT_W + SLOT_H)]        # both ends and the window slot
    return P


def spacer_len():
    """Length of the LED spacer: star, chip height and the gap the light model assumes (issue #127)."""
    return LED_STAR_T + LED_DIE_H + LED_GAP


def gland_box(g, s, yz):
    """Box of a gland outside the outer side wall of module s."""
    r, x = g["af"] / math.cos(math.pi / 6) / 2, XW + TUBE[0]
    xs = sorted((s * x, s * (x + g["length"] - g["thread"])))
    return dict(x=[round(v, 1) for v in xs], y=[round(yz[0] - r, 1), round(yz[0] + r, 1)],
                z=[round(yz[1] - r, 1), round(yz[1] + r, 1)])


def gland(name, g, s, yz, cable_d):
    """Cable gland with its locknut in the outer side wall (axis x) of module s."""
    y, z = yz
    x, u = s * (XW + TUBE[0]), [s, 0, 0]
    out = g["length"] - g["thread"]
    gl = Part(name, kind="bought", color="#2b2b2b",
              material=f"cable gland {g['name']} IP68, LAPP SKINTOP ST-M or equal, with locknut")
    gl.cyl([x, y, z], u, g["af"] / math.cos(math.pi / 6), out)
    gl.cyl([x + s * 0.01, y, z], [-s, 0, 0], g["d"], g["thread"])
    gl.cyl([x - s * TW, y, z], [-s, 0, 0], *g["nut"])
    gl.thru([x + s * (out + 1), y, z], [-s, 0, 0], cable_d + 0.2, g["length"] + 2)      # the seal closes on the jacket
    return gl


def cable_runs(L):
    """Outside runs of both cables, from the gland tip to the gland tip at the electronics box (head frame):
    {name: (diameter, [(point, bend radius or None)])}. Every bend is at least 5 x d."""
    xo = XW + TUBE[0]
    dr, dt = CABLE_RX[1], CABLE_TX[1]
    rr, rt = BEND_FIXED * dr, BEND_FIXED * dt
    y, z = RX_GLAND
    x0 = xo + GLAND_M16["length"] - GLAND_M16["thread"]
    rx = [((x0, y, z), None), ((BOX_X, y, z), rr), ((BOX_X, y, BOX_RX_Z), rr),
          ((BOX_X, BOX_Y + GLAND_M16["length"] - GLAND_M16["thread"], BOX_RX_Z), None)]
    y, z = TX_GLAND
    x0 = -(xo + GLAND_M12["length"] - GLAND_M12["thread"])
    top = BRIDGE["top"] + dt / 2 + 0.25                 # lying on the bridge
    # up and back over the tube in two bends of 135 and 45 deg, inside the lathe's lid
    t1_, t2_ = rt * math.tan(math.radians(67.5)), rt * math.tan(math.radians(22.5))
    x1 = x0 - t1_
    x2 = x1 + (top - z)                                 # the 45 deg line reaches the bridge height here
    assert (top - z) * math.sqrt(2) >= t1_ + t2_, "no room between the two bends of the LED cable"
    tx = [((x0, y, z), None), ((x1, y, z), rt), ((x2, y, top), rt), ((150.0, y, top), 60.0),
          ((BOX_X, TX_TURN_Y, top + 9.0), rt), ((BOX_X, TX_TURN_Y, BOX_TX_Z), rt),
          ((BOX_X, BOX_Y + GLAND_M12["length"] - GLAND_M12["thread"], BOX_TX_Z), None)]
    return {"rx": (dr, rx), "tx": (dt, tx)}


def rounded(pts, n=9):
    """Polyline of a run with its corners rounded at their radius (closed form: tangent length r / tan(angle / 2))."""
    out = [np.asarray(pts[0][0], float)]
    for i in range(1, len(pts) - 1):
        p, r = np.asarray(pts[i][0], float), pts[i][1]
        a, b = (np.asarray(pts[k][0], float) - p for k in (i - 1, i + 1))
        a, b = a / np.linalg.norm(a), b / np.linalg.norm(b)
        th = math.acos(float(np.clip(a @ b, -1, 1)))
        c = p + (a + b) / np.linalg.norm(a + b) * r / math.sin(th / 2)
        s_, e_, w = p + a * r / math.tan(th / 2) - c, p + b * r / math.tan(th / 2) - c, math.pi - th
        out += [c + (s_ * math.sin((1 - k) * w) + e_ * math.sin(k * w)) / math.sin(w) for k in np.linspace(0, 1, n)]
    return np.array(out + [np.asarray(pts[-1][0], float)])


def run_length(pts):
    p = rounded(pts, 60)
    return float(np.linalg.norm(np.diff(p, axis=0), axis=1).sum())


def cable_envelope(L):
    """Boxes of the glands and the outside cable runs, head frame (the lathe's overlap check needs them)."""
    out = {}
    for mod, g, s, yz in (("rx", GLAND_M16, 1, RX_GLAND), ("tx", GLAND_M12, -1, TX_GLAND)):
        d, pts = cable_runs(L)[mod]
        q = rounded(pts, 40)
        out[mod] = dict(gland=gland_box(g, s, yz), cable_d=d, bend_mm=BEND_FIXED * d, length_mm=round(run_length(pts), 0),
                        run={k: [round(float(q[:, i].min() - d / 2), 1), round(float(q[:, i].max() + d / 2), 1)] for i, k in enumerate("xyz")})
    return out


def cable_routes(L):
    """The cables as SolidCraft cable routes (route.create / route.body): (body, gland body the anchors hang on,
    outside diameter, colour, material, [(point in the head frame, bend radius or None)])."""
    ybf = L.y_pix - PIX_DEPTH + CCD_FRONT
    yc, zc = cable_y(ybf), ZA + SB.PARTS["J1"]["at"][1]
    xp = L.sf_rx - BOARD[0] / 2 - 6.0                       # outer face of the plug
    runs = cable_runs(L)
    y, z = RX_GLAND
    xj = XW + TUBE[0] - TW - GLAND_M16["nut"][1] - 1.5       # jacket ends just inside the locknut
    zo = 49.0                                               # the cores cross above the image cone and under the ceiling
    out = [("tls2v3_rx_cores", "tls2v3_rx_gland", BUNDLE_D, "#c8a848", "cores 0.14 mm2, jacket end to plug (bundle envelope)",
            [((xj, y, z), None), ((xj - 7.0, y, zo), 5.0), ((xp - 9.0, y, zo), 5.0), ((xp - 9.0, yc, zc), 5.0), ((xp, yc, zc), None)]),
           ("tls2v3_rx_temp_cores", "tls2v3_rx_gland", BUNDLE_T, "#3a9a5a", "4 cores 0.14 mm2 to the temperature sensor (bundle envelope)",
            temp_run(L, xj, zo)),
           ("tls2v3_rx_cable", "tls2v3_rx_gland", CABLE_RX[1], "#2f6db3", CABLE_RX[0], [((xj, y, z), None)] + runs["rx"][1][1:])]
    y, z = TX_GLAND
    xj = -(XW + TUBE[0] - TW - GLAND_M12["nut"][1] - 1.5)
    yd = led_y(L)                                           # back of the diffuser
    ys = yd + spacer_len() - LED_STAR_T                     # front face of the star
    for k, sg in (("a", 1), ("b", -1)):
        zz = ZA + sg * 1.2
        out.append((f"tls2v3_tx_core_{k}", "tls2v3_tx_gland", CORE_D, "#b03030" if k == "a" else "#202020", "LED core, soldered to a star pad",
                    [((xj, y, z + sg * 1.2), None), ((xj + 8.0, ys - 2.5, zz), 3.0), ((L.sf_tx - 8.5, ys - 2.5, zz), 1.5),
                     ((L.sf_tx - 8.5, ys - 0.5, zz), None)]))
    out.append(("tls2v3_tx_cable", "tls2v3_tx_gland", CABLE_TX[1], "#d08a2e", CABLE_TX[0], [((xj, y, z), None)] + runs["tx"][1][1:]))
    return out


def temp_sensor(L):
    """Our TMP117 board (electronics/temp_board), thermally bonded flat to the side of the plate arm and the L2 bar, which are flush there
    (issue #140): it reads the metal that holds L2 and carries the sensor."""
    n, h, t = TEMP_BOARD
    x = L.sf_rx - 12.0
    P = Part("tls2v3_temp_sensor", kind="bought", color="#1f8a5b",
             material=f"own TMP117 board {n:g} x {h:g} x {TB.T:g} (electronics/temp_board), thermally conductive tape")
    P.box([x - t, TEMP_Y, ZP + TEMP_TOP - h], [x, TEMP_Y + n, ZP + TEMP_TOP])
    return P


def temp_run(L, xj, zo):
    """Path of its four cores: beside the board's cores over the image cone, down behind the sensor's rear plug."""
    n, h, t = TEMP_BOARD
    y, z = RX_GLAND
    y -= 3.5
    xs, xd, zs, yp = L.sf_rx - 12.0 - TB.T - BUNDLE_T / 2 - 0.05, L.sf_rx - 24.0, ZP + TEMP_TOP - h / 2, TEMP_Y + n
    return [((xj, y, z), None), ((xj - 7.0, y, zo), 5.0), ((xd, y, zo), 5.0), ((xd, y, zs), 5.0),
            ((xs, y - 6.0, zs), 3.0), ((xs, yp, zs), None)]


def led_y(L):
    """Back face of the diffuser (y)."""
    return L.y_srcA + K.TX_SHIFT + 0.06 + ANG60[1] + 2.0


def cable_cmds(L, zb, names=None):
    """Commands that make the cable bodies by SolidCraft cable routes; the glands become components so the
    routes can hang on them. names: the bodies present (routes whose gland is missing are left out)."""
    rs = [r for r in cable_routes(L) if names is None or r[1] in names]
    glands = sorted({r[1] for r in rs})
    if not glands:
        return []
    cm = [{"command": "component.from_bodies", "params": {"bodies": glands}}]
    for body, g, od, col, mat_, pts in rs:
        an = []
        for (x, y, z), rad in pts:
            a = {"occurrence": g, "point": [float(x), float(y + zb), float(z)]}
            if rad:
                a.update(radius=float(rad), round=True)
            an.append(a)
        cm += [{"command": "route.create", "params": {"name": body, "od": float(od), "anchors": an}},
               {"command": "route.body", "params": {"route": body, "body_name": body}},
               {"command": "appearance.assign", "params": {"bodies": [body], "color": col}}]
    return cm


def cable_names(L):
    return [r[0] for r in cable_routes(L)]


def caps(L, mod, s, kit):
    a, b, y0, y1 = ext(L, s)
    out = []
    rods = rod_xz(s)
    for k, (nm, ya, yb, yg0, yg1) in enumerate((("front", y0 - GASKET_T - CAP_T, y0 - GASKET_T, y0 - GASKET_T, y0),
                                                ("rear", y1 + GASKET_T, y1 + GASKET_T + CAP_T, y1, y1 + GASKET_T))):
        C = VPart(f"tls2v3_{mod}_cap_{nm}", kind="machined", color="#8e98a5",
                  material=AL_SHEET,
                  notes="80 x 80 x 4, " + ("4 x M3 tapped through for the tie rods (threadlocker): nothing stands proud of "
                                           "the front, the side toward the tool" if nm == "front" else
                                           f"4 holes for the tie rods with Ø{NUT_CB_D:g} x {NUT_CB_H:g} counterbores for thin nuts"))
        C.vxz(rect(a, b, ZB, ZB + TUBE[1]), ya, yb)
        C.cuts.append(2 * (b - a + TUBE[1]))
        for x, z in rods:
            if nm == "front":
                C.std_hole([x, ya - 0.01, z], [0, 1, 0], thread="M3", depth=CAP_T)
            else:                    # thin nut sunk in a counterbore: nothing stands proud of the rear face
                C.thru([x, ya - 1, z], [0, 1, 0], 3.4, CAP_T + 2)
                C.cyl([x, yb + 0.01, z], [0, -1, 0], NUT_CB_D, NUT_CB_H + 0.01, op="cut")
                C.sinks += 1
        G = Part(f"tls2v3_{mod}_gasket_{nm}", kind="bought", color="#1b1b1b",
                 material="EPDM sheet 1 mm, cut: 80 x 80 frame, 3 mm wide")
        G.prism([0, yg1, 0], [1, 0, 0], [0, 0, 1], rect(a, b, ZB, ZB + TUBE[1]), yg1 - yg0)
        G.prism([0, yg1 + 0.5, 0], [1, 0, 0], [0, 0, 1], rect(a + 3, b - 3, ZB + 3, ZB + TUBE[1] - 3), yg1 - yg0 + 1, op="cut")
        out += [C, G]
    return out


def rod_xz(s):
    a, b = sorted((s * XW, s * (XW + TUBE[0])))
    xi0, xi1 = a + TW + ROD_IN, b - TW - ROD_IN
    return [(xi0, ZF + ROD_IN), (xi1, ZF + ROD_IN), (xi0, ZT - ROD_IN), (xi1, ZT - ROD_IN)]


def rods(L, mod, s):
    a, b, y0, y1 = ext(L, s)
    ya, yb = y0 - GASKET_T - CAP_T, y1 + GASKET_T + CAP_T
    out = []
    for i, (x, z) in enumerate(rod_xz(s)):
        R = Part(f"tls2v3_{mod}_rod_{i}", kind="bought", color="#c0c4c8",
                 material="M3 A2 threaded rod, screwed into the front cap and cut flush with both cap faces, thin nut sunk at the rear")
        R.cyl([x, ya, z], [0, 1, 0], ROD_D, yb - ya)               # cut flush with both cap faces
        out.append(R)
        for j, yy in enumerate((yb - NUT_CB_H,)):
            N = Part(f"tls2v3_{mod}_nut_{i}{j}", kind="bought", color="#c0c4c8",
                     material="M3 thin hex nut A2 (ISO 4035 / DIN 439, m 1.8, s 5.5), in the rear-cap counterbore")
            N.cyl([x, yy, z], [0, 1, 0], 6.0, NUT_M)
            out.append(N)
    return out


def window(L, s, mod):
    a, b = sorted((s * XW, s * (XW + TUBE[0])))
    xout = a if s > 0 else b
    W = Part(f"tls2v3_window_{mod}", kind="bought", color="#cfe7f5", opacity=0.5,
             material=f"window {WIN[1]:g} x {WIN[0]:g} x 2 float glass, bonded on the outside of the tube wall "
                      "(neutral-cure silicone): no recess to hold coolant when the window faces up (#85)")
    x0, x1 = sorted((xout, xout - s * WIN[2]))
    W.box([x0, -WIN[0] / 2, ZA - WIN[1] / 2], [x1, WIN[0] / 2, ZA + WIN[1] / 2])
    return W


def angle(name, notes, leg, t, pts_leg_plane, z0, foot):
    """A piece of equal angle: the leg is a z-prism of `pts_leg_plane` (section in x-y) from z0
    up by `leg`; foot = x-y polygon at z0 .. z0 + t."""
    P = VPart(name, kind="machined", color="#4f7fb8", material=AL_ANGLE, notes=notes)
    P.vz(pts_leg_plane, z0, z0 + leg)
    P.vz(foot, z0, z0 + t)
    return P


def bent(name, notes, leg, t, x0, x1, yb, foot, grip):
    """A carrier laser-cut from sheet and bent once: the leg's back face is y = yb, the foot of length `foot` points to
    -y (foot > 0) and the light passes along y. grip: y of the middle of the two notches for a gripper. Inside radius BEND_R, outside BEND_R + t. The voxel log has it square."""
    P = VPart(name, kind="machined", color="#4f7fb8", material=AL_SHEET + " and bent", notes=notes)
    z0 = ZP
    sec = [(yb - foot, z0), (yb, z0), (yb, z0 + leg), (yb - t, z0 + leg), (yb - t, z0 + t), (yb - foot, z0 + t)]
    dfm.rprism(P, sec, [x0, 0, 0], [0, 1, 0], [0, 0, 1], x1 - x0, [0, BEND_R + t, 0, 0, BEND_R, 0])
    ro, ri = BEND_R + t, BEND_R                 # flat length: straight parts + neutral line of the bend (at half thickness: assumed)
    flat = (leg - ro) + (foot - ro) + math.pi / 2 * (ro + ri) / 2
    P.cuts.append(2 * (x1 - x0 + flat) + 4 * GRIP[1])        # outline with the two notches
    for a, b in ((x0 - 1, x0 + GRIP[1]), (x1 - GRIP[1], x1 + 1)):
        P.box([a, grip - GRIP[0] / 2, z0 - 1], [b, grip + GRIP[0] / 2, z0 + t + 1], op="cut")
    P.bends = 1
    P.vlog += [(np.asarray(rect(x0, x1, yb - t, yb)), z0, z0 + leg, "join"), (np.asarray(rect(x0, x1, yb - foot, yb)), z0, z0 + t, "join")]
    return P


def tap(plate, x, y):
    """M3 through the plate's base sheet, with a clearance hole in the slot sheet above it (both cut on the laser)."""
    plate.top.thru([x, y, ZP + 1], [0, 0, -1], 3.4, PT_TOP + 1.5)
    plate.std_hole([x, y, ZF + PT_BASE + 0.01], [0, 0, -1], thread="M3", depth=PT_BASE)


def mirror_mount(L, mod, kit, plate):
    """45 deg mirror on a 30 mm piece of 50 x 50 x 3 angle, 2.5 mm longer than the glass at each end for a gripper: mirror bonded to the leg (mirror bottom at the foot
    top, za - 28 = -4.5). The foot points away from the light, behind the mirror, so no screw head stands in the
    beam (issue #132); its corners are sawn off at the plate edge. Two pull screws in 4.5 mm holes (rotation about
    z, +-2.9 deg) and one push set screw behind them (tip)."""
    from shapely.geometry import Polygon, box as sbox
    F, n, d = T.mirror_frame(L, mod)
    hm, lm, tm = L.mir
    leg, t = MIR_ANGLE

    def q(sv, tv):
        return tuple(F + d * sv + n * tv)
    h = lm / 2 + MIR_GRIP
    legp = [q(h, -tm - t), q(-h, -tm - t), q(-h, -tm), q(h, -tm)]
    x0, y0, x1, y1 = Polygon(plate.vlog[0][0]).bounds
    foot = Polygon([q(h, -tm), q(-h, -tm), q(-h, MIR_FOOT), q(h, MIR_FOOT)]).intersection(sbox(x0 + 0.3, y0 + 0.3, x1 - 0.3, y1))
    P = angle(f"tls2v3_mirror_mount_{mod}", f"50 x 50 x 3 angle, {2 * h:g} wide, foot behind the mirror with two corners sawn off; 2 x 4.5 holes, "
              "1 x M3 tapped for the push set screw; mirror bonded to the leg, whose two sawn ends stand out as grip flats", leg, t, legp, ZP, list(foot.exterior.coords)[:-1])
    sg = 1.0 if mod == "rx" else -1.0
    pulls = [np.r_[q(4.0 * sg, MIR_PULL), ZP], np.r_[q(-6.0 * sg, MIR_PULL), ZP]]
    push = np.r_[q(-1.0 * sg, MIR_PUSH), ZP]
    for p in pulls:
        P.thru(p + [0, 0, -1], [0, 0, 1], 4.5, t + 2)
        tap(plate, p[0], p[1])
        kit.screw(p + [0, 0, t], [0, 0, -1], "M3", 8)
    P.std_hole(push + [0, 0, t + 0.01], [0, 0, -1], thread="M3", depth=t + 0.5)
    kit.setscrew(push + [0, 0, t], [0, 0, -1], "M3", 3)
    return P


def plate_part(L, mod, s, kit, outline, slots, screws, bolts):
    """Base sheet (returned) with the threads; its slot sheet is .top. Both are laser parts, bonded face to face (issue #173)."""
    P = VPart(f"tls2v3_{mod}_plate", kind="machined", color="#6f7b8a", material=AL_SHEET,
              notes=f"{PT_BASE:g} mm sheet, laser cut, holes tapped through; 4 x M3 from below through the tube floor, 2 x M5 from the bracket")
    Q = VPart(f"tls2v3_{mod}_plate_top", kind="machined", color="#8c97a6", material=AL_SHEET,
              notes=f"{PT_TOP:g} mm sheet, laser cut: lens slots and clearance holes; bonded on the base sheet, set by the carrier screws")
    P.vz(outline, ZF, ZF + PT_BASE)
    Q.vz(outline, ZF + PT_BASE, ZP)
    P.top = Q
    for p in (P, Q):
        p.cuts.append(sum(math.dist(outline[i - 1], outline[i]) for i in range(len(outline))))
    for x0, x1, y0, y1 in slots:                # through: the lens stands on the base sheet
        Q.box([x0, y0, SLOT - 0.5], [x1, y1, ZP + 1], op="cut")
        Q.cuts.append(2 * (x1 - x0 + y1 - y0))
    for x, y in screws:
        P.std_hole([x, y, ZF - 0.01], [0, 0, 1], thread="M3", depth=PT_BASE)
        kit.screw([x, y, ZB], [0, 0, 1], "M3", 6)
    for x, y in bolts:
        P.std_hole([x, y, ZF - 0.01], [0, 0, 1], thread="M5", depth=PT_BASE)
        kit.screw([x, y, ZB - 12.0], [0, 0, 1], "M5", 20, washer="washer")
    return P


def tube_holes(Tb, screws, bolts):
    for x, y in screws:
        Tb.thru([x, y, ZB - 1], [0, 0, 1], 3.4, TW + 2)
    for x, y in bolts:
        Tb.thru([x, y, ZB - 1], [0, 0, 1], 5.5, TW + 2)


# ------------------------------------------------------------------ optics (bought)
def optics(L):
    import copy
    H = T.modules(layout())          # own layout: tls2v2.modules sets kits and bolts on it
    keep = ("L1_", "L2_", "mirror_rx", "mirror_tx", "col_a", "col_b", "slit_foil")
    out = []
    for n, P, M, g in H:
        if not any(k in n for k in keep) or "backer" in n:
            continue
        P = copy.deepcopy(P)
        P.name = n.replace("tls2v2", "tls2v3")
        M = np.array(M, float).copy()
        if "col_" in n:
            M[0, 3] -= K.TX_SHIFT
        if "slit_foil" in n:
            M[1, 3] += K.TX_SHIFT
            P.box([-500, -500, -200], [500, 500, ZP + ANG60[1] + BEND_R + 0.3], op="cut")     # ends above the carrier's bend (issue #173)
        if "L1_" in n or "col_" in n:          # strips cut to CROP along the field (lens frame z = 0 at za)
            P.box([-500, -500, CROP / 2], [500, 500, 200], op="cut")
            P.box([-500, -500, -200], [500, 500, -CROP / 2], op="cut")
            P.material += f", cut to {CROP:g} mm along the field"
        out.append((P.name, P, M))
    return out


# ------------------------------------------------------------------ modules
def cable_y(ybf):
    """y of the receiver cable and its gland: the middle of the board's plug."""
    return ybf - 2.05


def sensor_board(sf, yg, ybf, y1):
    """The TCD1304 board of electronics/sensor_board as fit bodies: board, CCD in its sockets, parts of
    both kinds of height that matter, plug and cable. Board x, z -> head x, z; parts face the lens (-y)."""
    def box(P, x0, x1, z0, z1, h0, h1):            # h: height above the board front
        P.box([sf + x0, ybf - h1, ZA + z0], [sf + x1, ybf - h0, ZA + z1])
    N = "tls2v3_sensor_board"
    bd = Part(N, kind="bought", color="#26282b", material=f"own TCD1304 board {BOARD[0]:g} x {BOARD[1]:g} x "
              f"{BOARD[2]:g}, black mask (electronics/sensor_board)")
    bd.box([sf - BOARD[0] / 2, ybf, ZA - BOARD[1] / 2], [sf + BOARD[0] / 2, ybf + BOARD[2], ZA + BOARD[1] / 2])
    w, h, t = SB.CCD_PKG
    out = [bd]
    for sg, nm in ((-1, "l"), (1, "r")):            # turned-pin strips; one bar for the 11 solder tails each
        S = Part(f"{N}_socket_{nm}", kind="bought", color="#111111", material="11-way 2.54 mm turned-pin strip")
        x = sg * SB.CCD_ROW / 2
        box(S, x - SB.SOCKET_W / 2, x + SB.SOCKET_W / 2, -13.97, 13.97, 0.0, SB.SOCKET_H)
        tl = Part(f"{N}_tails_{nm}", kind="bought", color="#c8a848", material="solder tails (envelope)")
        tl.box([sf + x - 0.8, ybf + BOARD[2], ZA - 13.5], [sf + x + 0.8, ybf + BOARD[2] + SB.TAIL, ZA + 13.5])
        out += [S, tl]
    C = Part(f"{N}_ccd", kind="bought", color="#7d8a94", material="Toshiba TCD1304DG, WDIP22 (datasheet page 13)")
    box(C, -w / 2, w / 2, -h / 2, h / 2, SB.SOCKET_H, SB.SOCKET_H + t)
    out.append(C)
    # x half, z half, height of the parts that stand up (KiCad footprints; heights: maker data, unverified)
    for ref, (dx, dz, hh, col) in {"U2": (2.2, 2.5, 1.2, "#222222"), "U3": (0.8, 1.45, 1.45, "#222222"),
                                   "U4": (2.45, 1.95, 1.75, "#222222"), "RV1": (2.4, 1.75, 3.7, "#2a5bd0"),
                                   "J1": (2.05, 7.0, 4.25, "#e8e4d8")}.items():
        x, z, _ = SB.PARTS[ref]["at"]
        if ref == "J1":
            x = -SB.BOARD_W / 2 + dx
        P = Part(f"{N}_{ref}", kind="bought", color=col, material=SB.PARTS[ref]["part"])
        box(P, x - dx, x + dx, z - dz, z + dz, 0.0, hh)
        out.append(P)
    zc = SB.PARTS["J1"]["at"][1]
    pl = Part(f"{N}_plug", kind="bought", color="#d8d4c8", material="JST GHR-08V-S (6 mm outside the header: assumed)")
    box(pl, -SB.BOARD_W / 2 - 6.0, -SB.BOARD_W / 2, zc - 6.0, zc + 6.0, 0.3, 3.8)
    out.append(pl)
    return out


def receiver(L):
    s, mod = 1, "rx"
    kit = T.Kit(mod)
    a, b, y0, y1 = ext(L, s)
    sf, ys = L.sf_rx, L.y_stop
    xl, xr = a + TW + ROD_IN + ROD_D / 2 + 0.5, b - TW - ROD_IN - ROD_D / 2 - 0.5     # plate clear of the rods
    arm = (sf - 12.0, min(sf + 12.0, xr))
    outline = [(xl, y0 + 0.5), (xr, y0 + 0.5), (xr, y1 - 0.5), (arm[0], y1 - 0.5), (arm[0], YFULL), (xl, YFULL)]
    slots = []
    for el in L.L1:
        x0, x1 = T.box_x(el, L.pc)
        slots.append((x0 - 0.1, x1 + 0.1, -L.w75 / 2 - 0.2, L.w75 / 2 + 0.2))
    screws = [(84.0, 15.0), (119.0, -12.5), (sf + 3.0, 70.0), (sf, 132.0)]
    bolts = [(88.0, 40.0), (88.0, 52.0)]       # v2.7 flange x 78..128, y 34..58; the post sits under x 98..128
    PL = None
    parts = []
    # L2 bar
    l2 = [(e[0] - sf, e[1], e[2] - sf, e[3]) for e in L.L2]
    ya2, yb2 = min(T.box_x(e, L.pc)[0] for e in l2) - 8.0, max(T.box_x(e, L.pc)[1] for e in l2) + 8.0
    PL = plate_part(L, mod, s, kit, outline, slots, screws, bolts)
    bar = VPart("tls2v3_L2_bar", kind="machined", color="#4f7fb8", material="aluminium flat bar 24 x 12, EN AW-6060",
                notes=f"sawn {yb2 - ya2:.0f} long, two 1 mm lens slots, 2 x M3 counterbored")
    zl2 = ZA - L.D40 / 2 - L.pc
    bar.vbox([sf - 12.0, ya2, ZP], [sf + 12.0, yb2, ZP + 12.0])
    for el in l2:
        x0, x1 = T.box_x(el, L.pc)
        bar.box([sf - L.w40 / 2 - 0.2, x0 - 0.1, zl2], [sf + L.w40 / 2 + 0.2, x1 + 0.1, ZP + 13.0], op="cut")
        bar.vlog.append((np.asarray(rect(sf - L.w40 / 2 - 0.2, sf + L.w40 / 2 + 0.2, x0 - 0.1, x1 + 0.1)), zl2, ZP + 13.0, "cut"))
    dfm.dogbones(bar, [(sf, (T.box_x(e, L.pc)[0] + T.box_x(e, L.pc)[1]) / 2, zl2) for e in l2], RELIEF_D)
    for yy in (ya2 + 4.0, yb2 - 4.0):
        bar.thru([sf, yy, ZP - 1], [0, 0, 1], 3.4, 14.0)
        bar.cyl([sf, yy, ZP + 12.01], [0, 0, -1], 6.5, 5.21, op="cut")       # heads sunk below the light, 3.2 mm of thread in the base
        tap(PL, sf, yy)
        kit.screw([sf, yy, ZP + 6.8], [0, 0, -1], "M3", 12)
    # stop carrier: 28 mm wide, foot forward (-y), slotted across (X) and along the beam (y)
    leg, t = ANG50
    yl1 = ys - 0.06
    stop = bent("tls2v3_stop_carrier", f"4 mm sheet, laser cut and bent: 28 wide, leg 50, foot 30; beam window {STOP_WIN[0]:g} x {STOP_WIN[1]:g}; "
                 f"foot slots +-{L.tr['stop_beam']:g} along the beam, +-{L.tr['stop_foot_x']:g} X; foil 2 x M3 + large washers (+-{L.tr['stop_xz']:g} X/Z)",
                 leg, t, sf - 14, sf + 14, yl1, 30.0, grip=yl1 - STOP_SCREW)
    dfm.rprism_y(stop, rect(sf - STOP_WIN[0] / 2, sf + STOP_WIN[0] / 2, ZA - STOP_WIN[1] / 2, ZA + STOP_WIN[1] / 2), yl1 - t - 1, yl1 + 1, [2.0] * 4, op="cut")
    stop.cuts.append(2 * sum(STOP_WIN))
    for x in (sf - 7.0, sf + 7.0):
        yy = yl1 - STOP_SCREW
        fx, fy = L.tr["stop_foot_x"], L.tr["stop_beam"]
        slot_z(stop, x - 1.7 - fx, x + 1.7 + fx, yy - 1.7 - fy, yy + 1.7 + fy, ZP - 1, ZP + t + 1, r=1.5)     # r: both ways to the end at once
        tap(PL, x, yy)
        kit.screw([x, yy, ZP + t], [0, 0, -1], "M3", 10, washer="washer_large_gost")
    foil = Part("tls2v3_stop_foil", kind="bought", color="#b8bcc2",
                material="0.12 mm stainless stencil 26 x 40, 0.6 mm square stop, 2 x 6 mm holes")
    foil.box([sf - 13, ys - 0.06, ZA - 21.5], [sf + 13, ys + 0.06, ZA + 18.5])
    foil.box([sf - 0.3, ys - 1, ZA - 0.3], [sf + 0.3, ys + 1, ZA + 0.3], op="cut")
    for x in (sf - 8.5, sf + 8.5):
        foil.thru([x, ys - 1, ZA - 15.5], [0, 1, 0], 6.0, 2.0)
        stop.std_hole([x, yl1 + 0.01, ZA - 15.5], [0, -1, 0], thread="M3", depth=t)
        kit.screw([x, ys + 0.06, ZA - 15.5], [0, -1, 0], "M3", 6, washer="washer_large_gost")
    # sensor carrier: 28 mm wide, foot forward, slotted for focus and X
    leg, t = ANG60
    yg = L.y_pix - PIX_DEPTH
    ybf = yg + CCD_FRONT
    yu = ybf + BOARD[2] + STANDOFF
    sc = bent("tls2v3_sensor_carrier", f"4 mm sheet, laser cut and bent: 28 wide, leg 60, foot {SC_FOOT:g}; foot slots: focus "
              f"+-{L.tr['sensor_focus']:g}, X +-{L.tr['sensor_x']:g}; 4 x M2.5 tapped through", leg, t, sf - 14, sf + 14, yu + t, SC_FOOT,
              grip=yu + t - 15.0)
    bparts = sensor_board(sf, yg, ybf, y1)
    bd = bparts[0]
    for i, (dx, dz) in enumerate(SB.HOLES):
        so = Part(f"tls2v3_sensor_board_spacer_{i}", kind="bought", color="#c0c4c8", material=f"plain spacer 5 x 2.7 x {STANDOFF:g}, aluminium")
        so.cyl([sf + dx, yu, ZA + dz], [0, -1, 0], 5.0, STANDOFF)
        so.thru([sf + dx, yu + 1, ZA + dz], [0, -1, 0], 2.7, STANDOFF + 2)
        bparts.append(so)
        sc.std_hole([sf + dx, yu - 0.01, ZA + dz], [0, 1, 0], thread="M2.5", depth=t)
        r_ = 0.48 * SB.HOLE_D
        dfm.rprism_y(bd, rect(sf + dx - SB.HOLE_D / 2, sf + dx + SB.HOLE_D / 2, ZA + dz - (SB.HOLE_D + SB.HOLE_SLOT) / 2,
                              ZA + dz + (SB.HOLE_D + SB.HOLE_SLOT) / 2), ybf - 1, ybf + BOARD[2] + 1, [r_] * 4, op="cut")
        kit.screw([sf + dx, ybf, ZA + dz], [0, 1, 0], "M2.5", 8)
    for x in (sf - 7.0, sf + 7.0):
        yy = yu + t - 15.0
        fx, fy = L.tr["sensor_x"], L.tr["sensor_focus"]
        slot_z(sc, x - 1.7 - fx, x + 1.7 + fx, yy - 1.7 - fy, yy + 1.7 + fy, ZP - 1, ZP + t + 1)
        tap(PL, x, yy)
        kit.screw([x, yy, ZP + t], [0, 0, -1], "M3", 10, washer="washer_large_gost")
    mm = mirror_mount(L, mod, kit, PL)
    Tb = tube_part(L, mod, s, kit)
    tube_holes(Tb, screws, bolts)
    Tb.thru([b + 1, *RX_GLAND], [-1, 0, 0], GLAND_M16["hole"], TW + 2)
    cp = caps(L, mod, s, kit)
    parts += [(Tb, "mech"), (PL, "mech"), (PL.top, "mech"), (bar, "mech"), (stop, "mech"), (sc, "mech"), (mm, "mech")]
    parts += [(p, "mech") for p in cp] + [(p, "fast") for p in rods(L, mod, s)]
    parts += [(window(L, s, mod), "optics"), (foil, "optics"), (temp_sensor(L), "optics")] + [(p, "optics") for p in bparts]
    parts.append((gland("tls2v3_rx_gland", GLAND_M16, 1, RX_GLAND, CABLE_RX[1]), "optics"))
    L.rx_bolts = bolts
    return parts, kit


def illuminator(L):
    s, mod = -1, "tx"
    kit = T.Kit(mod)
    a, b, y0, y1 = ext(L, s)
    xt = L.sf_tx
    ya = L.y_srcA + K.TX_SHIFT
    xl, xr = a + TW + ROD_IN + ROD_D / 2 + 0.5, b - TW - ROD_IN - ROD_D / 2 - 0.5
    arm = (xt - 21.5, xt + 21.5)
    outline = [(xl, y0 + 0.5), (xr, y0 + 0.5), (xr, YFULL), (arm[1], YFULL), (arm[1], y1 - 0.5), (arm[0], y1 - 0.5),
               (arm[0], YFULL), (xl, YFULL)]
    slots = []
    for el in L.COL:
        x0, x1 = T.box_x(el, L.pc)
        slots.append((x0 - K.TX_SHIFT - 0.1, x1 - K.TX_SHIFT + 0.1, -L.w75 / 2 - 0.2, L.w75 / 2 + 0.2))
    screws = [(-84.0, 15.0), (-128.0, -10.0), (xt - 12.0, 64.0), (xt + 12.0, 100.0)]
    bolts = [(-84.0, 40.0), (-84.0, 52.0)]     # flange x -118..-60, post under -118..-98
    PL = plate_part(L, mod, s, kit, outline, slots, screws, bolts)
    # the light passes 0.3 mm below the plate top here: open the thin rib between the two lens slots (issue #167)
    rib = sorted(slots)
    PL.top.box([rib[0][1] - 0.05, -3.0, SLOT - 0.5], [rib[1][0] + 0.05, 3.0, ZP + 1], op="cut")
    leg, t = ANG60
    yl0 = ya + 0.06
    sl = bent("tls2v3_slit_carrier", f"4 mm sheet, laser cut and bent: 41 wide, leg 60, foot 30; 22 mm aperture; foot slots "
               f"focus +-{L.tr['source_focus']:g}; diffuser, LED spacer and heatsink bonded behind the aperture",
               leg, t, xt - 20.5, xt + 20.5, yl0 + t, 30.0, grip=yl0 + t - 15.0)
    sl.thru([xt, yl0 - 1, ZA], [0, 1, 0], 22.0, t + 2)
    for x in (xt - 13.0, xt + 13.0):        # slit foil screws as v2.7 (+-1.5 X/Z in 6 mm holes)
        sl.std_hole([x, yl0 - 0.01, ZA + T.FOIL_SCREW_Z], [0, 1, 0], thread="M3", depth=t)
        kit.screw([x, ya - 0.06, ZA + T.FOIL_SCREW_Z], [0, 1, 0], "M3", 5, washer="washer_large_gost")    # 5: ends flush in front of the diffuser
    for x in (xt - 12.0, xt + 12.0):
        yy = yl0 + t - 15.0
        fy = L.tr["source_focus"]
        slot_z(sl, x - 1.7, x + 1.7, yy - 1.7 - fy, yy + 1.7 + fy, ZP - 1, ZP + t + 1)
        tap(PL, x, yy)
        kit.screw([x, yy, ZP + t], [0, 0, -1], "M3", 10, washer="washer_large_gost")
    yb = yl0 + t
    w, tw = SPACER
    df = Part("tls2v3_diffuser", kind="bought", color="#f4f4f4", opacity=0.6, material=f"opal diffuser {w:g} x {w:g} x 2")
    df.box([xt - w / 2, yb, ZA - w / 2], [xt + w / 2, yb + 2.0, ZA + w / 2])
    # LED spacer (#127): keeps the chip LED_GAP off the diffuser and leaves room for the solder joints and wires
    yd, h = yb + 2.0, spacer_len()
    sp = VPart("tls2v3_led_spacer", kind="machined", color="#4f7fb8", material="aluminium square tube 40 x 40 x 2, EN AW-6060",
               notes=f"sawn {h:g} long, one 6 x 5 notch for the LED wires; bonded between diffuser and heatsink")
    sp.vxz(rect(xt - w / 2, xt + w / 2, ZA - w / 2, ZA + w / 2), yd, yd + h)
    sp.vxz(rect(xt - w / 2 + tw, xt + w / 2 - tw, ZA - w / 2 + tw, ZA + w / 2 - tw), yd - 1, yd + h + 1, op="cut")
    sp.box([xt - w / 2 - 1, yd - 1, ZA - 3], [xt - w / 2 + tw + 1, yd + 5.0, ZA + 3], op="cut")
    led = Part("tls2v3_led_heatsink", kind="bought", color="#555b63",
               material="LED on 20 mm star + 40 x 40 x 20 heatsink, bonded (thermal adhesive) behind the spacer")
    led.box([xt - 20, yd + h, ZA - 20], [xt + 20, yd + h + 20.0, ZA + 20])
    led.cyl([xt, yd + h + 0.01, ZA], [0, -1, 0], 20.0, LED_STAR_T + 0.01)
    led.cyl([xt, yd + h - LED_STAR_T + 0.01, ZA], [0, -1, 0], 3.4, LED_DIE_H + 0.01)
    mm = mirror_mount(L, mod, kit, PL)
    Tb = tube_part(L, mod, s, kit)
    tube_holes(Tb, screws, bolts)
    Tb.thru([a - 1, *TX_GLAND], [1, 0, 0], GLAND_M12["hole"], TW + 2)
    cp = caps(L, mod, s, kit)
    parts = [(Tb, "mech"), (PL, "mech"), (PL.top, "mech"), (sl, "mech"), (mm, "mech")]
    parts += [(p, "mech") for p in cp] + [(p, "fast") for p in rods(L, mod, s)]
    parts += [(window(L, s, mod), "optics"), (df, "optics"), (led, "optics"), (sp, "mech"),
              (gland("tls2v3_tx_gland", GLAND_M12, -1, TX_GLAND, CABLE_TX[1]), "optics")]
    L.tx_bolts = bolts
    return parts, kit


def brackets(L, zb):
    out = []
    for s_, nm, bolts in ((1, "pos", L.rx_bolts), (-1, "neg", L.tx_bolts)):
        P = Part(f"tls2v3_bracket_{nm}", kind="machined", color="#5b6470", material="aluminium 6082, milled from one block",
                 notes="v2.7 ModuLathe saddle bracket, flange top at the tube underside (z -16.5)")
        for sh in T.bracket_shapes(L, s_):
            if sh[0] == "box":
                P.box([sh[1][0], sh[1][1] + zb, sh[1][2]], [sh[2][0], sh[2][1] + zb, sh[2][2]])
            else:
                k, pts, y0, y1 = sh
                P.prism([0.0, y1 + zb, 0.0], [1, 0, 0], [0, 0, 1], pts, y1 - y0, op="cut" if k == "xzcut" else "join")
        for x, y in bolts:
            P.std_hole([x, y + zb, ZB - 12.0], [0, 0, 1], clearance="M5", depth=12.0)
        out.append(P)
    return out


def head(L):
    rx, krx = receiver(L)
    tx, ktx = illuminator(L)
    L.kits = {"rx": krx, "tx": ktx}
    return rx + tx


# ------------------------------------------------------------------ analysis (voxel FE, pour test)
def module_of(name):
    return "rx" if ("_rx" in name or name in ("tls2v3_L2_bar", "tls2v3_stop_carrier", "tls2v3_sensor_carrier",
                                              "tls2v3_stop_foil", "tls2v3_temp_sensor") or name.startswith("tls2v3_sensor_board")) else "tx"


def concept(parts):
    C = K.Concept("v3", "TLS-2 v3, 80 x 80 x 2 tubes")
    for P, g in parts:
        if isinstance(P, VPart):
            mod = "rx" if ("_rx_" in P.name or P.name.endswith("_rx") or P.name in
                           ("tls2v3_L2_bar", "tls2v3_stop_carrier", "tls2v3_sensor_carrier")) else "tx"
            C.log[f"{mod}_{P.name}"] = list(P.vlog)
    # bracket flange top 0.6 mm into the tube floor in the voxel model: the bolted joint is taken as
    # bonded (assumption) and voxel centres must not sit on the contact face
    C.zbot = {"rx": ZB + 0.6, "tx": ZB + 0.6}
    return C


def stop_travel(L, parts, opt, beams, zb):
    """The stop carrier with its foil at the four corners of its foot slots, against the receiver's other parts, its own
    foot screws (which stay in the plate) and the light (issue #242). Screws are plain cylinders: head 5.5 x 3, washer 9 x 0.8."""
    moved = ("tls2v3_stop_carrier", "tls2v3_stop_foil")
    fx, fy = L.tr["stop_foot_x"], L.tr["stop_beam"]
    W = lambda M: t1.world(M, zb)
    cm, fixed = [], []

    def put(P, n, M=None):
        cm.extend(emit(P, n, W(mat() if M is None else M)))

    def screw(n, p, u, length):
        """p: washer face on the part, u: unit vector towards the head."""
        p, u = np.asarray(p, float), np.asarray(u, float)
        S = Part(n, kind="bought", color="#c0c4c8", material="M3 screw with a 9 mm washer")
        S.cyl(list(p), list(u), 9.0, 0.8)
        S.cyl(list(p + 0.79 * u), list(u), 5.5, 3.0)
        S.cyl(list(p + 0.01 * u), list(-u), 3.0, length - 0.8)
        return S
    for P, g in parts:
        if module_of(P.name) == "rx" and P.name not in moved:
            put(P, P.name)
            fixed.append(P.name)
    for n, P, M in opt:
        if any(k in n for k in ("L1_", "L2_", "mirror_rx")):
            put(P, n, M)
            fixed.append(n)
    for P in beams:
        put(P, P.name)
        fixed.append(P.name)
    foot, foil = [], []
    for it in L.kits["rx"].items:
        if it["family"] == "washer_large_gost" and abs(it["point"][1] - (L.y_stop - 0.06 - STOP_SCREW)) < 0.01:
            foot.append(it["point"])
        if it["family"] == "washer_large_gost" and abs(it["point"][1] - (L.y_stop + 0.06)) < 0.01:
            foil.append(it["point"])
    assert len(foot) == len(foil) == 2
    for i, p in enumerate(foot):
        fixed.append(f"stop_foot_screw_{i}")
        put(screw(fixed[-1], p, [0, 0, 1], 6.0), fixed[-1])       # down to the plate's tapped sheet only
    q, poses = [], [(sx * fx, sy * fy) for sx in (-1, 1) for sy in (-1, 1)]
    for k, (dx, dy) in enumerate(poses):
        names = []
        M = mat()
        M[0, 3], M[1, 3] = dx, dy
        for P, g in parts:
            if P.name in moved:
                names.append(f"{P.name}_pose{k}")
                put(P, names[-1], M)
        for i, p in enumerate(foil):
            names.append(f"stop_foil_screw_{i}_pose{k}")
            put(screw(names[-1], p, [0, 1, 0], 6.0), names[-1], M)
        q += [{"command": "inspect.interference", "params": {"bodies": names, "against": fixed}},
              {"command": "inspect.clearance", "params": {"bodies": names, "against": [n for n in fixed if "mirror" in n or "L2_" in n],
                                                          "clearance": 25.0}}]
    res = sclib.run_script(cm + q, os.path.join(TMP, "tls2v3_stop_travel.json"), results=True)
    if not isinstance(res, list):
        raise SystemExit(json.dumps(res)[:3000])
    res, hits, near = res[-len(q):], [], []
    for (dx, dy), a, c in zip(poses, res[::2], res[1::2]):
        if "interferences" not in a:
            raise SystemExit("stop travel: no overlap result was read, so nothing was checked")
        light = [x for x in a["interferences"] if "beam_" in x["a"] + x["b"] and "stop_foil" in x["a"] + x["b"]]
        if not light:
            raise SystemExit("stop travel: the light does not even meet the foil, so nothing was checked")
        hits += [dict(x_mm=dx, beam_mm=dy, a=x["a"], b=x["b"], volume_mm3=round(x["volume_mm3"], 2)) for x in a["interferences"]
                 if x not in light and x["volume_mm3"] >= 0.5]
        near += [dict(x_mm=dx, beam_mm=dy, a=x.get("a"), b=x.get("b"), mm=round(x["distance_mm"], 2))
                 for x in c["near"]]
    return dict(x_mm=fx, beam_mm=fy, poses=len(poses), overlaps=hits, nearest=min(near, key=lambda x: x["mm"], default=None))


def run(render=True, fe=True):
    L = layout()
    zb = V(L.p["beam_plane_rest_z_mm"])
    zs = V(L.q["chuck_scan_z_mm"])
    sweep = sorted([float(z) for z in V(L.q["ring_scan_z_mm"])] + [zs] + [float(z) for z in range(0, int(V(L.q["sweep_z_max_mm"])) + 1, 40)])
    parts = head(L)
    opt = optics(L)
    B = T.beams(L, K.TX_SHIFT)
    br = brackets(L, zb)
    LT = [x for x in t1.lathe(L, plate=V(L.q["ref_plate_mm"])) if x[0] != "lathe_chuck125"]
    W = lambda M: t1.world(M, zb)
    cmds, solids, made = [], [], []
    for P, g in parts:
        cmds += emit(P, P.name, W(mat()))
        solids.append(P.name)
        if P.kind == "machined":
            made.append(P.name)
    for n, P, M in opt:
        cmds += emit(P, n, W(M))
        solids.append(n)
    for P in br:
        cmds += emit(P, P.name)
        solids.append(P.name)
        made.append(P.name)
    lat_rest, lat_sweep = [], []
    for n, P, g in LT:
        cmds += emit(P, n)
        lat_rest.append(n)
        if g == "cross_slide_x":
            for k, dx in (("m100", -100.0), ("p100", 100.0)):
                cmds += emit(P, f"{n}_x{k}", t1.shift(0, dx))
                lat_rest.append(f"{n}_x{k}")
    for zp in sweep:
        for n, P, g in LT:
            if g in ("static", "spindle", "work", "tailstock"):
                nm = f"{n}_Z{zp:+.0f}"
                cmds += emit(P, nm, t1.shift(zb - zp))
                lat_sweep.append(nm)
    q = [("head_vs_lathe_rest", {"command": "inspect.interference", "params": {"bodies": solids, "against": lat_rest}}),
         ("head_vs_lathe_sweep", {"command": "inspect.interference", "params": {"bodies": solids, "against": lat_sweep}}),
         ("clearance_sweep", {"command": "inspect.clearance", "params": {"bodies": solids, "against": lat_sweep, "clearance": 15.0}}),
         ("measure", {"command": "inspect.measure", "params": {"bodies": solids}})]
    cmds += [c for _, c in q]
    fit = []
    for P, g in parts:
        fit += emit(P, P.name, W(mat()))
    for n, P, M in opt:
        fit += emit(P, n, W(M))
    for P in br:
        fit += emit(P, P.name)
    fit += T.fastener_cmds(L.kits.values(), zb)
    fit += cable_cmds(L, zb)
    qa = [("solid_vs_solid", {"command": "inspect.interference", "params": {}}),
          ("fasteners", {"command": "inspect.fastener_rationalize", "params": {}})]
    for P, g in parts:
        if P.kind == "machined" and ("plate" in P.name or "tube" in P.name or "carrier" in P.name or "mount" in P.name or "bar" in P.name):
            qa.append((f"mach:{P.name}", {"command": "inspect.machinability",
                                         "params": {"bodies": [P.name], "machine": "3plus2", "tool_diameters_mm": T.TOOLS}}))
    iqa = len(fit)
    fit += [c for _, c in qa]
    # the light against everything in the head: parts, fasteners and cables (issue #132)
    beam = fit[:iqa] + [c for P in B for c in emit(P, P.name, W(mat()))] + [{"command": "inspect.interference", "params": {}}]
    # one STL per body of each module for the pour test on the real solids (#85); the SolidCraft
    # fasteners are left out (their bodies are not named; heads sit under the tubes or inside)
    mods = {"rx": [], "tx": []}
    for P, g in parts:
        mods["rx" if module_of(P.name) == "rx" else "tx"].append(P.name)
    for n, P, M in opt:
        mods["rx" if any(k in n for k in ("L1_", "L2_", "mirror_rx")) else "tx"].append(n)
    for m, names in mods.items():
        fit += meshpour.export_cmds(names, os.path.join(TMP, "v3_stl", m))
    # the cable fills the bore of its gland: a short stub stands for it in the pour test
    for m, s_, (y, z), d, g in (("rx", 1, RX_GLAND, CABLE_RX[1], GLAND_M16), ("tx", -1, TX_GLAND, CABLE_TX[1], GLAND_M12)):
        meshpour.write_x_cylinder(os.path.join(TMP, "v3_stl", m, "cable_stub.stl"), s_ * (XW + TUBE[0] - 5.0),
                                  s_ * (XW + TUBE[0] + g["length"] - g["thread"] + 3.0), y + zb, z, d + 0.3)
    fit.append({"command": "file.export", "params": {"format": "step", "path": os.path.join(CAD, "step", "tls2v3_head.step")}})
    os.makedirs(TMP, exist_ok=True)
    sc = os.path.join(CAD, "sc", "tls2v3_head.sc")
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(4) as ex:
        fa = ex.submit(sclib.run_script, fit, os.path.join(TMP, "tls2v3_fit.json"), save=sc, results=True)
        fb = ex.submit(sclib.run_script, cmds, os.path.join(TMP, "tls2v3.json"), results=True)
        fc = ex.submit(sclib.run_script, beam, os.path.join(TMP, "tls2v3_beam.json"), results=True)
        ft = ex.submit(stop_travel, L, parts, opt, B, zb).result()
        resa, res, resb = fa.result(), fb.result(), fc.result()
    for r_ in (resa, res, resb):
        if not isinstance(r_, list):
            raise SystemExit(json.dumps(r_)[:3000])
    if os.path.exists(sc + ".bak"):
        os.remove(sc + ".bak")
    R = {k: r for (k, _), r in zip(q, res[-len(q):])}
    R.update({k: r for (k, _), r in zip(qa, resa[iqa:iqa + len(qa)])})
    R["beam_vs_head"] = resb[-1]
    if "interferences" not in R["solid_vs_solid"] or "interferences" not in R["beam_vs_head"]:
        raise SystemExit("fit check: no overlap result was read, so nothing was checked")
    rep = report(L, R, parts, opt, br, made, zb, sweep)
    rep["stop_travel"] = ft
    C = concept(parts)
    for mod in ("rx", "tx"):
        rep[f"pour_{mod}"] = K.pour(C, L, mod)
        d = os.path.join(TMP, "v3_stl", mod)
        res, occ, lo = meshpour.pour([os.path.join(d, f) for f in sorted(os.listdir(d))], h=0.5,
                                     angles=(-60.0, -45.0, -30.0, 0.0, 30.0, 45.0, 60.0))
        rep[f"pour_mesh_{mod}"] = res
        np.savez_compressed(os.path.join(TMP, f"v3_pour_{mod}.npz"), occ=occ, lo=lo)
    rep["envelope"] = K.envelope(C, L)
    rep["cables"] = cable_envelope(L)
    rep["envelope_folded_back"] = K.envelope(C, L, flip=True)
    rep["cartridge_folded_back"] = K.cartridge_sweep(C, L, flip=True)
    old = os.path.join(CAD, "reports", "tls2v3.json")
    if not fe and os.path.exists(old):           # keep the last FE result (each run ~8 min, ~8 GB)
        with open(old) as f:
            prev = json.load(f)
        if "fe" in prev:
            # flagged in the report when a receiver part changed since that run (issue #139)
            rep["fe"] = {k: v for k, v in prev["fe"].items() if k != "carried_over"}
            rx = lambda q: {n: v for n, v in q.get("volumes_cm3", {}).items() if module_of(n) == "rx"}
            if prev["fe"].get("carried_over") or rx(prev) != rx(rep):
                rep["fe"]["carried_over"] = True
    if fe:
        r, fields = K.fe(C, L)
        rep["fe"] = r
        np.savez_compressed(os.path.join(TMP, "tls2v3_fe.npz"), **fields)
    with open(os.path.join(CAD, "reports", "tls2v3.json"), "w") as f:
        json.dump(rep, f, indent=1)
    if render:
        renders(L, parts, opt, B, br, LT, zb, zs, sweep)
    return rep


# ------------------------------------------------------------------ report
def report(L, R, parts, opt, br, made, zb, sweep):
    rep = dict(note="fit check of modelled geometry (SolidCraft exact booleans); overlaps < 1 mm3 = face contact")
    ss = R["solid_vs_solid"]

    def lab(x, k):
        part = x.get(k + "_part") or {}
        return part.get("component") or x[k]
    rep["solid_vs_solid"] = [dict(a=lab(x, "a"), b=lab(x, "b"), volume_mm3=round(x["volume_mm3"], 2))
                             for x in ss.get("interferences", [])
                             if x["volume_mm3"] >= 1.0 and not str(x.get("intent", "")).startswith("intended")
                             and not ("_rod_" in lab(x, "a") + lab(x, "b") and ("_nut_" in lab(x, "a") + lab(x, "b") or "cap_front" in lab(x, "a") + lab(x, "b")))]
    # the cores end inside their own jacket and at the plug or star pad they are soldered or crimped to
    ends = {("_rx_cores", "_rx_cable"), ("_rx_cores", "_plug"), ("_rx_temp_cores", "_rx_cable"), ("_tx_core_", "_tx_cable")}
    rep["solid_vs_solid"] = [x for x in rep["solid_vs_solid"]
                             if not any((p in x["a"] and q_ in x["b"]) or (p in x["b"] and q_ in x["a"]) for p, q_ in ends)]
    rep["thread_engagements"] = ss.get("thread_engagements")
    rep["fasteners"] = R["fasteners"].get("summary", R["fasteners"]) if isinstance(R["fasteners"], dict) else R["fasteners"]
    bv = R["beam_vs_head"].get("interferences", [])
    OPT = ("L1_", "L2_", "col_", "window", "mirror_rx", "mirror_tx", "stop_foil", "slit_foil", "sensor_board", "diffuser", "led")
    rep["beam_contacts_unintended"] = [dict(a=lab(x, "a"), b=lab(x, "b"), volume_mm3=round(x["volume_mm3"], 2)) for x in bv
                                       if x["volume_mm3"] >= 0.5 and (lab(x, "a").startswith("beam_") != lab(x, "b").startswith("beam_"))
                                       and not any(k in lab(x, "b") + lab(x, "a") for k in OPT)]
    if not any(lab(x, "a").startswith("beam_") or lab(x, "b").startswith("beam_") for x in bv):
        raise SystemExit("beam check: the light does not even meet the lenses, so nothing was checked")
    rep["head_vs_lathe_rest"] = [dict(a=x["a"], b=x["b"], volume_mm3=round(x["volume_mm3"], 2))
                                 for x in R["head_vs_lathe_rest"].get("interferences", []) if x["volume_mm3"] >= 1.0]
    rep["head_vs_lathe_sweep"] = [dict(a=x["a"], b=x["b"], volume_mm3=round(x["volume_mm3"], 2))
                                  for x in R["head_vs_lathe_sweep"].get("interferences", []) if x["volume_mm3"] >= 1.0]
    near = sorted(R["clearance_sweep"]["near"],
                  key=lambda x: x.get("distance_mm", 99))
    rep["near_sweep"] = [dict(a=x.get("a"), b=x.get("b"), mm=round(x.get("distance_mm", 99), 2))
                         for x in near if "bracket" not in str(x.get("a")) + str(x.get("b"))][:8]
    rep["sweep_beam_plane_Z"] = sweep
    vols = {b["name"]: b.get("volume_mm3") for b in R["measure"].get("bodies", [])}
    rep["volumes_cm3"] = {n: round(v / 1e3, 1) for n, v in vols.items() if n in made and v}
    rep["aluminium_g"] = round(sum(rep["volumes_cm3"].values()) * 2.70, 0)
    rep["aluminium_g_without_brackets"] = round(sum(v for n, v in rep["volumes_cm3"].items() if "bracket" not in n) * 2.70, 0)
    rep["made_parts"] = made
    hw = {}
    for k_ in L.kits.values():
        for it in k_.items:
            key = f"{it['family']} {it['size']}" + (f" x {it['length']}" if "length" in it else "")
            hw[key] = hw.get(key, 0) + 1
    hw["M3 A2 threaded rod"] = 8
    hw["M3 thin nut"] = 8
    rep["hardware"] = hw
    rep["machinability"] = {}
    for k, r in R.items():
        if k.startswith("mach:"):
            kinds = {}
            for i in r.get("issues", []):
                kk = f"{i['kind']} ({i['severity']})"
                kinds[kk] = kinds.get(kk, 0) + 1
            rep["machinability"][k[5:]] = dict(total=r.get("summary", {}).get("total_issues"), by_kind=kinds)
    rep["stock"] = stock(L)
    rep["laser"] = laser(parts)
    return rep


def laser(parts):
    """Work per laser-cut part for the cost list (docs/bom/v3_cost.py): sheet thickness, cut length, contours, bends, holes to
    tap and to counterbore (issue #173)."""
    t = lambda n: TW if "tube" in n else PT_TOP if "plate_top" in n else PT_BASE if "plate" in n else CAP_T if "cap" in n else ANG60[1]
    return {P.name: dict(t_mm=t(P.name), cut_mm=round(sum(P.cuts)), contours=len(P.cuts), bends=P.bends, taps=P.taps, sinks=P.sinks)
            for P, g in parts if isinstance(P, VPart) and any(k in P.name for k in ("tube", "plate", "cap", "carrier"))}


def stock(L):
    """Stock per part at the study's EUR 12/kg (params/tls2.yaml al_plate_eur_per_kg, an assumption)."""
    eur = V(L.q["al_plate_eur_per_kg"])
    rho = 2.70e-3
    rows = []
    for s, mod in ((1, "rx"), (-1, "tx")):
        a, b, y0, y1 = ext(L, s)
        tl = y1 - y0
        rows.append((f"{mod} tube 80x80x2 x {tl:.0f}", (2 * 160 * 2 - 16) * tl * rho / 1e3))
        rows.append((f"{mod} plate, sheets {PT_BASE:g} + {PT_TOP:g} x 76 x {tl:.0f}", PT * 76 * tl * rho / 1e3))
        rows.append((f"{mod} 2 caps 4 x 80 x 80", 2 * 4 * 80 * 80 * rho / 1e3))
    flat = 28 * (50 + 30) + 28 * (60 + SC_FOOT) + 41 * (60 + 30)          # carrier blanks, bend allowance left out
    rows.append(("sheet 4 mm, 3 carriers", flat * 4 * rho / 1e3))
    rows.append((f"square tube 40x40x2, {spacer_len():g} mm", (4 * 40 * 2 - 16) * spacer_len() * rho / 1e3))
    rows.append((f"angle 50x50x3, 2 x {25 + 2 * MIR_GRIP:g} mm", (2 * 50 * 3 - 9) * 2 * (25 + 2 * MIR_GRIP) * rho / 1e3))
    rows.append(("flat bar 24 x 12 x 38", 24 * 12 * 38 * rho / 1e3))
    kg = sum(r[1] for r in rows)
    out = dict(parts=[dict(part=n, kg=round(k, 3), eur=round(k * eur, 2)) for n, k in rows],
               kg_without_brackets=round(kg, 2), eur_without_brackets=round(kg * eur, 1),
               brackets_eur=53.4, note="EUR 12/kg (assumption, not a quote) for tube, plate, angle and bar alike; "
                                       "brackets: the v2.7 stock (EUR 22.9 + 30.5); machining not included")
    out["eur"] = round(out["eur_without_brackets"] + out["brackets_eur"], 0)
    return out


# ------------------------------------------------------------------ renders
def renders(L, parts, opt, B, br, LT, zb, zs, sweep):
    os.makedirs(FIG, exist_ok=True)
    W = lambda M: t1.world(M, zb)
    fx = T.fastener_cmds(L.kits.values(), zb)

    def shoot(name, items, cam, w=1600, h=1000, extra=()):
        cm = []
        for n, P, M, op, col in items:
            cm += emit(P, n, M, color=col, opacity=op)
        cm += list(extra)
        sp = os.path.join(TMP, f"r3_{name}.json")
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
    closed = [(P.name, P, W(mat()), None, None) for P, g in parts]
    open_ = [(P.name, P, W(mat()), 0.18 if "tube" in P.name else (0.25 if "cap" in P.name or "gasket" in P.name else None),
              None) for P, g in parts]
    op = [(n, P, W(M), None, None) for n, P, M in opt]
    brk = [(P.name, P, mat(), None, None) for P in br]
    chief = [(P.name, P, W(mat()), None, None) for P in B if P.name == "beam_chief"]
    c0 = [15, zb + 50, 10]
    shoot("tls2v3_iso", closed + op + brk, cam(c0, 0.7, 0.55, 560), extra=fx)
    shoot("tls2v3_iso_open", open_ + op + brk + chief, cam(c0, 0.7, 0.55, 560))
    rxo = [x for x in open_ + op if "_rx" in x[0] or any(k in x[0] for k in ("L1", "L2", "stop", "sensor"))]
    shoot("tls2v3_rx_open", rxo + chief, cam([L.sf_rx - 20, zb + 70, 20], 2.3, 0.5, 300), w=1500, h=1000)
    txo = [x for x in open_ + op if "_tx" in x[0] or any(k in x[0] for k in ("col", "slit", "led", "diffuser"))]
    shoot("tls2v3_tx_open", txo + chief, cam([L.sf_tx + 10, zb + 40, 20], 0.8, 0.5, 240), w=1500, h=1000)

    def lat_style(n):
        if n.startswith("lathe_chuck100"):
            return 0.85, "#d08a2e"
        if n.startswith("work"):
            return 0.35, "#c9a86a"
        if n.startswith("lathe_ref_plate"):
            return 0.9, "#4f7fb8"
        return 0.16, "#9aa0a8"

    def lat_at(zp):
        return [(n, P, t1.shift(zb - zp) if g in ("static", "spindle", "work", "tailstock") else mat()) + lat_style(n)
                for n, P, g in LT if n != "work_d100" or zp > zs]
    zpl = min(float(z) for z in V(L.q["ring_scan_z_mm"]))
    shoot("tls2v3_lathe_plate", closed + op + brk + lat_at(zpl) + chief, cam([0, zb - 40, 0], 0.75, 0.5, 800), w=1700, h=1100)
    # exploded view of the receiver: plate and everything on it pulled out of the tube
    ex = []
    rxn = {x[0] for x in rxo}
    for n, P, M, o, c in [x for x in closed + op if x[0] in rxn]:
        dz = 0.0
        if "tube" in n:
            dz = 0.0
        elif "cap_front" in n or ("gasket_front" in n):
            dz = None
        M2 = np.array(M, float).copy()
        if "cap_rear" in n or "gasket_rear" in n or "nut" in n or "rod" in n:
            M2[1, 3] += 120.0 if "rear" in n else 0.0
        elif "tube" not in n and "window" not in n and "cap_front" not in n and "gasket_front" not in n:
            M2[2, 3] += 110.0
        ex.append((n, P, M2, o, c))
    render_sensor_fit(L, parts, opt)
    render_stop(L, parts, opt)
    shoot("tls2v3_rx_exploded", ex, cam([L.sf_rx - 20, zb + 90, 60], 2.3, 0.45, 420), w=1500, h=1100)


def render_sensor_fit(L, parts, opt):
    """The sensor board on its carrier inside the receiver, seen from the lens side: tube, front optics
    and the L2 bar left out, the rear cap kept. A second view from below shows the gland in the tube floor."""
    keep = ("sensor", "rx_plate", "rx_cap_rear")
    cm = []
    for P, g in parts:
        if any(k in P.name for k in keep):
            cm += emit(P, P.name, mat(), opacity=0.35 if "cap" in P.name else None)
    sp, out = os.path.join(TMP, "r3_sensor_fit.json"), os.path.join(FIG, "tls2v3_sensor_fit.png")
    kit = T.Kit("rx")
    kit.items = [i for i in L.kits["rx"].items if i["point"][1] > L.y_pix - 30.0]     # the carrier's screws only
    cm += T.fastener_cmds([kit], 0.0)
    with open(sp, "w") as f:
        json.dump({"commands": cm}, f)
    sclib.snapshot(sp, out, 1500, 1050, camera={"target": [L.sf_rx - 12, L.y_pix, ZA - 6], "yaw": -0.62, "pitch": 0.38,
                                                "distance": 130, "fov": 0})
    render_cables(L, parts)


def render_stop(L, parts, opt):
    """The stop carrier in the middle and, as ghosts, at both ends of its travel along the beam (issue #242)."""
    cm = []
    for P, g in parts:
        if module_of(P.name) == "rx" and any(k in P.name for k in ("plate", "L2_bar", "mirror_mount")):
            cm += emit(P, P.name, mat())
        if P.name in ("tls2v3_stop_carrier", "tls2v3_stop_foil"):
            cm += emit(P, P.name, mat())
            for k, dy in (("front", -1), ("rear", 1)):
                cm += emit(P, f"{P.name}_{k}", t1.shift(dy * L.tr["stop_beam"]), opacity=0.22)
    for n, P, M in opt:
        if any(k in n for k in ("L2_", "mirror_rx")):
            cm += emit(P, n, M)
    kit = T.Kit("rx")
    kit.items = [i for i in L.kits["rx"].items if 30.0 < i["point"][1] < 70.0 and i["point"][0] > 110.0 and i["point"][2] > ZP]
    shot(cm + T.fastener_cmds([kit], 0.0), "tls2v3_stop_travel",
         {"target": [L.sf_rx, 42.0, 10.0], "yaw": -0.75, "pitch": 0.75, "distance": 120, "fov": 0}, 1500, 1000)


def post_parts():
    """IntuiLATHE's scanner bridge and post as plain boxes, for the picture only."""
    y, t, x = BRIDGE["y"], BRIDGE["t"], BRIDGE["post"]
    P = Part("scan_bridge", kind="bought", color="#9aa3ad", opacity=0.45, material="IntuiLATHE scanner bridge and post (picture only)")
    P.box([BRIDGE_END, y[0], BRIDGE["top"] - t], [x, y[1], BRIDGE["top"]])
    P.box([x - t, y[0], -96.0], [x, y[1], BRIDGE["top"]])
    return [P]


def render_cables(L, parts):
    """Both modules closed, with their cables on the lathe's scanner bridge and post."""
    cm = []
    for P in [p for p, g in parts] + post_parts():
        cm += emit(P, P.name, mat())
    cm += cable_cmds(L, 0.0)
    ghost = [P for P, _ in parts if "_rx_tube" in P.name or "_rx_cap" in P.name or "_rx_gasket" in P.name or P.name == "tls2v3_window_rx"]
    inner = [P for P, _ in parts if module_of(P.name) == "rx" and P not in ghost and "_rod_" not in P.name and "_nut_" not in P.name]
    c2 = [c for P in ghost for c in emit(P, P.name, mat(), opacity=0.08)] + [c for P in inner for c in emit(P, P.name, mat())]
    c2 += [c for n, P, M in optics(L) if any(k in n for k in ("L1_", "L2_", "mirror_rx")) for c in emit(P, n, M)]
    shot(c2 + cable_cmds(L, 0.0, {"tls2v3_rx_gland"}), "tls2v3_temp_sensor",
         {"target": [115, 90, 20], "yaw": 2.6, "pitch": 0.55, "distance": 190, "fov": 0}, 1500, 1000)
    shot(cm, "tls2v3_cables", {"target": [25, 60, 0], "yaw": -0.55, "pitch": 0.42, "distance": 430, "fov": 0}, 1700, 1050)


def shot(cm, name, cam, w, h):
    sp, out = os.path.join(TMP, f"r3_{name}.json"), os.path.join(FIG, name + ".png")
    os.makedirs(TMP, exist_ok=True)
    with open(sp, "w") as f:
        json.dump({"commands": cm}, f)
    sclib.snapshot(sp, out, w, h, camera=cam)


# ------------------------------------------------------------------ markdown
def write_md(rep):
    s = rep["stock"]
    fe = rep.get("fe", {})
    lines = ["# TLS-2 v3 head: both modules in 80 x 80 x 2 aluminium tube (CAD)", "",
             "Generated by `python3 cad/gen/tls2v3.py` (do not edit). Status: **modelled only**; every number is a "
             "prediction of the models named, or an assumption where it says so. Design choice and the comparison "
             "with v2.7: `docs/cad/concepts.md`.", "",
             "![v3](../figures/cad/tls2v3_iso.png)", "![open](../figures/cad/tls2v3_iso_open.png)",
             "![rx](../figures/cad/tls2v3_rx_open.png)", "![sensor board](../figures/cad/tls2v3_sensor_fit.png)", "![stop at both ends of its travel](../figures/cad/tls2v3_stop_travel.png)", "![cables to the electronics box](../figures/cad/tls2v3_cables.png)", "![tx](../figures/cad/tls2v3_tx_open.png)",
             "![exploded](../figures/cad/tls2v3_rx_exploded.png)", "![plate land scan](../figures/cad/tls2v3_lathe_plate.png)", "",
             "## Checks", "",
             f"- solid vs solid overlaps (head with SolidCraft fasteners): **{len(rep['solid_vs_solid'])}**",
             f"- traced light (`cad/gen/beamtrace.py`, full field, {T.BEAM_MARGIN:g} mm wider on each side) against parts, screws and cables: "
             f"**{len(rep['beam_contacts_unintended'])}** contacts besides glass, foils and sensor",
             f"- the stop at the four ends of its travel (+-{rep['stop_travel']['beam_mm']:g} mm along the beam, "
             f"+-{rep['stop_travel']['x_mm']:g} mm across; issue #242) against the receiver's parts, screws and the light: "
             f"**{len(rep['stop_travel']['overlaps'])}** overlaps, least gap to mirror, its mount, L2 and its bar "
             f"{rep['stop_travel']['nearest']['mm']} mm",
             f"- head vs ModuLathe at rest: **{len(rep['head_vs_lathe_rest'])}**, over the Z sweep "
             f"{rep['sweep_beam_plane_Z']}: **{len(rep['head_vs_lathe_sweep'])}**",
             "- nearest lathe part over the sweep: " + (f"{rep['near_sweep'][0]['mm']} mm, {rep['near_sweep'][0]['a']} to "
                                                        f"{rep['near_sweep'][0]['b']}" if rep["near_sweep"] else "none within 15 mm"),
             f"- pour test at 0/30/45/60 deg (prism log, h 1 mm; standing water, mm2): rx {[v['trap_area_mm2'] for v in rep['pour_rx'].values()]}, "
             f"tx {[v['trap_area_mm2'] for v in rep['pour_tx'].values()]}",
             "- pour test on the tessellated solids (cad/gen/meshpour.py, h 0.5 mm, holes, slots, glass and lenses included, "
             "fasteners left out; issue #85), bed tilt " + ", ".join(rep['pour_mesh_rx']) + " deg: rx "
             f"{[v['trap_area_mm2'] for v in rep['pour_mesh_rx'].values()]}, tx {[v['trap_area_mm2'] for v in rep['pour_mesh_tx'].values()]} mm2. "
             "With the windows bonded inside the wall (PR 106) the 2 mm recess held 27-37 mm2 whenever that window faced up at 45-60 deg; "
             "they are now bonded on the outside",
             "", "![mesh pour test](../figures/cad/tls2v3_pour_mesh.png)", "",
             f"- arms folded back beside the lathe thread's D110 cartridge: least gap "
             f"{min(v[0] for v in rep['cartridge_folded_back'].values())} mm",
             "- module envelope (x across, y from the beam plane, z up; mm): " + "; ".join(
                 f"{m} x {e['x'][0]:.0f}..{e['x'][1]:.0f}, y {e['y'][0]:.0f}..{e['y'][1]:.0f}, z {e['z'][0]:.0f}..{e['z'][1]:.0f}"
                 for m, e in rep["envelope"].items()) + ": the modules reach 21 mm ahead of the beam plane (lathe thread limit 36)",
             "- cables (#126), SolidCraft routes from the plug and the LED to the electronics box, bends 5 x d (igus CF240.PUR, "
             "fixed): " + "; ".join(f"{'sensor' if m == 'rx' else 'LED'} {c['cable_d']} mm, {c['length_mm']:.0f} mm long outside the head"
                                    for m, c in rep["cables"].items()) + ". Both glands sit in the outer side walls, nothing passes the caps"]
    n, h, t = TEMP_BOARD
    lines.append(f"- temperature (#140): one TMP117 on our own board (`electronics/temp_board`, {n:g} x {h:g} x {t:g}) taped to the side of the optics plate and the L2 bar, "
                 "four cores of the sensor cable (`docs/electronics/design.md` section 7)")
    lines += ["", "![temperature sensor](../figures/cad/tls2v3_temp_sensor.png)", ""]
    f = os.path.join(CAD, "reports", "cable_lathe.json")
    if os.path.exists(f):
        with open(f) as h:
            c = json.load(h)
        lines += ["", "![in the lathe](../figures/cad/tls2v3_lathe_cables.png)", "",
                  f"- glands, cables, both modules and the electronics box in IntuiLATHE's model, {len(c['overlaps'])} poses "
                  f"(`cad/gen/cable_lathe.py`), two of them with the turret turning: **{len(c['unexplained'])}** overlaps",
                  "- the head stands on the lathe as it is built (receiver at machine X +, beside the scanner post), and so does IntuiLATHE's model"]
    if fe:
        lx = fe["load"]["x"]
        lines.append(f"- receiver FE (voxel, h 2 mm, saddle bracket of v2.7, joints bonded: assumption): f1 "
                     f"**{fe['modes_hz'][0]} Hz**, edge error at 1 g X/Y/Z "
                     f"{fe['load']['x']['dX_max_um']}/{fe['load']['y']['dX_max_um']}/{fe['load']['z']['dX_max_um']} um; "
                     f"diameter error at 1 g X {lx['dD_max_um']} um (v2.7: 0.011, K1: 0.023)")
        if fe.get("carried_over"):
            lines.append("- **the stiffness numbers above are older than the model**: a receiver part changed since the last "
                         "stiffness run. Rerun `python3 cad/gen/tls2v3.py --fe-only`")
        lines += ["", "![compare](../figures/cad/tls2v3_compare.png)", "",
                  "Against v2.7 the first mode rises (the 80 mm tube is a short, closed box) but the receiver reads a "
                  "larger edge error per g, and its diameter error per g along X grows from 0.011 to "
                  f"{lx['dD_max_um']} um: a shortfall. At 0.1 g of vibration that is "
                  f"{lx['dD_max_um'] * 0.1:.3f} um, inside the 0.5 um single-frame budget, and static gravity is "
                  "calibrated out. The voxel model resolves the 2 mm tube wall and the 3 mm mirror angle with one or "
                  "two 2 mm voxels, so these numbers are coarse (the caps on gaskets are left out of the FE)."]
    lines += ["", "## Mass, stock and parts", "",
              f"- aluminium {rep['aluminium_g']:.0f} g with the two saddle brackets, **{rep['aluminium_g_without_brackets']:.0f} g** "
              "for the two modules",
              f"- stock (EUR 12/kg, assumed): **EUR {s['eur_without_brackets']}** for the modules, EUR {s['eur']} with the "
              "v2.7 brackets (EUR 53.4); machining not priced",
              f"- made parts: {len(rep['made_parts'])} ({', '.join(rep['made_parts'])})",
              f"- hardware: {sum(rep['hardware'].values())} pieces: " + ", ".join(f"{v} x {k}" for k, v in sorted(rep['hardware'].items())),
              "", "| stock item | kg | EUR |", "|---|---|---|"]
    lines += [f"| {r['part']} | {r['kg']} | {r['eur']} |" for r in s["parts"]]
    lines += ["", "## Machinability (SolidCraft inspect.machinability, 3+2)", "",
              "Tube findings are the extruded inner corners (R 0.5, not machined; `no_matching_tool`) and the window "
              "slot (R3, Ø6 cutter through a 2 mm wall); bar warnings are the Ø2 dogbones of its lens slots, plate warnings "
              "the thin webs between the laser-cut slots and the edge.", "", "| part | findings |", "|---|---|"]
    lines += [f"| {k} | {v['total']}: {v['by_kind']} |" for k, v in rep["machinability"].items()]
    lines += ["", "## Gaps", "",
              "- the 26 x 50 mm sensor board (`docs/electronics/sensor-board.md`) is designed but not built; the socket "
              "height is assumed until the strips are bought",
              "- a bent leg may lean by 0.5 deg (ISO 2768-1 class m for a leg over 10 to 50 mm, unverified; ask the shop for the "
              "same on the 60 mm legs): the ends of the 29 mm pixel line then sit 0.13 mm nearer and farther than its middle "
              "(calculated), far less than the 6 mm that cost a quarter wave of focus at this aperture (0.5 x wavelength / NA^2, calculated)",
              "- lens strips cut to 66 mm: a cutting step at the supplier, price not quoted",
              "- bonded window and lenses: adhesive not chosen; bonding fixtures not designed",
              "- brackets are the v2.7 ModuLathe ones; the lathe thread's saddle apron needs its own post",
              "- M5 bracket bolts engage 4.5 mm in the 5 mm base sheet (0.9 d, below the usual 1.5 d for aluminium; assumed enough "
              "for the static load of a 0.6 kg module)",
              "- diameter error per g along X is 30 x v2.7's (see Checks): stiffen the mirror mount if vibration tests show it",
              ""]
    with open(os.path.join(ROOT, "docs", "cad", "tls2v3.md"), "w") as f:
        f.write("\n".join(lines))


def fe_only():
    """Rerun the stiffness step on the current model and put it into the last report (about 10 min, 8 GB)."""
    L = layout()
    r, fields = K.fe(concept(head(L)), L)
    np.savez_compressed(os.path.join(TMP, "tls2v3_fe.npz"), **fields)
    f = os.path.join(CAD, "reports", "tls2v3.json")
    with open(f) as h:
        rep = json.load(h)
    rep["fe"] = r
    with open(f, "w") as h:
        json.dump(rep, h, indent=1)
    write_md(rep)


if __name__ == "__main__":
    if "--fe-only" in sys.argv:
        fe_only()
        sys.exit()
    rep = run(render="--no-render" not in sys.argv, fe="--no-fe" not in sys.argv)
    write_md(rep)
    print(json.dumps({k: v for k, v in rep.items() if k not in ("machinability", "volumes_cm3")}, indent=1)[:4000])
