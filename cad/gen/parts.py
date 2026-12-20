"""Part builders for the IntuiSCAN TLS-1 heads.

Bench frame of every rail-mounted part (P1, and P2 after placement):
  x  along the optical path (= Y of tls1.yaml), +x from transmitter to receiver,
  y  transverse, horizontal (= Z, along the spindle, on the lathe),
  z  up, normal to the rail top face; rail top at z = 0, optical axis at z = H.
Each part has x = 0 at its optical reference plane (lens curved vertex, stencil plane,
pixel plane, object plane), so it is placed by its tls1 path position.
"""
from __future__ import annotations

import math

import numpy as np

from geometry import sag
from sclib import EPS, Part


def V(node):
    return node["value"] if isinstance(node, dict) else node


class Ctx:
    """Mechanical constants from cad_params.yaml."""

    def __init__(self, cad, lay):
        self.cad = cad
        self.lay = lay
        b = cad["bench"]
        self.H = V(b["axis_height_mm"])
        self.tf = V(b["foot_thickness_mm"])
        e = cad["extrusion_2040"]
        self.rw = V(e["width_mm"])
        self.rh = V(e["height_mm"])
        self.slot_open = V(e["slot_open_mm"])
        self.slot_depth = V(e["slot_depth_mm"])
        self.slot_y = V(e["slot_pitch_mm"]) / 2
        f = cad["fasteners"]
        self.m3 = V(f["m3_clear_mm"])
        self.m4 = V(f["m4_clear_mm"])
        self.m5 = V(f["m5_clear_mm"])
        self.m6 = V(f["m6_clear_mm"])
        self.ins = V(f["m3_insert_hole_mm"])
        self.ins_d = V(f["m3_insert_depth_mm"])
        self.nut6 = V(f["m6_nut_af_mm"])
        self.over = V(f["oversize_hole_mm"])
        self.fit = V(cad["print"]["fit_clearance_mm"])
        self.wg = V(cad["window"]["size_mm"])
        self.tg = V(cad["window"]["thickness_mm"])
        self.gap = abs(lay.y_col) - abs(lay.y_win_tx)      # collimator vertex to window (tx side)
        st = cad["stencil"]
        self.ts = V(st["thickness_mm"])
        self.strip_w = V(st["strip_width_mm"])
        self.strip_l = V(st["strip_length_mm"])
        self.mask_l = V(st["mask_slot_length_mm"])
        self.led = cad["led"]
        self.sen = cad["sensor"]


PRINT_FLAT = None  # STL written as modelled (already lies on its print face)


# -------------------------------------------------------------------------------------------
# shared features
# -------------------------------------------------------------------------------------------
def foot(P: Part, c: Ctx, x0, x1, slots=(), tongue=True):
    """Rail foot: plate on the 2040 top face with tongues in both slots and M4 slots."""
    P.box([x0, -c.rw / 2, 0], [x1, c.rw / 2, c.tf])
    if tongue:
        tw = c.slot_open - 0.6
        for s in (-1, 1):
            P.box([x0, s * c.slot_y - tw / 2, -1.5], [x1, s * c.slot_y + tw / 2, 0])
    for (xa, xb) in slots:
        for s in (-1, 1):
            P.slot([0, 0, -1.5 - EPS], [1, 0, 0], [0, 1, 0], (xa, s * c.slot_y), (xb, s * c.slot_y),
                   c.m4, c.tf + 1.5 + 2 * EPS)


def rib(P: Part, c: Ctx, xa, xb, ztop, t=6.0):
    """Triangular gusset in the x-z plane at y = 0, from the upright face xa to xb."""
    P.prism([0, 0, 0], [1, 0, 0], [0, 0, 1], [(xa, c.tf - 0.01), (xb, c.tf - 0.01), (xa, ztop)], t,
            symmetric=True)


def insert_hole(P: Part, c: Ctx, p, direction, depth=None):
    P.hole(p, direction, c.ins, depth or c.ins_d)


# -------------------------------------------------------------------------------------------
# lens cells
# -------------------------------------------------------------------------------------------
def cell_dims(c: Ctx, L):
    """Cell geometry for lens L (convex side to +x in the part frame, vertex at x = 0)."""
    CT = L.CT
    x_lip0 = -CT - 2.0
    x_flat = -CT
    if L.pair_gap is not None:
        x_face = L.pair_gap + CT + 1.0 + 3.0       # back of the second element + 1 mm foam + 3 mm spigot
    else:
        x_face = -CT + L.ET_range[1] + 3.0
    big = L.D >= 60
    W = 96.0 if big else L.D + 24.0
    top = c.H + W / 2
    rs = ((L.D / 2 + c.fit) + W / 2) / 2
    return dict(CT=CT, x_lip0=x_lip0, x_flat=x_flat, x_face=x_face, W=W, top=top, rs=rs,
                bore=L.D + 2 * c.fit, lip=L.CA + 1.0)


def lens_cell(c: Ctx, L, name):
    d = cell_dims(c, L)
    P = Part(name, color="#2b2f36", material="PETG (black)", infill="40 % gyroid, 4 walls",
             orientation="standing on the foot (lens axis horizontal); seat bore prints as a vertical circle, "
                         "or lying on the flat-side face with the foot overhang supported",
             notes=f"seat {d['bore']:.1f} for D{L.D:g}; lip ID {d['lip']:.1f}; takes edge thickness "
                   f"{L.ET_range[0]:g}-{L.ET_range[1]:g} mm; flat face rests on the lip (datum)")
    xa, xb = d["x_lip0"], d["x_face"]
    fx0, fx1 = xa - 18.0, xb + 4.0
    foot(P, c, fx0, fx1, slots=[(fx0 + 2.5, xa - 6.5)])
    P.box([xa, -d["W"] / 2, c.tf], [xb, d["W"] / 2, d["top"]])
    rib(P, c, xa, fx0 + 1.0, c.tf + 16)
    ax = [0, 0, c.H]
    # lip opening (clear aperture + 1) through the plate, then the seat bore from the flat face
    P.cyl([xa - EPS, 0, c.H], [1, 0, 0], d["lip"], xb - xa + 2 * EPS, op="cut")
    P.cyl([d["x_flat"], 0, c.H], [1, 0, 0], d["bore"], xb - d["x_flat"] + EPS, op="cut")
    for ang in (90, 210, 330):
        a = math.radians(ang)
        insert_hole(P, c, [xb, d["rs"] * math.cos(a), c.H + d["rs"] * math.sin(a)], [-1, 0, 0])
    # temperature-clip insert in the top face
    insert_hole(P, c, [xb - 8.0, -20.0, d["top"]], [0, 0, -1])
    return P, d


def lens_front75(c: Ctx, L, name, window=True):
    """Retainer + window frame for the D75 cells: flange on the cell face, spigot onto the
    lens rim through a 1 mm foam ring, square frame carrying the window glass whose
    object-side face lies `gap` in front of the lens vertex."""
    d = cell_dims(c, L)
    P = Part(name, color="#30343b", material="PETG (black)", infill="30 % gyroid, 3 walls",
             orientation="glass pocket face down (object side on the bed); no supports",
             notes="also the light-tight end wall of the arm; window held by 4 corner clips")
    x0 = d["x_face"]
    x1 = c.gap if window else max(x0 + 4.0, 3.0)
    half = 46.0
    P.box([x0, -half, c.H - half], [x1, half, c.H + half])
    # spigot to the lens rim: contact on the convex face at r = ID/2, 1 mm foam ring
    ID = L.CA + 1.0
    r_c = ID / 2
    x_contact = -L.CT + L.ET + (sag(L.R, L.D / 2) - sag(L.R, r_c))
    x_sp = x_contact + 1.0
    P.cyl([x_sp, 0, c.H], [1, 0, 0], d["bore"] - 0.4 - 2 * c.fit + 0.2, x0 - x_sp + 0.01)
    # bore through spigot + frame
    P.cyl([x_sp - EPS, 0, c.H], [1, 0, 0], ID, x1 - x_sp + 2 * EPS, op="cut")
    P.cyl([x0 + 3.0, 0, c.H], [1, 0, 0], 74.0, x1 - x0, op="cut")
    # glass pocket on the object-side face
    g = c.wg + 2 * c.fit
    if window:
        P.box([x1 - c.tg, -g / 2, c.H - g / 2], [x1 + EPS, g / 2, c.H + g / 2], op="cut")
    for ang in (90, 210, 330):
        a = math.radians(ang)
        P.thru([x0 - EPS, d["rs"] * math.cos(a), c.H + d["rs"] * math.sin(a)], [1, 0, 0], c.m3, 3.0 + 2 * EPS)
        # head counterbore reached from the window side
        P.cyl([x0 + 3.0, d["rs"] * math.cos(a), c.H + d["rs"] * math.sin(a)], [1, 0, 0], 6.5,
              max(x1 - (c.tg if window else 0.0) - x0 - 3.0, 0.5), op="cut")
    if window:
        for sy in (-1, 1):
            for sz in (-1, 1):
                insert_hole(P, c, [x1, sy * 43.0, c.H + sz * 43.0], [-1, 0, 0], 5.0)
    return P, dict(x0=x0, x1=x1, x_sp=x_sp, x_contact=x_contact, half=half)


def lens_retainer40(c: Ctx, L, name):
    d = cell_dims(c, L)
    P = Part(name, color="#30343b", material="PETG (black)", infill="30 %, 3 walls",
             orientation="flange face down", notes="1 mm foam ring between spigot and lens")
    x0 = d["x_face"]
    half = d["W"] / 2 - 2.0
    ID = L.CA + 1.0
    if L.pair_gap is not None:
        x_sp = L.pair_gap + L.CT + 1.0         # flat of the second element + 1 mm foam ring
    else:
        x_contact = -L.CT + L.ET + (sag(L.R, L.D / 2) - sag(L.R, ID / 2))
        x_sp = x_contact + 1.0
    P.box([x0, -half, c.H - half], [x0 + 3.0, half, c.H + half])
    P.cyl([x_sp, 0, c.H], [1, 0, 0], d["bore"] - 0.4, x0 - x_sp + 0.01)
    P.cyl([x_sp - EPS, 0, c.H], [1, 0, 0], ID, x0 + 3.0 - x_sp + 2 * EPS, op="cut")
    for ang in (90, 210, 330):
        a = math.radians(ang)
        P.thru([x0 - EPS, d["rs"] * math.cos(a), c.H + d["rs"] * math.sin(a)], [1, 0, 0], c.m3, 3.0 + 2 * EPS)
    return P


def window_clip(c: Ctx, name):
    P = Part(name, color="#30343b", material="PETG (black)", infill="100 %", orientation="flat")
    P.box([0, -4.5, -4.5], [1.5, 4.5, 4.5])
    P.thru([-EPS, 0, 0], [1, 0, 0], c.m3, 1.5 + 2 * EPS)
    return P


# -------------------------------------------------------------------------------------------
# stencil stage (source aperture and aperture stop)
# -------------------------------------------------------------------------------------------
def stencil_carrier(c: Ctx, name):
    H = c.H
    xu0, xu1 = 6.12, 14.12
    P = Part(name, color="#2b2f36", material="PETG (black)", infill="40 % gyroid, 4 walls",
             orientation="standing on the foot",
             notes="Y focus: foot slots +-5 mm, pushed by the focus stop's M3 screw; X/Z: plate on 4 M3 in "
                   "8 mm holes, pushed by M3 screws in the bottom (Z) and side (X... rail-transverse) lugs")
    fx0, fx1 = -16.0, 36.0
    foot(P, c, fx0, fx1, slots=[(-14.0, -4.0), (18.0, 34.0)])
    P.box([xu0, -42, c.tf], [xu1, 42, 96])
    rib(P, c, xu1, 34.0, c.tf + 28)
    P.box([xu0 - EPS, -8, H - 8], [xu1 + EPS, 8, H + 8], op="cut")
    for sy in (-1, 1):
        for sz in (-1, 1):
            insert_hole(P, c, [xu0, sy * 22.0, H + sz * 22.0], [1, 0, 0])
    # push-screw lugs
    P.box([0.62, -8, 22], [xu0, 8, 27])
    P.thru([3.37, 0, 22 - EPS], [0, 0, 1], c.ins, 5 + 2 * EPS)
    P.box([0.62, 33, H - 6], [xu0, 42, H + 6])
    P.thru([3.37, 33 - EPS, H], [0, 1, 0], c.ins, 9 + 2 * EPS)
    return P


def stencil_plate(c: Ctx, name):
    H = c.H
    x0, x1 = 0.12, 6.12
    P = Part(name, color="#454b55", material="PETG", infill="60 %, 4 walls", orientation="flat (stencil face down)",
             notes="carries the stencil strip (10 mm) located on two 2 mm dowel pins; 4 M3 inserts for the clamp")
    P.box([x0, -30, 30], [x1, 30, 90])
    P.box([x0 - EPS, -6, H - 6], [x1 + EPS, 6, H + 6], op="cut")
    for sy in (-1, 1):
        for sz in (-1, 1):
            P.thru([x0 - EPS, sy * 22.0, H + sz * 22.0], [1, 0, 0], c.over, 6 + 2 * EPS)
            insert_hole(P, c, [x0, sy * 26.0, H + sz * 9.0], [1, 0, 0], 5.0)
        P.hole([x0, sy * 20.0, H - c.strip_w / 2 - 1.0], [1, 0, 0], 2.0, 4.0)
    return P


def stencil_clamp(c: Ctx, name):
    H = c.H
    P = Part(name, color="#454b55", material="PETG", infill="60 %", orientation="flat")
    P.box([-3.0, -30, H - 12], [0.0, 30, H + 12])
    P.box([-3 - EPS, -6, H - 4], [EPS, 6, H + 4], op="cut")
    for sy in (-1, 1):
        for sz in (-1, 1):
            P.thru([-3 - EPS, sy * 26.0, H + sz * 9.0], [1, 0, 0], c.m3, 3 + 2 * EPS)
        P.thru([-3 - EPS, sy * 20.0, H - c.strip_w / 2 - 1.0], [1, 0, 0], 2.6, 3 + 2 * EPS)
    return P


def focus_stop(c: Ctx, name):
    P = Part(name, color="#596170", material="PETG", infill="60 %", orientation="on its base",
             notes="T-nutted to the rail behind a carrier; its M3 push screw sets Y (focus)")
    foot(P, c, 0, 12, slots=[])
    P.box([0, -c.rw / 2, c.tf], [12, c.rw / 2, 18])
    for s in (-1, 1):
        P.thru([6, s * c.slot_y, -1.5 - EPS], [0, 0, 1], c.m4, 20 + 2 * EPS)
    P.thru([-EPS, 0, 5.0], [1, 0, 0], c.ins, 12 + 2 * EPS)
    return P


# -------------------------------------------------------------------------------------------
# LED source
# -------------------------------------------------------------------------------------------
def led_housing(c: Ctx, name):
    H = c.H
    gap = V(c.led["diffuser_gap_mm"])
    dd = V(c.led["diffuser_d_mm"])
    dt = V(c.led["diffuser_t_mm"])
    P = Part(name, color="#2b2f36", material="ASA (black)", infill="40 %, 4 walls",
             orientation="standing on the foot",
             notes="LED star on the bought heatsink behind the plate; opal diffuser in the tube end, "
                   f"{gap:g} mm in front of the source stencil")
    xp0, xp1 = -34.0, -28.0
    x_end = -gap
    foot(P, c, -60.0, -18.0, slots=[(-59.0, -55.0), (-27.0, -19.0)])
    P.box([xp0, -30, c.tf], [xp1, 30, 96])
    P.cyl([xp1, 0, H], [1, 0, 0], 40.0, x_end - xp1)
    rib(P, c, xp1, -18.5, c.tf + 24)
    P.box([xp0 - EPS, -12, H - 12], [xp1 + EPS, 12, H + 12], op="cut")
    P.cyl([xp1 - EPS, 0, H], [1, 0, 0], 30.0, x_end - xp1 + 2 * EPS, op="cut")
    P.cyl([x_end - dt - 0.2, 0, H], [1, 0, 0], dd + 0.4, dt + 0.2 + EPS, op="cut")
    for sy in (-1, 1):
        for sz in (-1, 1):
            P.thru([xp0 - EPS, sy * 16.0, H + sz * 16.0], [1, 0, 0], c.m3, 6 + 2 * EPS)
    P.thru([xp0 - EPS, 0, 88.0], [1, 0, 0], 6.0, 6 + 2 * EPS)  # cable
    return P


# -------------------------------------------------------------------------------------------
# sensor mount
# -------------------------------------------------------------------------------------------
SEN = dict(pkg0=-1.0, board0=3.0, xz0=8.6, xz1=13.6, ring1=20.6, up1=28.6)


def sensor_dims(c: Ctx):
    bl, bw, bt = V(c.sen["board_mm"])
    hl, hw = V(c.sen["board_holes_mm"])
    pl, pw, ph = V(c.sen["package_mm"])
    pb = V(c.sen["pixel_below_glass_mm"])
    so = V(c.sen["board_standoff_mm"])
    pkg0 = -pb
    pkg1 = pkg0 + ph
    b0 = pkg1 + so
    b1 = b0 + bt
    return dict(bl=bl, bw=bw, bt=bt, hl=hl, hw=hw, pl=pl, pw=pw, ph=ph, pkg0=pkg0, pkg1=pkg1, b0=b0, b1=b1,
                xz0=b1 + 4.0, xz1=b1 + 9.0, r1=b1 + 16.0, u1=b1 + 24.0)


def sensor_xz_plate(c: Ctx, name):
    H = c.H
    s = sensor_dims(c)
    P = Part(name, color="#454b55", material="PETG", infill="60 %, 4 walls", orientation="flat, bosses up",
             notes="board on 4 M3 standoff bosses; X/Z by 4 M3 in 8 mm holes on the rotation ring")
    P.box([s["xz0"], -22, H - 42], [s["xz1"], 22, H + 42])
    for sy in (-1, 1):
        for sz in (-1, 1):
            P.cyl([s["b1"], sy * s["hw"] / 2, H + sz * s["hl"] / 2], [1, 0, 0], 6.0, s["xz0"] - s["b1"] + 0.01)
            P.thru([s["b1"] - EPS, sy * s["hw"] / 2, H + sz * s["hl"] / 2], [1, 0, 0], 2.6, 20)
            P.thru([s["xz0"] - EPS, sy * 15.0, H + sz * 25.0], [1, 0, 0], c.over, 5 + 2 * EPS)
    return P


def sensor_ring(c: Ctx, name):
    H = c.H
    s = sensor_dims(c)
    P = Part(name, color="#596170", material="PETG", infill="60 %, 4 walls", orientation="flange down",
             notes="spigot D40 turns in the upright bore: tilt of the pixel line about the optical axis, "
                   "+-6 deg on 3 tangential slots")
    x0, x1 = s["xz1"], s["xz1"] + 7.0
    P.cyl([x0, 0, H], [1, 0, 0], 70.0, 7.0)
    P.cyl([x1, 0, H], [1, 0, 0], 40.0, 8.0)
    P.cyl([x0 - EPS, 0, H], [1, 0, 0], 24.0, 15 + 2 * EPS, op="cut")
    for sy in (-1, 1):
        for sz in (-1, 1):
            insert_hole(P, c, [x0, sy * 15.0, H + sz * 25.0], [1, 0, 0])
    for ang in (90, 210, 330):
        a = math.radians(ang)
        cy, cz = 29.0 * math.cos(a), 29.0 * math.sin(a)
        ty, tz = -math.sin(a), math.cos(a)
        L = 3.0 + c.m3 / 2
        P.slot([x0 - EPS, 0, H], [0, 1, 0], [0, 0, 1], (cy - ty * L, cz - tz * L), (cy + ty * L, cz + tz * L),
               c.m3, 7 + 2 * EPS)
    return P


def sensor_carrier(c: Ctx, name):
    H = c.H
    s = sensor_dims(c)
    u0 = s["xz1"] + 7.0
    u1 = u0 + 8.0
    P = Part(name, color="#2b2f36", material="PETG (black)", infill="40 % gyroid, 4 walls",
             orientation="standing on the foot", notes="Y focus: foot slots, focus stop push screw")
    fx0, fx1 = u0 - 12.0, u1 + 22.0
    foot(P, c, fx0, fx1, slots=[(u1 + 4.0, fx1 - 2.0)])
    P.box([u0, -40, c.tf], [u1, 40, H + 40])
    rib(P, c, u1, fx1 - 0.5, c.tf + 24)
    P.cyl([u0 - EPS, 0, H], [1, 0, 0], 40.4, 8 + 2 * EPS, op="cut")
    for ang in (90, 210, 330):
        a = math.radians(ang)
        insert_hole(P, c, [u0, 29.0 * math.cos(a), H + 29.0 * math.sin(a)], [1, 0, 0])
    return P, fx1


def mask_clip(c: Ctx, name):
    """Holds the field-mask stencil (slot over the pixel row) on the sensor window."""
    H = c.H
    s = sensor_dims(c)
    P = Part(name, color="#30343b", material="PETG (black)", infill="100 %", orientation="front face down",
             notes=f"window {c.mask_l + 2:g} x 4 mm; the mask stencil lies on the package glass")
    x0 = s["pkg0"] - c.ts - 1.5
    x1 = s["pkg1"] - 0.6
    P.box([x0, -s["pw"] / 2 - 2.0, H - s["pl"] / 2 - 2.0], [x1, s["pw"] / 2 + 2.0, H + s["pl"] / 2 + 2.0])
    P.box([x0 + 1.5, -s["pw"] / 2 - 0.15, H - s["pl"] / 2 - 0.15], [x1 + EPS, s["pw"] / 2 + 0.15, H + s["pl"] / 2 + 0.15],
          op="cut")
    P.box([x0 - EPS, -2.0, H - (c.mask_l + 2) / 2], [x0 + 1.5 + EPS, 2.0, H + (c.mask_l + 2) / 2], op="cut")
    return P


# -------------------------------------------------------------------------------------------
# workpiece stages
# -------------------------------------------------------------------------------------------
def vblock_stage(c: Ctx, name, z_apex):
    P = Part(name, color="#596170", material="PETG", infill="60 %, 4 walls", orientation="standing on the foot",
             notes="two 90 deg V at y = +-15 leave the measured slice y = 0 free; 6x3 magnets under each V")
    foot(P, c, -20, 20, slots=[(-18.5, -14.0), (14.0, 18.5)])
    P.box([-12, -20, c.tf], [12, 20, 20])
    P.box([-16, -20, 20], [16, 20, 28])
    for s in (-1, 1):
        P.box([-16, min(s * 10, s * 20), 28], [16, max(s * 10, s * 20), z_apex + 11])
    P.prism([0, 0, 0], [1, 0, 0], [0, 0, 1], [(-11.6, z_apex + 11.6), (11.6, z_apex + 11.6), (0, z_apex)],
            50, op="cut", symmetric=True)
    for s in (-1, 1):
        P.hole([0, s * 15, z_apex], [0, 0, -1], 6.2, 3.5)
    return P


def centres_base(c: Ctx, name):
    P = Part(name, color="#596170", material="PETG", infill="40 %, 4 walls", orientation="top face down",
             notes="cross plate on the rail; the two centre uprights slide in the x = +-10 slots")
    P.box([-20, -110, 0], [20, 110, 10])
    tw = c.slot_open - 0.6
    for s in (-1, 1):
        P.box([-20, s * c.slot_y - tw / 2, -1.5], [20, s * c.slot_y + tw / 2, 0])
        P.box([-20, min(s * 22, s * 110), -20], [-16, max(s * 22, s * 110), 0])
        P.box([16, min(s * 22, s * 110), -20], [20, max(s * 22, s * 110), 0])
    for sx in (-1, 1):
        for sy in (-1, 1):
            P.thru([sx * 12, sy * c.slot_y, -2 - EPS], [0, 0, 1], c.m4, 12 + 2 * EPS)
            P.slot([0, 0, -EPS], [1, 0, 0], [0, 1, 0], (sx * 10, sy * 30), (sx * 10, sy * 106), c.m4, 10 + 2 * EPS)
    return P


def centres_upright(c: Ctx, name, z_axis):
    P = Part(name, color="#454b55", material="PETG", infill="80 %, 5 walls", orientation="flange down",
             notes="M6 cone-point set screw with 60 deg tip as dead centre, M6 nut in the trap, lock nut")
    P.box([-15, 55, 10], [15, 75, 18])
    P.box([-10, 55, 18], [10, 63, z_axis + 15])
    P.thru([0, 55 - EPS, z_axis], [0, 1, 0], c.m6, 8 + 2 * EPS)
    P.hexagon([0, 63 - 5.0, z_axis], [1, 0, 0], [0, 0, 1], c.nut6 + 0.3, 5.0 + EPS)
    for sx in (-1, 1):
        P.thru([sx * 10, 69, 10 - EPS], [0, 0, 1], c.m4, 8 + 2 * EPS)
    return P


# -------------------------------------------------------------------------------------------
# misc printed
# -------------------------------------------------------------------------------------------
def temp_clip(c: Ctx, name):
    """TMP117 breakout (docs/electronics/design.md sec. 7) pressed onto a cell. The Soldered breakout outline is
    not read: 13 x 13 x 2 mm assumed (unverified), pocket +0.4."""
    P = Part(name, color="#c7c9cc", material="PETG", infill="100 %", orientation="top face down",
             notes="TMP117 breakout (13 x 13 mm assumed) in a pocket on the cell top face with thermal paste, "
                   "one M3 into the cell insert; cable leaves through the side slot")
    P.box([-9, -9, 0], [9, 9, 8])
    P.thru([0, 7.5, -EPS], [0, 0, 1], c.m3, 8 + 2 * EPS)
    P.box([-6.7, -6.7, -EPS], [6.7, 6.7, 2.6], op="cut")
    P.box([-9 - EPS, -2.5, 0.5], [-6.0, 2.5, 3.5], op="cut")
    return P


def cover(c: Ctx, name, x0, x1, wall0=None, wall1=None, wi=52.0, zt=122.0, t=2.5, cable=False):
    """Inverted-U light-tight cover standing on the bench beside the rail.
    wall0/wall1: None (open end) or the side of the square opening in the end wall
    (0 = solid wall)."""
    P = Part(name, color="#1d2025", opacity=1.0, material="PETG (black)", infill="15 %, 3 walls",
             orientation="upside down (top face on the bed), no supports",
             notes="black felt or foam strip along the bottom edges; overlapping joints between segments")
    zb = -c.rh
    P.box([x0, -wi - t, zb], [x1, wi + t, zt + t])
    P.box([x0 + (t if wall0 is not None else -EPS), -wi, zb - EPS],
          [x1 - (t if wall1 is not None else -EPS), wi, zt], op="cut")
    # the rail and its foot pass through an end wall: notch (sealed with felt)
    for (w, xs) in ((wall0, x0), (wall1, x1 - t)):
        if w is not None:
            P.box([xs - EPS, -c.rw / 2 - 1.5, zb - EPS], [xs + t + EPS, c.rw / 2 + 1.5, c.tf + 1.5], op="cut")
    for (w, xs) in ((wall0, x0), (wall1, x1 - t)):
        if w:
            P.box([xs - EPS, -w / 2, c.tf + 1.5], [xs + t + EPS, w / 2, c.H + w / 2], op="cut")
    if cable:
        xs = x1 - t if wall1 is not None else x0
        P.thru([xs - EPS, 30, 20], [1, 0, 0], 10.0, t + 2 * EPS)
    return P


# -------------------------------------------------------------------------------------------
# bought / reference items (fit only)
# -------------------------------------------------------------------------------------------
def rail_2040(c: Ctx, name, x0, x1):
    P = Part(name, kind="bought", color="#b8bec7", material="aluminium 6060 extrusion 20x40 (B-type slot 6)",
             notes=f"cut to {x1 - x0:.0f} mm; T-slot undercut not modelled")
    P.box([x0, -c.rw / 2, -c.rh], [x1, c.rw / 2, 0])
    for s in (-1, 1):
        P.box([x0 - EPS, s * c.slot_y - c.slot_open / 2, -c.slot_depth], [x1 + EPS, s * c.slot_y + c.slot_open / 2, EPS],
              op="cut")
    return P


def lens_body(c: Ctx, L, name):
    """Plano-convex singlet, convex side +x, curved vertex at x = 0, axis at z = H."""
    P = Part(name, kind="bought", color="#9fd3e6", opacity=0.45, material=f"K9 glass, D{L.D:g} f{L.f:g}",
             notes=f"R = {L.R:.1f} mm (thin lens, n = {L.n}), ET {L.ET:g}, CT {L.CT:.2f}")
    CT, ET, R, r = L.CT, L.ET, L.R, L.D / 2
    rm = r / 2
    xm = -sag(R, rm)
    P.revolve([0, 0, c.H], [1, 0, 0], [0, 0, 1],
              [("line", [(0, 0), (-CT, 0), (-CT, r), (-CT + ET, r)]), ("arc", (-CT + ET, r), (xm, rm), (0, 0))],
              [0, 0, c.H], [1, 0, 0])
    return P


def window_glass(c: Ctx, name, g=None):
    g = c.gap if g is None else g
    P = Part(name, kind="bought", color="#cfe8f0", opacity=0.35, material=f"float glass {c.wg:g}x{c.wg:g}x{c.tg:g}")
    P.box([g - c.tg, -c.wg / 2, c.H - c.wg / 2], [g, c.wg / 2, c.H + c.wg / 2])
    return P


def window_holder(c: Ctx, name):
    """Stand-alone window frame on the rail (receiver side, where L1 sits 87 mm behind the window).
    Part frame: object-side glass face at x = 0, object toward +x (placed turned 180 deg on the receiver
    side); plate behind it, foot and rib to the rail. Takes the same 4 clips / shutter frame as the lens front."""
    H = c.H
    P = Part(name, color="#30343b", material="PETG (black)", infill="40 %, 4 walls",
             orientation="standing on the foot", notes="window 80 x 80 x 2 float glass in the pocket, 4 corner clips "
             "(P1) or the shutter frame (P2) on 4 M3 inserts; foot slots +-5 mm for the object-plane position")
    half = 46.0
    xb = -10.0
    P.box([xb, -half, c.tf + 2.0], [0.0, half, H + half])
    P.box([xb, -20.0, c.tf], [0.0, 20.0, c.tf + 2.5])
    foot(P, c, -30.0, 0.0, slots=[(-27.5, -14.0)])
    rib(P, c, xb, -29.0, c.tf + 16)
    g = c.wg + 2 * c.fit
    P.cyl([xb - EPS, 0, H], [1, 0, 0], 74.0, 10 + 2 * EPS, op="cut")
    P.box([-c.tg, -g / 2, H - g / 2], [EPS, g / 2, H + g / 2], op="cut")
    for sy in (-1, 1):
        for sz in (-1, 1):
            insert_hole(P, c, [0.0, sy * 43.0, H + sz * 43.0], [-1, 0, 0], 5.0)
    return P


def stencil_strip(c: Ctx, name, slot=None):
    P = Part(name, kind="bought", color="#d9dde2", material="stainless stencil",
             notes="laser-cut aperture row; only the outline is modelled")
    P.box([0, -c.strip_l / 2, c.H - c.strip_w / 2], [c.ts, c.strip_l / 2, c.H + c.strip_w / 2])
    return P


def mask_stencil(c: Ctx, name):
    s = sensor_dims(c)
    P = Part(name, kind="bought", color="#d9dde2", material="stainless stencil, 50 um slot",
             notes="field mask: slot along the pixel line")
    P.box([s["pkg0"] - c.ts, -5, c.H - 20], [s["pkg0"], 5, c.H + 20])
    return P


def sensor_board(c: Ctx, name):
    s = sensor_dims(c)
    P = Part(name, kind="bought", color="#2e6b3a", material="TCD1304 module (dimensions unverified)")
    P.box([s["b0"], -s["bw"] / 2, c.H - s["bl"] / 2], [s["b1"], s["bw"] / 2, c.H + s["bl"] / 2])
    P.box([s["pkg0"], -s["pw"] / 2, c.H - s["pl"] / 2], [s["pkg1"], s["pw"] / 2, c.H + s["pl"] / 2])
    for sy in (-1, 1):
        for sz in (-1, 1):
            P.thru([s["b0"] - EPS, sy * s["hw"] / 2, c.H + sz * s["hl"] / 2], [1, 0, 0], 3.2, s["bt"] + 2 * EPS)
    return P


def led_parts(c: Ctx, name):
    """Heatsink + star + dome as one fit body (bought)."""
    hx, hy, hz = V(c.led["heatsink_mm"])
    P = Part(name, kind="bought", color="#8f959c", material="LED star 20 mm on finned heatsink 40x40x20")
    P.box([-34.0 - hz, -hx / 2, c.H - hy / 2], [-34.0, hx / 2, c.H + hy / 2])
    P.cyl([-34.0, 0, c.H], [1, 0, 0], V(c.led["star_mm"]), 1.6)
    P.cyl([-32.4, 0, c.H], [1, 0, 0], 5.0, 2.0)
    return P


def diffuser(c: Ctx, name):
    gap = V(c.led["diffuser_gap_mm"])
    P = Part(name, kind="bought", color="#f3f3ee", opacity=0.8, material="opal PMMA 2 mm")
    P.cyl([-gap - V(c.led["diffuser_t_mm"]), 0, c.H], [1, 0, 0], V(c.led["diffuser_d_mm"]), V(c.led["diffuser_t_mm"]))
    return P


def gauge_pin(c: Ctx, name, d, z_apex, length=50.0):
    zc = z_apex + d / 2 * math.sqrt(2)
    P = Part(name, kind="bought", color="#d0d4d8", material=f"gauge pin D{d:g} (DIN 2269 / ISO 286 class)")
    P.cyl([0, -length / 2, zc], [0, 1, 0], d, length)
    return P, zc


def stepped_shaft(c: Ctx, name, z_axis):
    P = Part(name, kind="bought", color="#d0d4d8", material="steel test shaft (turned)",
             notes="D20 x 30, D12 x 40, D6 x 36 between centres")
    y = -53.0
    for (d, l) in ((20.0, 30.0), (12.0, 40.0), (6.0, 36.0)):
        P.cyl([0, y, z_axis], [0, 1, 0], d, l)
        y += l
    return P


def centre_points(c: Ctx, name, z_axis):
    P = Part(name, kind="bought", color="#a3a7ab", material="2x M6 cone-point set screw")
    for s in (-1, 1):
        y_out = s * 75.0
        y_in = s * 55.0
        lo, hi = min(y_out, y_in), max(y_out, y_in)
        P.cyl([0, lo, z_axis], [0, 1, 0], 6.0, hi - lo)
        P.cone([0, y_in, z_axis], [0, -s, 0], 6.0, 0.6, 2.4)
    return P


# -------------------------------------------------------------------------------------------
# lathe head (P2) specific
# -------------------------------------------------------------------------------------------
def fold_mirror_mount(c: Ctx, name):
    """Fixed 45 deg wall: beam arrives along +x, leaves along +z. Mirror centre (0, H)."""
    H = c.H
    d = np.array([1, 1]) / math.sqrt(2)
    b = np.array([1, -1]) / math.sqrt(2)
    cen = np.array([0.0, H])
    P = Part(name, color="#2b2f36", material="ASA (black)", infill="50 %, 4 walls", orientation="on a cheek (side face)",
             notes="mirror plate on 3 M3 push-pull screws with springs: tip/tilt of the fold")
    foot(P, c, -8.0, 47.0, slots=[(20.0, 30.0)])

    def pt(sd, sb):
        q = cen + d * sd + b * sb
        return (float(q[0]), float(q[1]))
    A, B, B2 = pt(-45, 12), pt(45, 12), pt(45, 18)
    wall = [pt(-45, 12), pt(45, 12), pt(45, 18), pt(-45, 18)]
    P.prism([0, 0, 0], [1, 0, 0], [0, 0, 1], wall, 62.0, symmetric=True)
    for s in (-1, 1):
        cheek = [A, B, B2, (B2[0], c.tf - 0.01), (-8.0, c.tf - 0.01)]
        P.prism([0, s * 28.5, 0], [1, 0, 0], [0, 0, 1], cheek, 5.0, symmetric=True)
    for (sd, y) in ((30.0, 0.0), (-30.0, 18.0), (-30.0, -18.0)):
        q = cen + d * sd + b * 11.0
        P.thru([q[0], y, q[1]], [b[0], 0, b[1]], c.m3, 9.0)
    return P


def fold_mirror_plate(c: Ctx, name):
    H = c.H
    d = np.array([1, 1]) / math.sqrt(2)
    b = np.array([1, -1]) / math.sqrt(2)
    cen = np.array([0.0, H])

    def pt(sd, sb):
        q = cen + d * sd + b * sb
        return (float(q[0]), float(q[1]))
    P = Part(name, color="#596170", material="PETG", infill="80 %", orientation="flat",
             notes="mirror bonded with 3 dots of RTV; 4 mm spring gap to the wall")
    P.prism([0, 0, 0], [1, 0, 0], [0, 0, 1], [pt(-40, 3), pt(40, 3), pt(40, 8), pt(-40, 8)], 50.0, symmetric=True)
    for (sd, y) in ((30.0, 0.0), (-30.0, 18.0), (-30.0, -18.0)):
        q = cen + d * sd + b * 8.0
        P.hole([q[0], y, q[1]], [-b[0], 0, -b[1]], c.ins, 4.5)
    return P


def mirror_glass(c: Ctx, name):
    H = c.H
    w, l, t = V(c.cad["mirror"]["size_mm"])
    d = np.array([1, 1]) / math.sqrt(2)
    b = np.array([1, -1]) / math.sqrt(2)
    cen = np.array([0.0, H])

    def pt(sd, sb):
        q = cen + d * sd + b * sb
        return (float(q[0]), float(q[1]))
    P = Part(name, kind="bought", color="#e8eef2", opacity=0.9, material=f"first-surface mirror {w:g}x{l:g}x{t:g}")
    P.prism([0, 0, 0], [1, 0, 0], [0, 0, 1], [pt(-l / 2, 0), pt(l / 2, 0), pt(l / 2, t), pt(-l / 2, t)], w, symmetric=True)
    return P


def shutter_frame(c: Ctx, name, g=None):
    """Object-side window guard for the lathe head (part frame of the RX front: object at -x).
    Built in the D75 cell frame mirrored so that the object is at +x: face at x = gap."""
    H = c.H
    g = c.gap if g is None else g
    P = Part(name, color="#30343b", material="ASA (black)", infill="40 %, 4 walls", orientation="back face down",
             notes="retains the window (replaces the clips), guides the wiper shutter, air-knife manifold "
                   "along the top: 4 mm push-in fitting, 0.3 mm slit blowing down across the glass")
    P.box([g, -46, H - 46], [g + 4.0, 46, H + 140])
    P.box([g - EPS, -37, H - 37], [g + 4.0 + EPS, 37, H + 37], op="cut")
    # shutter guide channels (blade 2 mm, 84 wide)
    for s in (-1, 1):
        P.box([g + 4.0, min(s * 42.5, s * 46), H - 46], [g + 8.0, max(s * 42.5, s * 46), H + 140])
    # air manifold above the opening, in front of the blade path (blade at x = g+5..g+7)
    P.box([g + 7.5, -42.5, H + 38], [g + 12.5, 42.5, H + 46])
    P.thru([g + 10.0, -42.5 - EPS, H + 43], [0, 1, 0], 4.0, 80.0)
    P.box([g + 7.5 - EPS, -36, H + 37.5], [g + 7.8, 36, H + 41.5], op="cut")
    for sy in (-1, 1):
        for sz in (-1, 1):
            P.thru([g - EPS, sy * 43.0, H + sz * 43.0], [1, 0, 0], c.m3, 4 + 2 * EPS)
    return P


def shutter_blade(c: Ctx, name, open_=True, g=None):
    H = c.H
    g = c.gap if g is None else g
    dz = 86.0 if open_ else 0.0
    P = Part(name, color="#596170", material="PETG", infill="100 %", orientation="flat",
             notes="slides up 86 mm to open (micro servo on the frame top); silicone wiper lip in the lower slot")
    P.box([g + 5.0, -42.0, H - 40 + dz], [g + 7.0, 42.0, H + 44 + dz])
    P.box([g + 5.0 - EPS, -38.0, H - 38 + dz], [g + 7.0 + EPS, 38.0, H - 36 + dz], op="cut")
    return P
