"""Assemblies: P1 bench prototype, P2 lathe head, cast-lens mould.

An assembly is a list of Instances (body name, Part, 3x4 placement, explode offset).
"""
from __future__ import annotations

import json
import math
import os
from dataclasses import dataclass, field

import numpy as np

import parts as pt
from geometry import sag
from parts import V
from sclib import EPS, Part, frame, mat, rotz


@dataclass
class Inst:
    name: str
    part: Part
    M: np.ndarray
    explode: tuple = (0, 0, 0)
    group: str = ""


@dataclass
class Assembly:
    name: str
    insts: list = field(default_factory=list)
    info: dict = field(default_factory=dict)

    def add(self, name, part, M=None, explode=(0, 0, 0), group=""):
        if any(i.name == name for i in self.insts):
            raise ValueError(f"duplicate body {name}")
        self.insts.append(Inst(name, part, mat() if M is None else M, explode, group))

    def names(self, kinds=None, groups=None, exclude_groups=()):
        out = []
        for i in self.insts:
            if kinds and i.part.kind not in kinds:
                continue
            if groups and i.group not in groups:
                continue
            if i.group in exclude_groups:
                continue
            out.append(i.name)
        return out


def T(x=0.0, y=0.0, z=0.0, R=None):
    return mat(R, (x, y, z))


# -------------------------------------------------------------------------------------------
# rail-mounted optical train, shared by P1 and P2
# -------------------------------------------------------------------------------------------
def optical_train(A: Assembly, c: pt.Ctx, place, prefix=""):
    """Add every optical module. place(s, flip) -> 3x4 matrix of a part whose frame origin
    sits at path position s (flip: turned 180 deg about the rail normal)."""
    L = c.lay
    P = prefix
    parts = {}

    def get(key, fn):
        if key not in parts:
            parts[key] = fn()
        return parts[key]

    # transmitter -----------------------------------------------------------------------
    s = L.y_src
    A.add(P + "led_housing", get("led_housing", lambda: pt.led_housing(c, "led_housing")), place(s, False),
          (0, 0, 120), "tx")
    A.add(P + "led_heatsink_star", get("led_parts", lambda: pt.led_parts(c, "led_parts")), place(s, False),
          (-60, 0, 120), "tx")
    A.add(P + "diffuser", get("diffuser", lambda: pt.diffuser(c, "diffuser")), place(s, False), (0, 0, 160), "tx")
    stencil_stage(A, c, place, s, P + "src", get)
    # collimator
    lens75_module(A, c, place, L.y_col, False, P + "col", L.col, get)
    # receiver ---------------------------------------------------------------------------
    # window on its own holder (L1 sits 87 mm behind it), then L1 without a window frame
    Mw = place(L.y_win_rx, True)
    A.add(P + "rx_window_holder", get("whold", lambda: pt.window_holder(c, "window_holder")), Mw, (60, 0, 0), "cell")
    A.add(P + "rx_window", get("glass0", lambda: pt.window_glass(c, "window", g=0.0)), Mw, (90, 0, 0), "cell")
    clip = get("clip", lambda: pt.window_clip(c, "window_clip"))
    k = 0
    for sy in (-1, 1):
        for sz in (-1, 1):
            k += 1
            Mi = Mw @ np.vstack([T(0.0, sy * 43.0, c.H + sz * 43.0), [0, 0, 0, 1]])
            A.add(f"{P}rx_clip{k}", clip, Mi, (110, 0, 0), "cell")
    lens75_module(A, c, place, L.y_L1, True, P + "L1", L.L1, get, window=False)
    stencil_stage(A, c, place, L.y_stop, P + "stop", get, back=True)
    d40 = pt.cell_dims(c, L.L2)
    A.add(P + "L2_cell", get("cell40", lambda: pt.lens_cell(c, L.L2, "lens_cell_40")[0]), place(L.y_L2, False),
          (0, 0, 60), "rx")
    A.add(P + "L2_retainer", get("ret40", lambda: pt.lens_retainer40(c, L.L2, "lens_retainer_40")),
          place(L.y_L2, False), (40, 0, 60), "rx")
    A.add(P + "L2_lens_a", get("lens40", lambda: pt.lens_body(c, L.L2, "lens_40")), place(L.y_L2, False),
          (0, 0, 140), "rx")
    # second element of the pair: turned round, vertex pair_gap behind the first
    A.add(P + "L2_lens_b", get("lens40", lambda: pt.lens_body(c, L.L2, "lens_40")),
          place(L.y_L2 + L.L2.pair_gap, True), (0, 0, 180), "rx")
    s = L.y_img
    A.add(P + "sensor_mask_clip", get("mask_clip", lambda: pt.mask_clip(c, "sensor_mask_clip")), place(s, False),
          (-70, 0, 60), "rx")
    A.add(P + "sensor_mask", get("mask", lambda: pt.mask_stencil(c, "mask")), place(s, False), (-50, 0, 60), "rx")
    A.add(P + "sensor_board", get("board", lambda: pt.sensor_board(c, "board")), place(s, False), (-25, 0, 60), "rx")
    A.add(P + "sensor_xz_plate", get("sxz", lambda: pt.sensor_xz_plate(c, "sensor_xz_plate")), place(s, False),
          (0, 0, 60), "rx")
    A.add(P + "sensor_ring", get("sring", lambda: pt.sensor_ring(c, "sensor_ring")), place(s, False),
          (25, 0, 60), "rx")
    sc, fx1 = pt.sensor_carrier(c, "sensor_carrier")
    A.add(P + "sensor_carrier", get("scar", lambda: sc), place(s, False), (50, 0, 0), "rx")
    A.add(P + "sensor_focus_stop", get("fstop", lambda: pt.focus_stop(c, "focus_stop")), place(s + fx1 + 4.0, False),
          (90, 0, 0), "rx")
    return parts, fx1


def stencil_stage(A, c, place, s, P, get, back=False):
    A.add(P + "_carrier", get("scarrier", lambda: pt.stencil_carrier(c, "stencil_carrier")), place(s, False),
          (0, 0, 0), "stage")
    A.add(P + "_plate", get("splate", lambda: pt.stencil_plate(c, "stencil_plate")), place(s, False),
          (-25, 0, 40), "stage")
    A.add(P + "_stencil", get("strip", lambda: pt.stencil_strip(c, "stencil_strip")), place(s, False),
          (-45, 0, 40), "stage")
    A.add(P + "_clamp", get("sclamp", lambda: pt.stencil_clamp(c, "stencil_clamp")), place(s, False),
          (-65, 0, 40), "stage")
    # focus stop behind the stage; `back` puts it on the -x side (pushes towards +x) where the
    # +x side is taken by the next module's foot
    if back:
        A.add(P + "_focus_stop", get("fstop", lambda: pt.focus_stop(c, "focus_stop")), place(s - 17.0, True),
              (-40, 0, 0), "stage")
    else:
        A.add(P + "_focus_stop", get("fstop", lambda: pt.focus_stop(c, "focus_stop")), place(s + 40.0, False),
              (40, 0, 0), "stage")


def lens75_module(A, c, place, s, flip, P, L, get, window=True):
    """D75 cell + retainer/window frame + window + 4 clips. Object side at part +x."""
    sgn = -1 if flip else 1
    M = place(s, flip)
    cell, d = get("cell75", lambda: pt.lens_cell(c, L, "lens_cell_75"))
    A.add(P + "_cell", cell, M, (0, 0, 0), "cell")
    key = "front75" if window else "front75n"
    front, fd = get(key, lambda: pt.lens_front75(c, L, "lens_front_75" if window else "lens_retainer_75", window))
    A.add(P + "_front", front, M, (sgn * 40, 0, 0), "cell")
    A.add(P + "_lens", get("lens75", lambda: pt.lens_body(c, L, "lens_75")), M, (sgn * 20, 0, 150), "cell")
    if not window:
        A.info.setdefault("cells", {})[P] = dict(d, front=fd)
        return
    A.add(P + "_window", get("glass", lambda: pt.window_glass(c, "window")), M, (sgn * 70, 0, 0), "cell")
    clip = get("clip", lambda: pt.window_clip(c, "window_clip"))
    k = 0
    for sy in (-1, 1):
        for sz in (-1, 1):
            k += 1
            Mi = M @ np.vstack([T(c.gap, sy * 43.0, c.H + sz * 43.0), [0, 0, 0, 1]])
            A.add(f"{P}_clip{k}", clip, Mi, (sgn * 90, 0, 0), "cell")
    A.info.setdefault("cells", {})[P] = dict(d, front=fd)


# -------------------------------------------------------------------------------------------
# P1 bench
# -------------------------------------------------------------------------------------------
def beam_parts(c: pt.Ctx, place_h, prefix="beam_"):
    """Optical envelopes in the bench frame (straight path)."""
    L = c.lay
    H = c.H
    out = []

    def mk(n):
        return Part(prefix + n, kind="beam", color="#38c172", opacity=0.30, material="beam envelope")
    p = mk("tx_cone")
    p.cone([L.y_src, 0, H], [1, 0, 0], L.src_ap[0], L.col.CA, L.y_col - L.y_src)
    out.append(p)
    p = mk("object")
    p.cyl([L.y_col, 0, H], [1, 0, 0], L.col.CA, L.y_L1 - L.y_col)
    out.append(p)
    fld = L.field[1] - L.field[0]
    d_l1 = fld + 2 * L.na * L.y_L1 + 1.0
    d_stop = max(L.stop) + 0.1
    d_l2 = fld * abs(L.m) + 1.0
    p = mk("rx_l1_stop")
    p.cone([L.y_L1, 0, H], [1, 0, 0], d_l1, d_stop, L.y_stop - L.y_L1)
    out.append(p)
    p = mk("rx_stop_l2")
    p.cone([L.y_stop, 0, H], [1, 0, 0], d_stop, d_l2, L.y_L2 - L.y_stop)
    out.append(p)
    s = pt.sensor_dims(c)
    p = mk("rx_image")
    y_end = L.y_img + s["pkg0"] - c.ts - 0.01
    p.box([L.y_L2, -1.0, H - d_l2 / 2], [y_end, 1.0, H + d_l2 / 2])
    out.append(p)
    return out, dict(d_l1=d_l1, d_stop=d_stop, d_l2=d_l2)


def p1_bench(c: pt.Ctx, variant="vblock"):
    L = c.lay
    A = Assembly("p1_bench" if variant == "vblock" else "p1_bench_centres")

    def place(s, flip):
        return T(s, R=rotz(180) if flip else None)

    parts, fx1 = optical_train(A, c, place)
    # rail
    x0 = L.y_src - 60.0 - V(c.cad["bench"]["rail_margin_mm"]) / 2
    x1 = L.y_img + fx1 + 4.0 + 12.0 + V(c.cad["bench"]["rail_margin_mm"]) / 2
    x0, x1 = math.floor(x0 / 5) * 5, math.ceil(x1 / 5) * 5
    A.add("rail_2040", pt.rail_2040(c, "rail_2040", x0, x1), group="rail")
    A.info["rail"] = (x0, x1)
    # workpiece stage
    z_obj = c.H - L.axis_X
    A.info["z_obj"] = z_obj
    if variant == "vblock":
        z_apex = z_obj - 2.0
        A.add("vblock_stage", pt.vblock_stage(c, "vblock_stage", z_apex), explode=(0, 0, -40), group="stage_wp")
        pin, zc = pt.gauge_pin(c, "pin", 10.0, z_apex)
        A.add("gauge_pin_d10", pin, explode=(0, 0, 80), group="workpiece")
        A.info["pin_centre_z"] = zc
    else:
        A.add("centres_base", pt.centres_base(c, "centres_base"), group="stage_wp")
        up = pt.centres_upright(c, "centres_upright", z_obj)
        A.add("centres_upright_a", up, group="stage_wp")
        A.add("centres_upright_b", up, T(R=rotz(180)), group="stage_wp")
        A.add("centre_points", pt.centre_points(c, "centre_points", z_obj), group="workpiece")
        A.add("stepped_shaft", pt.stepped_shaft(c, "stepped_shaft", z_obj), group="workpiece")
    # temperature clips on the collimator and L1 cells
    tc = pt.temp_clip(c, "temp_clip")
    for nm, s, flip in (("col", L.y_col, False), ("L1", L.y_L1, True)):
        d = pt.cell_dims(c, L.col)
        xm = d["x_face"] - 8.0
        M = place(s, flip) @ np.vstack([T(xm, -20.0 - 7.5, d["top"]), [0, 0, 0, 1]])
        A.add(f"temp_clip_{nm}", tc, M, (0, 0, 60), "misc")
    # covers
    d = pt.cell_dims(c, L.col)
    xw_tx = L.y_col + d["x_face"] + 3.0 + 0.2         # TX end wall, inner face side
    t = 2.5
    xe_tx = xw_tx + t
    xe_rx = 66.5                                       # rx end wall inside the window holder plate (62..72)
    A.add("cover_tx", pt.cover(c, "cover_tx", x0 - 3.0, xe_tx, wall0=0, wall1=93.0, cable=True),
          explode=(0, 0, 230), group="cover")
    xm = (xe_rx + x1 + 3.0) / 2
    A.add("cover_rx_a", pt.cover(c, "cover_rx_a", xe_rx, xm, wall0=93.0, wall1=None), explode=(0, 0, 230),
          group="cover")
    A.add("cover_rx_b", pt.cover(c, "cover_rx_b", xm, x1 + 3.0, wall0=None, wall1=0, cable=True),
          explode=(0, 0, 230), group="cover")
    if variant == "vblock":
        A.add("sample_hood", pt.cover(c, "sample_hood", xe_tx, xe_rx, wall0=None, wall1=None),
              explode=(0, 0, 300), group="cover")
    beams, bd = beam_parts(c, place)
    for b in beams:
        A.add(b.name, b, group="beam")
    A.info["beam"] = bd
    return A


# -------------------------------------------------------------------------------------------
# P2 lathe head
# -------------------------------------------------------------------------------------------
def lathe_frames(c: pt.Ctx):
    """World of the lathe drawings: (x, y, z) = (X_m, Z_m, -Y_m) of the ModuLathe manifest
    frame (ISO 841: Z along the spindle towards the tailstock, X towards the cross slide,
    -Y up), carriage at its manifest rest pose."""
    L = c.lay
    zb = V(c.cad["lathe"]["beam_plane_z_mm"])
    yft = V(c.cad["lathe"]["fold_y_tx_mm"])
    yfr = V(c.cad["lathe"]["fold_y_rx_mm"])
    z_ax = L.axis_X                     # optical axis height above the spindle axis
    z_rail = z_ax - c.H                 # rail top in world z
    return dict(zb=zb, yf_tx=yft, yf_rx=yfr, z_ax=z_ax, z_rail=z_rail, x_col_tx=yft + c.H, x_col_rx=yfr + c.H)


def p2_head(c: pt.Ctx, with_beam=True):
    L = c.lay
    F = lathe_frames(c)
    zb, z_ax, z_rail = F["zb"], F["z_ax"], F["z_rail"]
    yft, yfr, xct, xcr = F["yf_tx"], F["yf_rx"], F["x_col_tx"], F["x_col_rx"]
    A = Assembly("p2_lathe_head")
    A.info["frames"] = F
    Rrx = frame((0, 0, 1), (0, 1, 0), (-1, 0, 0))
    Rtx = frame((0, 0, -1), (0, 1, 0), (1, 0, 0))

    def place(s, flip):
        if -yft <= s <= yfr:                     # horizontal arms on the head plates
            return T(s, zb, z_rail, R=rotz(180) if flip else None)
        if s > yfr:                              # receiver column
            return mat(Rrx @ rotz(180) if flip else Rrx, (xcr, zb, z_ax + (s - yfr)))
        return mat(Rtx @ rotz(180) if flip else Rtx, (-xct, zb, z_ax + (-yft - s)))   # transmitter column

    parts, fx1 = optical_train(A, c, place, prefix="")
    # fold mirrors
    fm = pt.fold_mirror_mount(c, "fold_mirror_mount")
    fp = pt.fold_mirror_plate(c, "fold_mirror_plate")
    mg = pt.mirror_glass(c, "mirror")
    for nm, s, flip in (("rx", yfr, False), ("tx", -yft, True)):
        M = T(s, zb, z_rail, R=rotz(180) if flip else None)
        A.add(f"fold_{nm}_mount", fm, M, group="fold")
        A.add(f"fold_{nm}_plate", fp, M, group="fold")
        A.add(f"fold_{nm}_mirror", mg, M, group="fold")
    # shutters / air knives in front of both windows (tx: on the collimator front; rx: on the window holder)
    sf = pt.shutter_frame(c, "shutter_frame")
    sb = pt.shutter_blade(c, "shutter_blade", open_=True)
    sf0 = pt.shutter_frame(c, "shutter_frame_rx", g=0.0)
    sb0 = pt.shutter_blade(c, "shutter_blade_rx", open_=True, g=0.0)
    A.add("shutter_col_frame", sf, place(L.y_col, False), group="shutter")
    A.add("shutter_col_blade", sb, place(L.y_col, False), group="shutter")
    A.add("shutter_rx_frame", sf0, place(L.y_win_rx, True), group="shutter")
    A.add("shutter_rx_blade", sb0, place(L.y_win_rx, True), group="shutter")
    # temperature sensor clips on the collimator and L1 cells
    tc = pt.temp_clip(c, "temp_clip")
    dd = pt.cell_dims(c, L.col)
    for nm, s, flip in (("col", L.y_col, False), ("L1", L.y_L1, True)):
        Mt = place(s, flip) @ np.vstack([T(dd["x_face"] - 8.0, -27.5, dd["top"]), [0, 0, 0, 1]])
        A.add(f"temp_clip_{nm}", tc, Mt, (0, 0, 60), "misc")
    # the P2 window is retained by the shutter frame: drop the bench clips
    import re
    A.insts = [i for i in A.insts if not re.search(r"clip\d$", i.name)]
    # rails and columns (2040)
    rx_rail = pt.rail_2040(c, "rail_h_rx", 57.0, xcr - 1.0)
    tx_rail = pt.rail_2040(c, "rail_h_tx", -(xct - 1.0), -57.0)
    A.add("rail_h_rx", rx_rail, T(0, zb, z_rail), group="frame")
    A.add("rail_h_tx", tx_rail, T(0, zb, z_rail), group="frame")
    plate_top = z_rail - c.rh
    s0_rx = yfr + (plate_top - z_ax)
    s1_rx = L.y_img + fx1 + 4.0 + 12.0 + 3.0
    A.add("column_rx", pt.rail_2040(c, "column_rx", s0_rx, s1_rx), mat(Rrx, (xcr, zb, z_ax - yfr)), group="frame")
    s0_tx = -yft - (plate_top - z_ax)
    s1_tx = L.y_src - 63.0
    A.add("column_tx", pt.rail_2040(c, "column_tx", s1_tx, s0_tx), mat(Rtx, (-xct, zb, z_ax - yft)), group="frame")
    A.info["column_len"] = dict(rx=s1_rx - s0_rx, tx=s0_tx - s1_tx)
    A.info["rail_h_len"] = dict(rx=xcr - 1.0 - 57.0, tx=xct - 1.0 - 57.0)
    # head plates and saddle brackets (aluminium)
    for sgn, nm in ((1, "rx"), (-1, "tx")):
        A.add(f"head_plate_{nm}", head_plate(c, f"head_plate_{nm}", sgn, F), group="frame")
        A.add(f"saddle_bracket_{nm}", saddle_bracket(c, f"saddle_bracket_{nm}", sgn, F), group="frame")
    # covers
    zt_rx = z_ax + (s1_rx - yfr) + 3.0
    zt_tx = z_ax + (-yft - s1_tx) + 3.0
    A.add("head_cover_rx", head_cover(c, "head_cover_rx", 1, F, zt_rx), group="cover")
    A.add("head_cover_tx", head_cover(c, "head_cover_tx", -1, F, zt_tx), group="cover")
    A.info["cover_top"] = dict(rx=zt_rx + 2.5, tx=zt_tx + 2.5)
    if with_beam:
        for b in p2_beams(c, F):
            A.add(b.name, b, group="beam")
    return A


def head_plate(c, name, sgn, F):
    P = Part(name, kind="machined", color="#aab2bd", material="aluminium 5083 plate 10 mm",
             notes="carries the arm rail and the column; 2x M5 onto the saddle bracket")
    zb = F["zb"]
    z1 = F["z_rail"] - c.rh
    xfar = F["x_col_rx" if sgn > 0 else "x_col_tx"] + 25.0
    xa, xb = sorted((sgn * 55.0, sgn * xfar))
    P.box([xa, zb - 52.0, z1 - 10.0], [xb, 110.0, z1])
    for y in (92.0, 104.0):
        P.thru([sgn * 103.0, y, z1 - 10.0 - EPS], [0, 0, 1], c.m5, 10 + 2 * EPS)
    return P


def saddle_bracket(c, name, sgn, F):
    """L-plate bolted to the side face of the carriage (MiddlePlate, X = +-90) through an
    8 mm spacer that replaces the bellows guard; it rises behind the cross slide's
    swept volume (Z > 83.5) to the head plate."""
    P = Part(name, kind="machined", color="#8e98a5", material="aluminium 5083 plate 10 mm + 8 mm spacer",
             notes="2x M5 into new tapped holes in the MiddlePlate side face (to be drilled; unverified)")
    z_top = F["z_rail"] - c.rh - 10.0          # head plate underside
    x0, x1 = sorted((sgn * 98.0, sgn * 108.0))
    # lower leg (Y_m 125..160), upper leg (Z 86..110)
    P.box([x0, 35.0, -160.0], [x1, 110.0, -125.0])
    P.box([x0, 86.0, -125.0], [x1, 110.0, z_top])
    s0, s1 = sorted((sgn * 90.0, sgn * 98.0))
    P.box([s0, 40.0, -140.0], [s1, 75.0, -125.0])
    for y in (47.0, 68.0):
        P.thru([sgn * 89.0 if sgn > 0 else -109.0, y, -132.5], [1, 0, 0], c.m5, 20.0)
    for y in (92.0, 104.0):
        P.hole([sgn * 103.0, y, z_top], [0, 0, -1], 4.2, 12.0)
    return P


def head_cover(c, name, sgn, F, z_top, t=2.5):
    zb = F["zb"]
    wi = 50.0
    z0 = F["z_rail"] - c.rh
    x_end = 68.0
    P = Part(name, color="#1d2025", opacity=1.0, material="ASA (black), or 1 mm aluminium sheet",
             infill="15 %, 3 walls", orientation="print in segments <= 250 mm (split lines at the rail joints)",
             notes="light and chip shield; window end wall with a 93 mm opening around the cell front")
    xfar = F["x_col_rx" if sgn > 0 else "x_col_tx"] + 25.0
    xa, xb = sorted((sgn * x_end, sgn * xfar))
    ta, tb = sorted((sgn * x_end, sgn * xfar))
    arm_top = 78.0
    P.box([xa, zb - wi - t, z0], [xb, zb + wi + t, arm_top + t])
    P.box([ta, zb - wi - t, arm_top], [tb, zb + wi + t, z_top + t])
    ia, ib = sorted((sgn * (x_end + t), sgn * (xfar - t)))
    P.box([ia, zb - wi, z0 - EPS], [ib, zb + wi, arm_top], op="cut")
    ja, jb = sorted((sgn * (x_end + t), sgn * (xfar - t)))
    P.box([ja, zb - wi, arm_top - EPS], [jb, zb + wi, z_top], op="cut")
    w = 93.0
    xw0, xw1 = sorted((sgn * (x_end - EPS), sgn * (x_end + t + EPS)))
    P.box([xw0, zb - w / 2, F["z_rail"] + c.tf + 1.5], [xw1, zb + w / 2, F["z_ax"] + w / 2], op="cut")
    # the arm rail and the cell foot pass through the end wall: notch (felt seal)
    P.box([xw0, zb - c.rw / 2 - 1.5, z0 - EPS], [xw1, zb + c.rw / 2 + 1.5, F["z_rail"] + c.tf + 1.5], op="cut")
    return P


def p2_beams(c, F, prefix="beam_"):
    """Beam envelopes of the folded path in the lathe world frame."""
    L = c.lay
    zb, z_ax = F["zb"], F["z_ax"]
    yft, yfr = F["yf_tx"], F["yf_rx"]
    fld = L.field[1] - L.field[0]
    d_l1 = fld + 2 * L.na * L.y_L1 + 1.0
    d_stop = max(L.stop) + 0.1
    d_l2 = fld * abs(L.m) + 1.0
    out = []

    def mk(n):
        return Part(prefix + n, kind="beam", color="#38c172", opacity=0.30, material="beam envelope")

    def dia(y):  # TX cone diameter at path position y
        return L.src_ap[0] + (L.col.CA - L.src_ap[0]) * (y - L.y_src) / (L.y_col - L.y_src)
    def behind(p, sgn):
        yf = yfr if sgn > 0 else yft
        """Cut the part of an envelope lying behind the 45 deg fold mirror at (sgn*yf, z_ax)."""
        R = 400.0
        cx = sgn * yf
        tri = [(cx - R, z_ax - R), (cx + R, z_ax + R), (cx + R, z_ax - R)] if sgn > 0 else \
              [(cx - R, z_ax + R), (cx + R, z_ax - R), (cx - R, z_ax - R)]
        p.prism([0, zb, 0], [1, 0, 0], [0, 0, 1], tri, 200.0, op="cut", symmetric=True)
    p = mk("tx_vertical")
    p.cone([-yft, zb, z_ax + (-yft - L.y_src)], [0, 0, -1], L.src_ap[0], dia(-yft), -yft - L.y_src)
    behind(p, -1)
    out.append(p)
    p = mk("tx_horizontal")
    p.cone([-yft, zb, z_ax], [1, 0, 0], dia(-yft), L.col.CA, L.y_col + yft)
    behind(p, -1)
    out.append(p)
    p = mk("object")
    p.cyl([L.y_col, zb, z_ax], [1, 0, 0], L.col.CA, L.y_L1 - L.y_col)
    out.append(p)

    def drx(y):
        return d_l1 + (d_stop - d_l1) * (y - L.y_L1) / (L.y_stop - L.y_L1)
    p = mk("rx_horizontal")
    p.cone([L.y_L1, zb, z_ax], [1, 0, 0], d_l1, drx(yfr), yfr - L.y_L1)
    behind(p, 1)
    out.append(p)
    p = mk("rx_vertical")
    p.cone([yfr, zb, z_ax], [0, 0, 1], drx(yfr), d_stop, L.y_stop - yfr)
    behind(p, 1)
    out.append(p)
    p = mk("rx_stop_l2")
    p.cone([yfr, zb, z_ax + L.y_stop - yfr], [0, 0, 1], d_stop, d_l2, L.y_L2 - L.y_stop)
    out.append(p)
    s = pt.sensor_dims(c)
    y_end = L.y_img + s["pkg0"] - c.ts - 0.01
    p = mk("rx_image")
    p.box([yfr - d_l2 / 2, zb - 1.0, z_ax + L.y_L2 - yfr], [yfr + d_l2 / 2, zb + 1.0, z_ax + y_end - yfr])
    out.append(p)
    return out


# -------------------------------------------------------------------------------------------
# lathe envelope (bounding boxes of the ModuLathe v2 parts, no third-party geometry)
# -------------------------------------------------------------------------------------------
LATHE_KEEP = [
    "Head", "Bed780", "RailHGR20_600", "RailHGR20_601", "MiddlePlate", "HGH20CA", "HGH20CA001", "HGH20CA002",
    "HGH20CA003", "HGW15CC", "HGW15CC001", "HGW15CC002", "HGW15CC003", "RailHGR15_300", "RailHGR15_301",
    "TopPlate", "Toolpost60", "ToolParting20", "TurningToolSDJCR2020K11", "TopPlateGuardLong1",
    "TopPlateGuardLong2", "TopPlateGuardShort1", "TopPlateGuardShort2", "HM10_57", "NEMA23_X", "SFU1204_X", "BF10",
    "BallNut1204", "BallNutMount2M5", "DSG16H_", "DFU1605Nut", "MiddlePlateBellow1", "MiddlePlateBellow002",
    "Tailstock100", "TailstockPlate", "TailstockQuill", "LiveCentreMT2", "TailstockHandwheel", "HGH20CA004",
    "HGH20CA005", "HGH20CA006", "HGH20CA007", "RearStop", "Spindle125_50_45",
]
ROUND = {"TailstockQuill", "LiveCentreMT2", "TailstockHandwheel", "Spindle125_50_45"}
# replaced by the saddle bracket spacer
DROPPED = ["MiddlePlateGuard1", "MiddlePlateGuard2"]


def lathe_envelope(c, manifest_path, cache_path):
    """Boxes from the manifest's per-instance bounds; cached in cad/gen so the build runs
    without the linuxcnc-lathe-sim checkout."""
    if os.path.exists(manifest_path):
        m = json.load(open(manifest_path))
        rows = []
        for i in m["instances"]:
            if i["label"] in LATHE_KEEP:
                rows.append(dict(label=i["label"], group=i["group"], min=[round(v, 2) for v in i["min"]],
                                 max=[round(v, 2) for v in i["max"]]))
        with open(cache_path, "w") as f:
            json.dump({"source": "linuxcnc-lathe-sim models/step/modulathe_v2/manifest.json (bounding boxes "
                                 "only; ModuLathe by Maxim Kachurovskiy, MIT)",
                       "chuck": "ModuLathe's VEVOR 125 chuck: D125 body, jaw tops 83.3 above its back face, "
                                "mounted on the spindle nose at Z -80.3 (jaws open beyond D125 not modelled)",
                       "dropped": DROPPED, "instances": rows}, f, indent=1)
    data = json.load(open(cache_path))
    return data["instances"]


def lathe_parts(c, rows):
    out = []
    for r in rows:
        mn, mx = r["min"], r["max"]
        name = "lathe_" + r["label"].strip("_").replace(" ", "_")
        P = Part(name, kind="lathe", color="#9aa0a8", opacity=0.55, material="ModuLathe v2 envelope")
        # world (x, y, z) = (X, Z, -Y)
        lo = [mn[0], mn[2], -mx[1]]
        hi = [mx[0], mx[2], -mn[1]]
        if r["label"] in ROUND:
            rad = (mx[0] - mn[0]) / 2
            P.cyl([(mn[0] + mx[0]) / 2, mn[2], -(mn[1] + mx[1]) / 2], [0, 1, 0], 2 * rad, mx[2] - mn[2])
        else:
            P.box(lo, hi)
        out.append((P, r["group"]))
    ch = Part("lathe_chuck125", kind="lathe", color="#7d838b", opacity=0.6, material="chuck D125")
    ch.cyl([0, -80.3, 0], [0, 1, 0], 125.0, 83.3)
    out.append((ch, "spindle"))
    return out


# -------------------------------------------------------------------------------------------
# cast-lens mould
# -------------------------------------------------------------------------------------------
def mould(c: pt.Ctx):
    mc = c.cad["mould"]
    n = V(mc["epoxy_index"])
    f = c.lay.L1.f
    R = f * (n - 1.0)
    sw, sh = V(mc["strip_mm"])
    e_min = V(mc["edge_min_mm"])
    gx, gy, gt = V(mc["glass_mm"])
    Dm = V(mc["master_d_mm"])
    r_corner = math.hypot(sw / 2, sh / 2)
    CT = e_min + sag(R, r_corner)
    r_dish = 40.0
    z_rim = 22.0
    z_v = z_rim - sag(R, r_dish)
    z_g = z_v + CT
    A = Assembly("mould")
    A.info.update(R=R, CT=CT, z_v=z_v, z_g=z_g, z_rim=z_rim, n=n, strip=(sw, sh), r_corner=r_corner,
                  shim=z_g - z_rim, sag_corner=sag(R, r_corner))
    # carrier
    P = Part("mould_carrier", color="#596170", material="PETG", infill="60 %, 4 walls", orientation="base down",
             notes="pocket for the master disc on 3 M4 levelling screws; 2 clamp posts")
    P.box([-75, -35, 0], [75, 35, 12])
    P.cyl([0, 0, 4.0], [0, 0, 1], Dm + 0.6, 8.0 + EPS, op="cut")
    for k in range(3):
        a = math.radians(90 + 120 * k)
        P.thru([30 * math.cos(a), 30 * math.sin(a), -EPS], [0, 0, 1], c.ins, 4.0 + 2 * EPS)
    for s in (-1, 1):
        P.box([s * 62 - 8, -10, 12], [s * 62 + 8, 10, z_g + gt - 3.0])
        P.hole([s * 62, 0, z_g + gt - 3.0], [0, 0, -1], c.ins, 10.0)
    A.add("mould_carrier", P, explode=(0, 0, -40))
    # master (replaceable)
    M = Part("mould_master", kind="bought", color="#c8ccd2", material=f"concave master R{R:.1f} (glass PCV, turned + "
             "polished aluminium, or a silicone replica of a convex master)")
    M.cyl([0, 0, 4.0], [0, 0, 1], Dm, z_rim - 4.0)
    M.sphere([0, 0, z_v + R], R, op="cut")
    A.add("mould_master", M, explode=(0, 0, -15))
    # dam insert: follows the sphere at its bottom, strip window, vents
    D = Part("mould_dam", color="#e0a030", material="PP or PETG + release agent", infill="100 %",
             orientation="top face down", notes="sits in the dish (spherical bottom printed to R, sealed with a "
                                                "film of silicone grease); strip window; 2 vent grooves")
    D.cyl([0, 0, z_v - 0.01], [0, 0, 1], 2 * r_dish - 0.6, z_g - z_v)
    D.sphere([0, 0, z_v + R], R, op="intersect")
    D.box([-sw / 2, -sh / 2, z_v - 1], [sw / 2, sh / 2, z_g + 1], op="cut")
    for s in (-1, 1):
        xa, xb = sorted((s * (sw / 2 - 2.0), s * 41.0))
        D.box([xa, -1.0, z_g - 0.6], [xb, 1.0, z_g + EPS], op="cut")
    A.add("mould_dam", D, explode=(0, 0, 25))
    # cast lens (product)
    Lp = Part("cast_lens", kind="bought", color="#f2d27a", opacity=0.6, material=f"cast epoxy n={n}",
              notes=f"strip {sw:g} x {sh:g}, R {R:.1f}, CT {CT:.2f}")
    Lp.revolve([0, 0, 0], [1, 0, 0], [0, 0, 1],
               [("line", [(0, z_v), (0, z_g), (r_dish - 1, z_g), (r_dish - 1, z_v + sag(R, r_dish - 1))]),
                ("arc", (r_dish - 1, z_v + sag(R, r_dish - 1)), ((r_dish - 1) / 2, z_v + sag(R, (r_dish - 1) / 2)),
                 (0, z_v))], [0, 0, 0], [0, 0, 1])
    Lp.box([-sw / 2, -sh / 2, z_v - 1], [sw / 2, sh / 2, z_g + 1], op="intersect")
    A.add("cast_lens", Lp, explode=(0, 0, 55))
    G = Part("mould_glass", kind="bought", color="#cfe8f0", opacity=0.35,
             material=f"float glass {gx:g}x{gy:g}x{gt:g}, silane / wax release")
    G.box([-gx / 2, -gy / 2, z_g], [gx / 2, gy / 2, z_g + gt])
    A.add("mould_glass", G, explode=(0, 0, 85))
    S = Part("mould_shims", kind="bought", color="#a3a7ab", material=f"3 shims {z_g - z_rim:.2f} mm on the rim")
    for k in range(3):
        a = math.radians(90 + 120 * k)
        S.cyl([43.0 * math.cos(a), 43.0 * math.sin(a), z_rim], [0, 0, 1], 5.0, z_g - z_rim)
    A.add("mould_shims", S, explode=(0, 0, 70))
    K = Part("mould_clamp", color="#454b55", material="PETG", infill="60 %", orientation="flat",
             notes="presses the glass onto the shims through 2 compression springs (M4 x 30)")
    K.box([-72, -8, z_g + gt], [72, 8, z_g + gt + 6])
    K.box([-20, -8 - EPS, z_g + gt - EPS], [20, 8 + EPS, z_g + gt + 2], op="cut")
    for s in (-1, 1):
        K.thru([s * 62, 0, z_g + gt - EPS], [0, 0, 1], c.m4, 6 + 2 * EPS)
    A.add("mould_clamp", K, explode=(0, 0, 115))
    return A
