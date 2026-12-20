#!/usr/bin/env python3
"""IntuiSCAN TLS-1 stencil generator: one table of apertures -> Gerber RS-274X + PNG preview.

Writes (relative to this file):
  out/intuiscan-tls1-stencil.GTP   paste layer (the apertures JLCPCB laser-cuts)
  out/intuiscan-tls1-stencil.GKO   board outline (foil size, JLCPCB "customized size")
  out/apertures.csv                every aperture with its nominal size and position
  out/intuiscan-tls1-stencil-gerber.zip   the two layers, ready to upload
  ../docs/figures/stencil/stencil-preview.png   rendered preview (needs matplotlib)

Format reference: Ucamco, "The Gerber Layer Format Specification", rev. 2023.08
(extended Gerber, RS-274X): %FSLAX46Y46*% coordinate format, %MOMM*% units,
%ADD..R,wxh*% rectangle and %ADD..C,d*% circle apertures, D03 flash, D01/D02 draw/move,
X2 file attributes %TF...*%, end of file M02.

Coordinates: stencil plane, x to the right, y up, origin at the lower-left foil corner, mm.
Each optical part is a strip (STRIP_LEN x STRIP_H) held to the foil by perforation
bridges; snap the bridges to take one strip out. Aperture "w" is the width across the
strip (x), "h" the height (y). When a strip is mounted in the head, its x axis is the
radial direction X of the scanner (source and stop) or the pixel-row direction
(field mask); see docs/bom/stencil.md.

All sizes come from the tables below; nothing else in the file holds a dimension.
"""
from __future__ import annotations

import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
FIG = os.path.join(HERE, "..", "docs", "figures", "stencil")

# --------------------------------------------------------------------------------------
# Foil and strip layout (mm)
# --------------------------------------------------------------------------------------
FOIL_W, FOIL_H = 100.0, 100.0  # JLCPCB "customized size" <= 100 x 100 mm (small-stencil price)
STRIP_X0 = 6.0                 # left edge of every strip
STRIP_Y0 = 8.0                 # bottom edge of strip 1
STRIP_LEN = 88.0
STRIP_H = 14.0
APERTURE_Y = 7.0               # aperture centre height inside a strip
SLOT_X = [9.0 + 10.0 * i for i in range(8)]  # 8 aperture positions per strip (strip coords)
HOLE_D = 2.0                   # alignment holes, Ø2 mm (M2 screw / Ø2 dowel)
HOLE_X = (3.0, 85.0)           # strip coords; nominal centre distance 82.000 mm
PERF_W = 0.30                  # perforation line width
PERF_BRIDGE = 1.0              # bridge length left uncut
PERF_PITCH = 22.0              # one bridge per this length of perforation
LABEL_Y = 1.3                  # bottom of the 7-segment label
DIGIT_H, DIGIT_W, SEG_W = 1.6, 0.9, 0.20

F1_MM = 150.0  # receiver L1 focal length (params/tls1.yaml receiver.L1_focal_mm)

# --------------------------------------------------------------------------------------
# THE TABLE. One row per aperture: (strip, position index, kind, w_mm, h_mm, note)
# kind: rect = one rectangle, w across the strip (x), h along y;
#       slot = field-mask slot, w = slot width (y on the foil), h = length (x on the foil);
#       lp   = line-pair group (5 bars of width w, gap w, length h)
# In out/apertures.csv every row is written as foil x-size (w_mm) and y-size (h_mm).
# --------------------------------------------------------------------------------------
def stop_side(na: float, f_mm: float = F1_MM) -> float:
    """Square aperture-stop side for object-space NA in a 4f receiver.

    Reference (closed form, paraxial): the stop at the back focal plane of L1 passes
    rays with |sin u| <= NA, i.e. half-width = f1 * tan(asin NA) ~ f1 * NA; full side
    = 2 * NA * f1 (error < 1e-5 relative for NA <= 0.006).
    """
    return 2.0 * f_mm * math.tan(math.asin(na))


SOURCE_SQUARE = [0.50, 0.75, 1.00, 1.20, 1.35, 1.60, 1.80, 2.00]
SOURCE_LONG = [(1.35, 1.0), (1.35, 2.0), (1.35, 3.0), (1.35, 4.5), (1.35, 6.0),
               (0.50, 6.0), (1.00, 6.0), (2.00, 6.0)]
STOP_NA = [0.0015, 0.0020, 0.0025, 0.0030, 0.0035, 0.0040, 0.0050, 0.0060]
FIELD_MASK = [(0.080, 30.0), (0.090, 30.0), (0.100, 30.0), (0.120, 30.0)]
LINE_PAIRS = [0.08, 0.10, 0.15, 0.20, 0.30]    # bar width = gap width (mm)
KNOWN_SLOTS = [(0.25, 3.0), (0.50, 3.0), (1.00, 3.0)]
LP_LEN = 3.0


def build_table():
    rows = []
    for i, s in enumerate(SOURCE_SQUARE):
        rows.append((1, i, "rect", s, s, f"source square {s:.2f} mm"))
    for i, (w, h) in enumerate(SOURCE_LONG):
        rows.append((2, i, "rect", w, h, f"source {w:.2f} x {h:.1f} mm"))
    for i, na in enumerate(STOP_NA):
        s = round(stop_side(na), 3)
        rows.append((3, i, "rect", s, s, f"receiver stop NA {na:.4f} at f1={F1_MM:.0f}"))
    # field masks: two 30 mm slots per strip, centred at strip x = 23 and 63
    for k, (w, length) in enumerate(FIELD_MASK):
        strip = 4 + k // 2
        rows.append((strip, k % 2, "slot", w, length, f"field mask {w*1000:.0f} um x {length:.0f} mm"))
    for i, w in enumerate(LINE_PAIRS):
        rows.append((6, i, "lp", w, LP_LEN, f"line pairs {w*1000:.0f} um bar/gap"))
    for j, (w, h) in enumerate(KNOWN_SLOTS):
        rows.append((6, len(LINE_PAIRS) + j, "rect", w, h, f"known slot {w:.2f} x {h:.1f} mm"))
    return rows


FIELD_MASK_X = (23.0, 63.0)  # strip coords of the two field-mask slot centres

# --------------------------------------------------------------------------------------
# geometry helpers: everything becomes axis-aligned rectangles (cx, cy, w, h) or circles
# --------------------------------------------------------------------------------------
SEGMENTS = {  # 7-segment digits: a b c d e f g
    "0": "abcdef", "1": "bc", "2": "abged", "3": "abgcd", "4": "fgbc",
    "5": "afgcd", "6": "afgedc", "7": "abc", "8": "abcdefg", "9": "abcdfg",
}


def digit_rects(ch, x0, y0):
    w, h, t = DIGIT_W, DIGIT_H, SEG_W
    hh = h / 2.0
    seg = {
        "a": (x0 + w / 2, y0 + h - t / 2, w, t),
        "g": (x0 + w / 2, y0 + hh, w, t),
        "d": (x0 + w / 2, y0 + t / 2, w, t),
        "f": (x0 + t / 2, y0 + hh + hh / 2, t, hh),
        "b": (x0 + w - t / 2, y0 + hh + hh / 2, t, hh),
        "e": (x0 + t / 2, y0 + hh / 2, t, hh),
        "c": (x0 + w - t / 2, y0 + hh / 2, t, hh),
    }
    return [seg[s] for s in SEGMENTS[ch]]


def label_rects(text, cx, y0):
    gap = 0.45
    total = len(text) * DIGIT_W + (len(text) - 1) * gap
    x = cx - total / 2
    out = []
    for ch in text:
        out += digit_rects(ch, x, y0)
        x += DIGIT_W + gap
    return out


def strip_origin(strip):
    return STRIP_X0, STRIP_Y0 + (strip - 1) * STRIP_H


def perforation_rects():
    """Perforated outline around every strip: lines of width PERF_W with bridges."""
    rects = []

    def perf_line(x0, y0, x1, y1):
        horiz = abs(y1 - y0) < 1e-9
        length = abs(x1 - x0) if horiz else abs(y1 - y0)
        n = max(1, int(round(length / PERF_PITCH)))
        seg = length / n
        for k in range(n):
            a = k * seg + PERF_BRIDGE / 2
            b = (k + 1) * seg - PERF_BRIDGE / 2
            mid = (a + b) / 2
            if horiz:
                rects.append((min(x0, x1) + mid, y0, b - a, PERF_W))
            else:
                rects.append((x0, min(y0, y1) + mid, PERF_W, b - a))

    n_strips = 6
    x0, x1 = STRIP_X0, STRIP_X0 + STRIP_LEN
    for k in range(n_strips + 1):
        y = STRIP_Y0 + k * STRIP_H
        perf_line(x0, y, x1, y)
    for x in (x0, x1):
        for k in range(n_strips):
            ya = STRIP_Y0 + k * STRIP_H
            perf_line(x, ya + 0.0, x, ya + STRIP_H)
    return rects


def layout():
    """Return (apertures, labels, holes, perfs) in foil coordinates."""
    apertures = []  # (id, cx, cy, w, h, kind, note)
    labels = []
    holes = []
    for (strip, pos, kind, w, h, note) in build_table():
        sx, sy = strip_origin(strip)
        cy = sy + APERTURE_Y
        if kind == "slot":
            cx = sx + FIELD_MASK_X[pos]
        else:
            cx = sx + SLOT_X[pos]
        ident = f"{strip}{pos + 1}"
        if kind == "lp":
            n = 5
            for b in range(n):
                bx = cx + (b - (n - 1) / 2) * 2 * w
                apertures.append((f"{ident}.{b+1}", bx, cy, w, h, "lp", note))
        elif kind == "slot":
            # table gives (width, length); the slot runs along the strip (x)
            apertures.append((ident, cx, cy, h, w, kind, note))
        else:
            apertures.append((ident, cx, cy, w, h, kind, note))
        labels += label_rects(ident, cx, sy + LABEL_Y)
    for strip in range(1, 7):
        sx, sy = strip_origin(strip)
        for hx in HOLE_X:
            holes.append((f"H{strip}{'L' if hx < 40 else 'R'}", sx + hx, sy + APERTURE_Y, HOLE_D))
    return apertures, labels, holes, perforation_rects()


# --------------------------------------------------------------------------------------
# Gerber writer (RS-274X / X2)
# --------------------------------------------------------------------------------------
def fmt(v):
    return str(int(round(v * 1e6)))  # 4.6 format, mm, leading zeros omitted


def write_gerber_paste(path, apertures, labels, holes, perfs):
    shapes = [("R", w, h, cx, cy) for (_, cx, cy, w, h, _, _) in apertures]
    shapes += [("R", w, h, cx, cy) for (cx, cy, w, h) in labels]
    shapes += [("R", w, h, cx, cy) for (cx, cy, w, h) in perfs]
    shapes += [("C", d, d, cx, cy) for (_, cx, cy, d) in holes]
    codes = {}
    lines = [
        "%TF.GenerationSoftware,IntuiSCAN,make_stencil.py,1*%",
        "%TF.FileFunction,Paste,Top*%",
        "%TF.FilePolarity,Positive*%",
        "%FSLAX46Y46*%",
        "%MOMM*%",
        "G04 IntuiSCAN TLS-1 optical stencil; apertures = laser-cut openings*",
        "%LPD*%",
    ]
    for kind, w, h, _, _ in shapes:
        key = (kind, round(w, 4), round(h, 4))
        if key not in codes:
            codes[key] = 10 + len(codes)
            if kind == "R":
                lines.append(f"%ADD{codes[key]}R,{w:.4f}X{h:.4f}*%")
            else:
                lines.append(f"%ADD{codes[key]}C,{w:.4f}*%")
    cur = None
    for kind, w, h, cx, cy in shapes:
        code = codes[(kind, round(w, 4), round(h, 4))]
        if code != cur:
            lines.append(f"D{code}*")
            cur = code
        lines.append(f"X{fmt(cx)}Y{fmt(cy)}D03*")
    lines.append("M02*")
    with open(path, "w", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    return len(shapes)


def write_gerber_outline(path):
    pts = [(0, 0), (FOIL_W, 0), (FOIL_W, FOIL_H), (0, FOIL_H), (0, 0)]
    lines = [
        "%TF.GenerationSoftware,IntuiSCAN,make_stencil.py,1*%",
        "%TF.FileFunction,Profile,NP*%",
        "%FSLAX46Y46*%",
        "%MOMM*%",
        "%LPD*%",
        "%ADD10C,0.100000*%",
        "D10*",
        f"X{fmt(pts[0][0])}Y{fmt(pts[0][1])}D02*",
        "G01*",
    ]
    for x, y in pts[1:]:
        lines.append(f"X{fmt(x)}Y{fmt(y)}D01*")
    lines.append("M02*")
    with open(path, "w", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")


def write_csv(path, apertures, holes):
    with open(path, "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["id", "kind", "cx_mm", "cy_mm", "w_mm", "h_mm", "note"])
        for (ident, cx, cy, w, h, kind, note) in apertures:
            wr.writerow([ident, kind, f"{cx:.3f}", f"{cy:.3f}", f"{w:.3f}", f"{h:.3f}", note])
        for (ident, cx, cy, d) in holes:
            wr.writerow([ident, "hole", f"{cx:.3f}", f"{cy:.3f}", f"{d:.3f}", f"{d:.3f}",
                         "alignment hole, nominal pitch 82.000 mm"])


# --------------------------------------------------------------------------------------
# preview
# --------------------------------------------------------------------------------------
def render(png, apertures, labels, holes, perfs):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle, Circle

    fig = plt.figure(figsize=(13, 9.2), dpi=130)
    ax = fig.add_axes([0.03, 0.05, 0.60, 0.9])
    ax.add_patch(Rectangle((0, 0), FOIL_W, FOIL_H, fc="#8d949b", ec="k", lw=0.8))

    def draw(axx, alpha=1.0):
        for (_, cx, cy, w, h, kind, _) in apertures:
            axx.add_patch(Rectangle((cx - w / 2, cy - h / 2), w, h, fc="white", ec="none"))
        for (cx, cy, w, h) in labels:
            axx.add_patch(Rectangle((cx - w / 2, cy - h / 2), w, h, fc="#f4f4f4", ec="none"))
        for (cx, cy, w, h) in perfs:
            axx.add_patch(Rectangle((cx - w / 2, cy - h / 2), w, h, fc="#e2e2e2", ec="none"))
        for (_, cx, cy, d) in holes:
            axx.add_patch(Circle((cx, cy), d / 2, fc="white", ec="none"))

    draw(ax)
    names = {1: "S1 source, square", 2: "S2 source, long (Z)", 3: "S3 receiver stops NA",
             4: "S4 field masks 80/90 um", 5: "S5 field masks 100/120 um",
             6: "S6 test: line pairs + known slots"}
    for s, nm in names.items():
        sx, sy = strip_origin(s)
        ax.text(sx + 1.0, sy + STRIP_H - 1.6, nm, fontsize=6.5, color="#10243a")
    ax.set_xlim(-2, FOIL_W + 2)
    ax.set_ylim(-2, FOIL_H + 2)
    ax.set_aspect("equal")
    ax.set_xlabel("x [mm]")
    ax.set_ylabel("y [mm]")
    ax.set_title("IntuiSCAN TLS-1 stencil, 100 x 100 mm foil (white = laser-cut opening)", fontsize=10)

    # zoom on the test strip line pairs
    az = fig.add_axes([0.67, 0.55, 0.31, 0.38])
    sx, sy = strip_origin(6)
    az.add_patch(Rectangle((sx, sy), STRIP_LEN, STRIP_H, fc="#8d949b", ec="none"))
    draw(az)
    az.set_xlim(sx + 4.0, sx + 84.0)
    az.set_ylim(sy + 0.5, sy + 10.5)
    az.set_aspect("equal")
    az.set_title("zoom: S6 line pairs 80/100/150/200/300 um, known slots 0.25/0.5/1.0 mm", fontsize=8)
    az.tick_params(labelsize=6)

    # zoom on the stops
    a3 = fig.add_axes([0.67, 0.08, 0.31, 0.38])
    sx, sy = strip_origin(3)
    a3.add_patch(Rectangle((sx, sy), STRIP_LEN, STRIP_H, fc="#8d949b", ec="none"))
    draw(a3)
    for (ident, cx, cy, w, h, kind, note) in apertures:
        if ident.startswith("3"):
            a3.text(cx, cy + 1.6, f"{w:.2f}", ha="center", fontsize=6)
    a3.set_xlim(sx, sx + STRIP_LEN)
    a3.set_ylim(sy, sy + STRIP_H)
    a3.set_aspect("equal")
    a3.set_title("zoom: S3 stops, side = 2 NA f1 (f1 = 150 mm), NA 0.0015..0.006", fontsize=8)
    a3.tick_params(labelsize=6)
    os.makedirs(os.path.dirname(png), exist_ok=True)
    fig.savefig(png)
    plt.close(fig)


def main(argv):
    os.makedirs(OUT, exist_ok=True)
    apertures, labels, holes, perfs = layout()
    n = write_gerber_paste(os.path.join(OUT, "intuiscan-tls1-stencil.GTP"),
                           apertures, labels, holes, perfs)
    write_gerber_outline(os.path.join(OUT, "intuiscan-tls1-stencil.GKO"))
    write_csv(os.path.join(OUT, "apertures.csv"), apertures, holes)
    import zipfile
    with zipfile.ZipFile(os.path.join(OUT, "intuiscan-tls1-stencil-gerber.zip"), "w",
                         zipfile.ZIP_DEFLATED) as z:
        for f in ("intuiscan-tls1-stencil.GTP", "intuiscan-tls1-stencil.GKO"):
            z.write(os.path.join(OUT, f), f)
    print(f"paste layer: {n} flashes ({len(apertures)} optical, {len(labels)} label segments, "
          f"{len(perfs)} perforation slots, {len(holes)} holes)")
    if "--no-png" not in argv:
        try:
            render(os.path.join(FIG, "stencil-preview.png"), apertures, labels, holes, perfs)
            print("preview: docs/figures/stencil/stencil-preview.png")
        except ImportError:
            print("matplotlib missing: preview skipped")


if __name__ == "__main__":
    main(sys.argv[1:])
