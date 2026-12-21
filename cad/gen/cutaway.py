#!/usr/bin/env python3
"""Cutaway render of the TLS-2 v2.3 head with the light path (README figure).

python3 cad/gen/cutaway.py

Writes docs/figures/cad/tls2v2_cutaway.png (labelled) and tls2v2_cutaway_plain.png.

The front half of both modules (trays, covers, gaskets) is cut away down to the tray floor:
the line legs on the near side of the optical axis, the fold arms on their outer side. The
glass, mirrors, foils, sensor and source stay whole. A Ø50 part sits on the spindle axis in the
object space, so the light curtain is shown with the part's shadow:

- tx arm: the source slit's light diverges to the collimator (two Ø75 f200 strips);
- object space: collimated sheet; the part blocks it below its top edge (radius 25);
- rx: L1 focuses the sheet to the 0.6 mm stop (all field points, so no shadow can be drawn
  there), L2 re-images it; image space is telecentric, so the lit band and the shadow edge
  run parallel to the axis to the sensor, inverted about the axis by m.

Beam envelopes, layout and parts come from cad/gen/tls2v2.py (`modules`, `beams`); nothing is
re-derived here. The figure is an illustration: the beam is drawn ±1.25 mm thick where the
traced rays use ±0.4 mm (docs/optics/strip-lenses.md).
"""
from __future__ import annotations

import copy
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import sclib  # noqa: E402
import tls2 as t1  # noqa: E402
import tls2v2 as T  # noqa: E402
from sclib import Part, emit, mat  # noqa: E402
from tls2 import V  # noqa: E402

FIG = T.FIG
TMP = T.TMP
W_PX, H_PX = 1800, 1000
WORK_D = 50.0           # illustrated part, mid-field
TOP_PAD = 70           # px added above the render for the title
CUT_KEEP_FLOOR = 3.0    # tray floor left under the cut (mm above the tray bottom)


ARM_FROM_Y = 22.0       # the fold arms are opened from here on (the corner with the mirror stays)


def cutaway(P: Part, L, z_from):
    """Remove the half facing the camera (which looks from -x, -y, above):
    y < 0 along the line legs, and the -x side of each fold arm beyond the mirror corner."""
    Q = copy.deepcopy(P)
    big = 900.0
    Q.box([-big, -big, z_from], [big, 0.0, big], op="cut")
    Q.box([-big, ARM_FROM_Y, z_from], [L.sf_tx, big, big], op="cut")
    Q.box([0.0, ARM_FROM_Y, z_from], [L.sf_rx, big, big], op="cut")
    return Q


def shadowed_beams(L):
    """tls2v2.beams with the part's shadow cut from the object and image sheets."""
    r = WORK_D / 2
    za = L.za
    edge_img = za + L.m * (r - za)       # image of the top edge (m < 0: inverted about the axis)
    out = []
    for P in T.beams(L):
        if P.name == "beam_object":
            P.box([0.0, -50, -200], [500, 50, r], op="cut")
        if P.name == "beam_rx_image":
            P.box([-500, -500, edge_img], [500, 500, 200], op="cut")
        P.opacity = 0.42 if P.name != "beam_chief" else 1.0
        out.append(P)
    return out, edge_img


def build(L):
    zb = V(L.p["beam_plane_rest_z_mm"])
    H = T.modules(L)
    z_from = L.zt0 + CUT_KEEP_FLOOR
    items = []
    for n, P, M, g in H:
        if n.endswith(("_tray", "_cover", "_gasket")):
            P = cutaway(P, L, z_from)
        items.append((n, P, t1.world(M, zb)))
    beams, edge_img = shadowed_beams(L)
    for P in beams:
        items.append((P.name, P, t1.world(mat(), zb)))
    w = Part("work_d50", kind="beam", color="#c9a86a", material="illustration")
    w.cyl([0, -55, 0], [0, 1, 0], WORK_D, 110)
    items.append((w.name, w, t1.world(mat(), zb)))
    return items, zb, edge_img


def shoot(items, cam, out, extra=()):
    cm = []
    for n, P, M in items:
        cm += emit(P, n, M)
    cm += list(extra)
    sp = os.path.join(TMP, "r_cutaway.json")
    os.makedirs(TMP, exist_ok=True)
    with open(sp, "w") as f:
        json.dump({"commands": cm}, f)
    sclib.snapshot(sp, out, W_PX, H_PX, camera=cam)
    return out


# labels: (text, anchor in local coordinates (x along the path, y along machine Z, z up),
# label box centre in pixels of the W_PX x H_PX render, chosen by eye for this camera)
def anchors(L, edge_img):
    za = L.za
    s = L.s
    col = (L.COL[0][0] + L.COL[1][2]) / 2
    return [
        ("LED + diffuser", (L.sf_tx, L.y_srcA + 14, za), (210, 330)),
        ("source slit 2.43 mm\nlight diverges from here", (L.sf_tx, L.y_srcA, za), (230, 430)),
        ("fold mirror", (L.sf_tx - 4, 4, za - 20), (300, 800)),
        ("collimator 2 × Ø75 f200\ndiverging → parallel", (col, -8, za - 36), (640, 880)),
        ("parallel light curtain", (-25, 0, za + 30), (860, 330)),
        ("part Ø50: blocks the curtain\nbelow its top edge (shadow)", (0, -55, -6), (1050, 880)),
        ("window", (s["window1"], -4, za - 34), (1230, 800)),
        ("L1 f200 + f150\nfocuses to the stop", ((s["L1.1"] + s["L1.4"]) / 2, 0, za - 37), (1560, 700)),
        ("fold mirror", (L.sf_rx, 0, za + 14), (1600, 470)),
        ("stop 0.6 mm (NA 0.0033)", (L.sf_rx, L.y_stop, za + 2), (1600, 330)),
        ("L2 2 × Ø40 f80: re-images,\ntelecentric: lit band stays parallel",
         (L.sf_rx, (L.L2[0][0] + L.L2[1][2]) / 2 - L.sf_rx, za + 20), (1500, 170)),
        ("TCD1304 line sensor: the lit band\nends at the image of the edge", (L.sf_rx, L.y_pix, edge_img), (640, 170)),
    ]


def calibrate(items, L, zb, cam):
    """Orthographic camera: pixel = A p + b (p local). Fit A, b from 6 marker spheres rendered with the
    scene ghosted (same bounds, so the same framing as the real render)."""
    from PIL import Image
    pts = np.array([[-100, -30, 0], [120, -30, 0], [-100, 80, 0], [120, 120, 50],
                    [-100, -30, 50], [0, 40, 20]], float)
    cols = ["#ff0000", "#00ff00", "#0000ff", "#ffff00", "#ff00ff", "#00ffff"]
    items = [(n, copy.deepcopy(P), M) for n, P, M in items]
    for _, P, _ in items:
        P.opacity = 0.04
        P.color = "#c8ccd2"
    for k, (p, c) in enumerate(zip(pts, cols)):
        P = Part(f"mk{k}", kind="beam", color=c)
        P.sphere(list(p), 3.0)
        items.append((P.name, P, t1.world(mat(), zb)))
    out = os.path.join(TMP, "cutaway_markers.png")
    shoot(items, cam, out)
    im = np.asarray(Image.open(out).convert("RGB")).astype(int)
    uv = []
    for c in cols:
        rgb = np.array([int(c[i:i + 2], 16) for i in (1, 3, 5)])
        # shading darkens the sphere but keeps its hue: lit channels high, unlit ones low
        m = np.all(np.where(rgb > 0, im > 110, im < 90), axis=2)
        ys, xs = np.nonzero(m)
        if len(xs) < 5:
            raise RuntimeError(f"marker {c} not found")
        uv.append((xs.mean(), ys.mean()))
    uv = np.array(uv)
    X = np.hstack([pts, np.ones((len(pts), 1))])
    sol, res, *_ = np.linalg.lstsq(X, uv, rcond=None)
    err = np.abs(X @ sol - uv).max()
    if err > 4:
        raise RuntimeError(f"marker fit residual {err:.1f} px")
    return lambda p: np.array([*p, 1.0]) @ sol


def annotate(src, out, proj, labels):
    from PIL import Image, ImageDraw, ImageFont
    r = Image.open(src).convert("RGB")
    im = Image.new("RGB", (r.width, r.height + TOP_PAD), r.getpixel((r.width // 2, 0)))
    im.paste(r, (0, TOP_PAD))      # room for the title above the render
    d = ImageDraw.Draw(im, "RGBA")
    try:
        f = ImageFont.truetype("DejaVuSans.ttf", 21)
        fb = ImageFont.truetype("DejaVuSans-Bold.ttf", 30)
    except OSError:
        f = fb = ImageFont.load_default()
    ink = "#1d2430"
    for text, p, (tx, ty) in labels:
        u, v = proj(p)
        v += TOP_PAD
        ty += TOP_PAD
        bb = d.multiline_textbbox((0, 0), text, font=f, spacing=3)
        tw, th = bb[2] - bb[0], bb[3] - bb[1]
        x0, y0 = tx - tw / 2, ty - th / 2
        # leader from the nearest point of the box edge to the anchor
        ex = min(max(u, x0 - 8), x0 + tw + 8)
        ey = min(max(v, y0 - 6), y0 + th + 8)
        d.line([(u, v), (ex, ey)], fill=ink, width=2)
        d.ellipse([u - 4, v - 4, u + 4, v + 4], fill=ink)
        d.rounded_rectangle([x0 - 8, y0 - 6, x0 + tw + 8, y0 + th + 8], 6, fill=(255, 255, 255, 235), outline=ink)
        d.multiline_text((x0, y0), text, font=f, fill=ink, spacing=3)
    d.text((40, 24), "TLS-2e head, cutaway: how the light curtain is formed and imaged", font=fb, fill=ink)
    d.text((40, 64), "Design render (v2.3 CAD, ray-trace beam envelopes), not a photo; nothing is built yet. "
                     "Near half of trays and covers cut away.", font=f, fill="#3a4250")
    im.save(out)


def main():
    L = T.Lay2()
    items, zb, edge_img = build(L)
    cam = {"target": [12.0, zb + 45.0, 12.0], "yaw": 0.55, "pitch": 0.5, "distance": 380, "fov": 0}
    os.makedirs(FIG, exist_ok=True)
    plain = os.path.join(FIG, "tls2v2_cutaway_plain.png")
    shoot(items, cam, plain)
    proj = calibrate(items, L, zb, cam)
    out = os.path.join(FIG, "tls2v2_cutaway.png")
    annotate(plain, out, proj, anchors(L, edge_img))
    from PIL import Image
    for p in (plain, out):
        if os.path.getsize(p) > 380 * 1024:
            Image.open(p).convert("RGB").quantize(colors=256, dither=Image.Dither.NONE).save(p, optimize=True)
        print("render", p, os.path.getsize(p) // 1024, "kB")


if __name__ == "__main__":
    main()
