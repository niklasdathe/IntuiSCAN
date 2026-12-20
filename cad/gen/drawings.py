"""Dimensioned 2D drawings (matplotlib) from the bounding boxes in cad/reports and the layout.

Frame of the lathe drawings: x = X (radial, ISO 841), z up (= -Y of the ModuLathe manifest), y = Z along the spindle.
Boxes are bounding boxes of the bodies (columns and arms are exact boxes; round parts are drawn by their box).
"""
from __future__ import annotations

import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Rectangle, Circle  # noqa: E402

import assemblies as asm  # noqa: E402
from parts import V  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
FIG = os.path.join(ROOT, "docs", "figures", "cad")


def dim(ax, p0, p1, text, off=0.0, horizontal=True, fs=8, color="#b00020"):
    """Dimension line between p0 and p1 (data coordinates), text centred, offset perpendicular."""
    (x0, y0), (x1, y1) = p0, p1
    if horizontal:
        y0 += off; y1 += off
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="<->", color=color, lw=0.8))
        ax.plot([p0[0], x0], [p0[1], y0], color=color, lw=0.4, ls=":")
        ax.plot([p1[0], x1], [p1[1], y1], color=color, lw=0.4, ls=":")
        ax.text((x0 + x1) / 2, y0, text, ha="center", va="bottom", fontsize=fs, color=color,
                bbox=dict(fc="white", ec="none", pad=0.5))
    else:
        x0 += off; x1 += off
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="<->", color=color, lw=0.8))
        ax.plot([p0[0], x0], [p0[1], y0], color=color, lw=0.4, ls=":")
        ax.plot([p1[0], x1], [p1[1], y1], color=color, lw=0.4, ls=":")
        ax.text(x0, (y0 + y1) / 2, text, ha="right", va="center", fontsize=fs, color=color, rotation=90,
                bbox=dict(fc="white", ec="none", pad=0.5))


def _boxes(rep, lat):
    head = rep["bboxes"]
    return head, lat


def lathe_boxes(c):
    d = json.load(open(os.path.join(ROOT, "cad", "gen", "lathe_envelope.json")))
    out = []
    for r in d["instances"]:
        mn, mx = r["min"], r["max"]
        out.append((r["label"], (mn[0], mx[0]), (mn[2], mx[2]), (-mx[1], -mn[1])))   # x range, Z range, z (up) range
    return out


def integration_drawing(c, rep):
    L = c.lay
    F = asm.lathe_frames(c)
    lb = lathe_boxes(c)
    hb = rep["bboxes"]
    kind = {"printed": "#2b2f36", "machined": "#8e98a5", "bought": "#c4c9cf"}
    fig, axs = plt.subplots(1, 2, figsize=(17, 9.2), gridspec_kw=dict(width_ratios=[1.25, 1]))
    # ---- end view: X (right) vs up
    ax = axs[0]
    for (n, xr, zr, ur) in lb:
        ax.add_patch(Rectangle((xr[0], ur[0]), xr[1] - xr[0], ur[1] - ur[0], fc="#e3e6ea", ec="#9aa0a8", lw=0.5))
    ax.add_patch(Circle((0, 0), 62.5, fc="#cfd3d8", ec="#6b7078", lw=1.0))
    ax.text(0, 0, "chuck\nD125", ha="center", va="center", fontsize=8, color="#444")
    for n, b in hb.items():
        if n.startswith("head_cover"):
            ax.add_patch(Rectangle((b["min"][0], b["min"][2]), b["max"][0] - b["min"][0], b["max"][2] - b["min"][2],
                                   fc="none", ec="#555", lw=0.8, ls=":"))
            continue
        k = "printed" if n.startswith(("col", "L1", "stop", "src", "led", "fold", "cell", "sensor", "shutter", "rx_", "L2", "focus", "temp", "diffuser", "mask")) else "bought"
        if n.startswith(("head_plate", "saddle", "column", "rail")):
            k = "machined"
        ax.add_patch(Rectangle((b["min"][0], b["min"][2]), b["max"][0] - b["min"][0], b["max"][2] - b["min"][2],
                               fc=kind[k], ec="none", alpha=0.75 if k == "printed" else 0.9, lw=0))
    # optical path (centre line) in the frame: arms at z_ax, columns at x = +-x_col
    za = F["z_ax"]
    xt, xr_ = F["x_col_tx"], F["x_col_rx"]
    yt, yr = F["yf_tx"], F["yf_rx"]
    zs = za + (-yt - L.y_src)
    ze = za + (L.y_img - yr)
    ax.plot([-xt + 0, -yt, yr, yr], [zs, za, za, ze], color="#1a9850", lw=1.2, ls="--") if False else None
    ax.plot([-yt, -yt, yr, yr], [zs, za, za, ze], color="#1a9850", lw=1.4, ls="--", label="optical axis")
    ax.plot([0], [za], "x", color="#1a9850")
    ax.axhline(0, color="k", lw=0.4, ls="-.")
    ax.text(-215, 4, "spindle axis", fontsize=7)
    ax.set_aspect("equal")
    ax.set_xlim(-260, 330)
    ax.set_ylim(-180, 400)
    ax.set_xlabel("X (radial, ISO 841), mm")
    ax.set_ylabel("up (-Y of the ModuLathe manifest), mm")
    ax.set_title("End view from the tailstock (looking along -Z): head on the saddle, clear of the D125 chuck")
    env = rep["envelope"]
    dim(ax, (env["min"][0], 380), (env["max"][0], 380), f"head width {env['size'][0]:.0f}", off=8)
    dim(ax, (-240, env["min"][2]), (-240, env["max"][2]), f"head height {env['size'][2]:.0f}", horizontal=False, off=-8)
    dim(ax, (-250, 0), (-250, za), f"{za:g}", horizontal=False, off=-4)
    dim(ax, (-62.5, -110), (62.5, -110), "chuck D125", off=0)
    dim(ax, (-yt, 410 - 20), (yr, 410 - 20), f"fold-to-fold {yr + yt:.0f}", off=-0)
    ax.text(-yt, za + 8, f"tx fold\nY={-yt:g}", fontsize=7, ha="center")
    ax.text(yr, za + 8, f"rx fold\nY={yr:g}", fontsize=7, ha="center")
    ax.text(-xt, env["max"][2] - 30, "TX column\n(LED, stencil)", fontsize=7, ha="center", color="w")
    ax.text(xr_, env["max"][2] - 30, "RX column\n(L2 pair, sensor)", fontsize=7, ha="center", color="w")
    # ---- side view: Z (right) vs up
    ax = axs[1]
    for (n, xr, zr, ur) in lb:
        ax.add_patch(Rectangle((zr[0], ur[0]), zr[1] - zr[0], ur[1] - ur[0], fc="#e3e6ea", ec="#9aa0a8", lw=0.5))
    ax.add_patch(Rectangle((-80.3, -62.5), 83.3, 125, fc="#cfd3d8", ec="#6b7078", lw=1.0))
    for n, b in hb.items():
        if n.startswith("head_cover"):
            continue
        k = "machined" if n.startswith(("head_plate", "saddle", "column", "rail")) else "printed"
        ax.add_patch(Rectangle((b["min"][1], b["min"][2]), b["max"][1] - b["min"][1], b["max"][2] - b["min"][2],
                               fc=kind[k], ec="none", alpha=0.6))
    zb = F["zb"]
    ax.axvline(zb, color="#1a9850", lw=1.2, ls="--")
    ax.text(zb + 3, 300, "beam plane", color="#1a9850", fontsize=8, rotation=90, va="top")
    ax.axhline(0, color="k", lw=0.4, ls="-.")
    ax.set_aspect("equal")
    ax.set_xlim(-150, 200)
    ax.set_ylim(-180, 400)
    ax.set_xlabel("Z (along the spindle, + towards the tailstock), mm")
    ax.set_title("Side view (looking along X): beam plane vs chuck, tool post, saddle")
    dim(ax, (3.0, 380), (zb, 380), f"chuck face to beam plane {zb - 3.0:g}", off=8)
    dim(ax, (zb - 46, 350), (zb + 46, 350), "window frame 92", off=8)
    dim(ax, (env["min"][1], -170), (env["max"][1], -170), f"head Z {env['size'][1]:.0f}", off=-4)
    ax.text(-75, 100, "chuck face\nZ = 3.0", fontsize=7, ha="right")
    ax.text(-60, -150, "tool post Z -79.5..-19.5", fontsize=7)
    ax.plot([-19.5, -19.5], [-160, -80], color="#999", lw=0.5)
    ax.annotate("min clearance\nhead-chuck 3 mm", xy=(3, 55), xytext=(60, 130), fontsize=7,
                arrowprops=dict(arrowstyle="->", lw=0.6))
    fig.suptitle("IntuiSCAN P2 integration on ModuLathe v2 (virtual): dimensions in mm; boxes are bounding boxes; "
                 "head = printed (dark), aluminium (mid), bought (light)", fontsize=10)
    fig.tight_layout()
    out = os.path.join(FIG, "p2_integration.png")
    fig.savefig(out, dpi=100)
    plt.close(fig)
    print("  drawing", out, os.path.getsize(out) // 1024, "kB")


def alignment_drawing(c):
    L = c.lay
    fig, ax = plt.subplots(figsize=(17, 6.2))
    H = c.H
    # top view schematic: x = path Y, y = Z (spindle)
    def box(x0, x1, hw, label, col="#2b2f36", lab_dy=0):
        ax.add_patch(Rectangle((x0, -hw), x1 - x0, 2 * hw, fc=col, ec="k", lw=0.5, alpha=0.8))
        ax.text((x0 + x1) / 2, hw + 6 + lab_dy, label, ha="center", fontsize=7.5)
    ax.add_patch(Rectangle((L.y_src - 70, -20), L.y_img - L.y_src + 110, 40, fc="#b8bec7", ec="k", lw=0.5, alpha=0.5))
    ax.text(L.y_src - 60, -30, "2040 rail (20 x 40)", fontsize=7)
    items = [(L.y_src, "1 LED + diffuser +\nsource stencil\n(Y focus)", 15), (L.y_col, "2 collimator\nD75 f150", 40),
             (0, "3 workpiece (V-block\npin D10)", 20), (L.y_win_rx, "window", 46), (L.y_L1, "4 L1 D75 f150", 40),
             (L.y_stop, "5 stop stencil\n0.9 x 0.9 (X/Z/Y)", 14), (L.y_L2, "6 L2 pair\nD50 x2", 28),
             (L.y_img, "7 mask + TCD1304\n(X/Z/tilt/Y)", 22)]
    for y, t, hw in items:
        ax.plot([y, y], [-hw, hw], color="#1a1a1a", lw=3)
        ax.text(y, -hw - 16, t, ha="center", va="top", fontsize=7.5)
    ax.plot([L.y_src, L.y_img], [0, 0], color="#1a9850", lw=1.2, ls="--")
    # dimension chain
    ys = [L.y_src, L.y_col, 0, L.y_L1, L.y_stop, L.y_L2, L.y_img]
    for a, b in zip(ys[:-1], ys[1:]):
        dim(ax, (a, 70), (b, 70), f"{b - a:.1f}", off=0, fs=7.5)
    dim(ax, (L.y_src, 100), (L.y_img, 100), f"overall source stencil to pixel plane {L.y_img - L.y_src:.1f}", fs=8)
    ax.set_xlim(L.y_src - 80, L.y_img + 60)
    ax.set_ylim(-95, 125)
    ax.set_aspect("equal")
    ax.set_xlabel("optical path Y (mm), top view; object plane Y = 0 holds the spindle axis")
    ax.set_title("P1 mechanical alignment: stations and distances (tls1.yaml %s); numbers = order of alignment in "
                 "docs/cad/README.md" % L.version)
    ax.set_yticks([])
    fig.tight_layout()
    out = os.path.join(FIG, "p1_alignment.png")
    fig.savefig(out, dpi=100)
    plt.close(fig)
    print("  drawing", out, os.path.getsize(out) // 1024, "kB")
