"""Figures for the stiffness study (issue #76): deformed voxel model coloured by displacement,
mode shapes, edge error across the field, and the variant comparison.

Reads the JSON results and the field files (.npz) written by cad/gen/stiffness.py --fields.
Usage: python cad/gen/stiffness_figs.py DIR  (DIR holds <label>.json and <label>.npz)
"""
import json
import os
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt                      # noqa: E402
from mpl_toolkits.mplot3d.art3d import Poly3DCollection   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
from sim.mech.fe import VoxelModel                    # noqa: E402

OUT = os.path.join(ROOT, "docs", "figures", "stiffness")
FACES = [  # (axis, side, corner offsets of the quad)
    (0, 0, [(0, 0, 0), (0, 1, 0), (0, 1, 1), (0, 0, 1)]), (0, 1, [(1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1)]),
    (1, 0, [(0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 0, 1)]), (1, 1, [(0, 1, 0), (1, 1, 0), (1, 1, 1), (0, 1, 1)]),
    (2, 0, [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)]), (2, 1, [(0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]),
]


def surface(occ, lo, h):
    """Exposed voxel faces: quads (nf, 4, 3) of grid corner indices."""
    pad = np.pad(occ, 1)
    quads = []
    for ax, side, offs in FACES:
        sh = [0, 0, 0]
        sh[ax] = 1 if side else -1
        nb = np.roll(pad, -sh[ax], axis=ax)[1:-1, 1:-1, 1:-1]
        ijk = np.argwhere(occ & ~nb)
        quads.append(ijk[:, None, :] + np.array(offs)[None])
    return np.concatenate(quads)


def node_lookup(mdl):
    nx, ny, nz = mdl.occ.shape
    ijk = np.rint((mdl.nodes - mdl.origin) / mdl.h).astype(int)
    key = ijk[:, 0] * (ny + 1) * (nz + 1) + ijk[:, 1] * (nz + 1) + ijk[:, 2]
    order = np.argsort(key)
    return key[order], order, (ny + 1) * (nz + 1), nz + 1


def draw(ax, mdl, quads, disp, scale, vmax, title, cmap="viridis"):
    keys, order, a, b = node_lookup(mdl)
    q = quads[..., 0] * a + quads[..., 1] * b + quads[..., 2]
    nid = order[np.searchsorted(keys, q)]
    P = mdl.nodes[nid] + scale * disp[nid]
    mag = np.linalg.norm(disp[nid], axis=2).mean(1)
    # module frame -> view: x across the bed, y along the spindle (machine Z), z radial (up)
    pc = Poly3DCollection(P, facecolors=plt.get_cmap(cmap)(np.clip(mag / vmax, 0, 1)), edgecolor="none")
    ax.add_collection3d(pc)
    lo, hi = mdl.nodes.min(0), mdl.nodes.max(0)
    c, r = (lo + hi) / 2, (hi - lo).max() / 2
    ax.set_xlim(c[0] - r, c[0] + r)
    ax.set_ylim(c[1] - r, c[1] + r)
    ax.set_zlim(c[2] - r, c[2] + r)
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=22, azim=-58)
    ax.set_xlabel("x across bed (mm)")
    ax.set_ylabel("y = machine Z (mm)")
    ax.set_zlabel("z = radial X (mm)")
    ax.set_title(title, fontsize=10)
    for a_ in (ax.xaxis, ax.yaxis, ax.zaxis):
        a_.set_major_locator(matplotlib.ticker.MaxNLocator(4))
    return plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, vmax))


def load(d, lab):
    r = json.load(open(os.path.join(d, lab + ".json")))
    f = np.load(os.path.join(d, lab + ".npz"))
    mdl = VoxelModel(f["occ"], f["lo"], float(f["h"]))
    return r, f, mdl


def fig_deflection(d, labels, names, path):
    fig = plt.figure(figsize=(14, 6.4))
    for i, (lab, nm) in enumerate(zip(labels, names)):
        r, f, mdl = load(d, lab)
        ax = fig.add_subplot(1, len(labels), i + 1, projection="3d")
        u = f["u_x"].astype(float) * 1e3                       # µm
        vmax = float(np.linalg.norm(u, axis=1).max())
        scale = 8.0e3 / vmax                                   # largest motion drawn as 8 mm
        sm = draw(ax, mdl, surface(mdl.occ, mdl.origin, mdl.h), u, scale / 1e3, vmax,
                  f"{nm}\n1 g across the bed (x): edge shift {r['load']['x']['dX_max_um']:.1f} µm, "
                  f"f1 {r['modes_hz'][0]:.0f} Hz")
        cb = fig.colorbar(sm, ax=ax, shrink=0.55, pad=0.08)
        cb.set_label(f"|displacement| (µm), shape drawn ×{scale:.0f}")
    fig.suptitle("Receiver module on its saddle bracket under 1 g across the bed: voxel FE prediction "
                 "(h = 2 mm, aluminium 6082, base clamped). Note the colour scales differ.", fontsize=11)
    fig.savefig(path, dpi=110)
    plt.close(fig)


def fig_modes(d, lab, name, path):
    r, f, mdl = load(d, lab)
    quads = surface(mdl.occ, mdl.origin, mdl.h)
    V = f["modes"].astype(float)
    fig = plt.figure(figsize=(14, 5.2))
    for k in range(V.shape[2]):
        v = V[:, :, k] / np.abs(V[:, :, k]).max()
        ax = fig.add_subplot(1, V.shape[2], k + 1, projection="3d")
        sm = draw(ax, mdl, quads, v, 15.0, 1.0, f"mode {k + 1}: {r['modes_hz'][k]:.0f} Hz", cmap="plasma")
    cb = fig.colorbar(sm, ax=fig.axes, shrink=0.6, pad=0.02)
    cb.set_label("relative mode amplitude (shape drawn at 15 mm peak)")
    fig.suptitle(f"{name}: first mode shapes (prediction)", fontsize=11)
    fig.savefig(path, dpi=110)
    plt.close(fig)


def fig_field(d, labels, names, path):
    fig, axs = plt.subplots(1, 3, figsize=(13, 4.2))
    for lab, nm in zip(labels, names):
        r = json.load(open(os.path.join(d, lab + ".json")))
        for ax, k in zip(axs, "xyz"):
            L = r["load"][k]
            ax.plot(L["field_mm"], L["dX_um"], label=nm)
    for ax, k, t in zip(axs, "xyz", ("x (across the bed)", "y (along the spindle, carriage feed)", "z (radial)")):
        ax.set_title(f"1 g along {t}", fontsize=10)
        ax.set_xlabel("edge position in the field X (mm)")
        ax.grid(alpha=0.3)
    axs[0].set_ylabel("edge error dX (µm), prediction")
    axs[2].legend(fontsize=8)
    fig.suptitle("Edge error from the deformed receiver (rigid motions of L1, L2, mirror, stop, sensor, window "
                 "traced through the optical model)", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def fig_compare(d, labels, names, path):
    R = [json.load(open(os.path.join(d, lab + ".json"))) for lab in labels]
    fig, axs = plt.subplots(1, 4, figsize=(14, 3.8))
    y = np.arange(len(R))
    vals = [([r["structure_kg"] for r in R], "aluminium mass (kg)"),
            ([r["modes_hz"][0] for r in R], "first mode f1 (Hz)"),
            ([max(r["load"][k]["dX_max_um"] for k in "xyz") for r in R], "worst edge shift per g (µm)"),
            ([max(r["load"][k]["dX_span_um"] for k in "xyz") for r in R], "worst span across field per g (µm)")]
    for ax, (v, t) in zip(axs, vals):
        ax.barh(y, v, color="#4a78b5")
        for yi, vi in zip(y, v):
            ax.text(vi, yi, f" {vi:.3g}", va="center", fontsize=8)
        ax.set_yticks(y, names if ax is axs[0] else [""] * len(y))
        ax.invert_yaxis()
        ax.set_title(t, fontsize=10)
        ax.set_xlim(0, max(v) * 1.3)
    axs[1].axvline(100, color="#c44", lw=1, ls="--")
    axs[1].text(100, -0.7, " 6000 rpm", color="#c44", fontsize=8, va="bottom")
    fig.suptitle("Receiver module + bracket variants (predictions, voxel FE h = 2 mm)", fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def main(d):
    os.makedirs(OUT, exist_ok=True)
    spec = json.load(open(os.path.join(d, "figs.json")))
    labels, names = spec["labels"], spec["names"]
    base, best = spec["base"], spec["best"]
    nm = dict(zip(labels, names))
    fig_deflection(d, [base, best], [nm[base], nm[best]], os.path.join(OUT, "deflection_x.png"))
    fig_modes(d, base, nm[base], os.path.join(OUT, "modes_before.png"))
    fig_modes(d, best, nm[best], os.path.join(OUT, "modes_after.png"))
    fig_field(d, labels, names, os.path.join(OUT, "edge_error_field.png"))
    fig_compare(d, labels, names, os.path.join(OUT, "variants.png"))


if __name__ == "__main__":
    main(sys.argv[1])
