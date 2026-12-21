"""Figure for issue #79: pour-test water depth on the cover tops, v2.5 (cored out from outside)
against v2.6 (no outside pockets, top follows the pocket roofs).
Usage: python3 cad/gen/traps_fig.py  -> docs/figures/cad/tls2v2_pour_test.png
       python3 cad/gen/traps_fig.py --slant  -> docs/figures/cad/tls2v2_pour_test_slant.png (issue #81)"""
import os
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import stiffness as S             # noqa: E402
import traps                      # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.dirname(HERE)), "docs", "figures", "cad", "tls2v2_pour_test.png")
CASES = [("v2.5: covers cored out from outside", {"COVER_CORE": True, "COVER_LEVEL_TOL": 7.0}),
         ("v2.6: no outside pockets, top follows the pocket roofs", {"COVER_CORE": False, "COVER_LEVEL_TOL": 3.0})]


def main():
    h = 1.0
    fig, axs = plt.subplots(2, 2, figsize=(11, 10), layout="constrained")
    for r, (title, ov) in enumerate(CASES):
        _, log, _ = S.capture(ov)
        for c, mod in enumerate(("rx", "tx")):
            occ, lo, _ = S.voxelise(log, [f"tls2v2_{mod}_cover"], [], h)
            a, d, depth = traps.top_traps(occ, h)
            col = occ.any(2)
            top = np.where(col, (occ.shape[2] - np.argmax(occ[:, :, ::-1], axis=2)) * h + lo[2], np.nan)
            ax = axs[r, c]
            ext = (lo[0], lo[0] + occ.shape[0] * h, lo[1], lo[1] + occ.shape[1] * h)
            ax.imshow(top.T, origin="lower", extent=ext, cmap="Greys", vmin=10.0, vmax=80.0)
            wet = np.where(depth > 0.5, depth, np.nan)
            im = ax.imshow(wet.T, origin="lower", extent=ext, cmap="Blues", vmin=0, vmax=8)
            ax.set_aspect("equal")
            ax.set_title(f"{title}\n{mod} cover: {a:.0f} mm² hold water, deepest {d:.1f} mm", fontsize=9)
            ax.set_xlabel("x across the bed (mm)")
            ax.set_ylabel("y = machine Z (mm)")
    fig.suptitle("Pour test of the cover tops (prediction from the CAD prisms, 1 mm voxels)", fontsize=11)
    cb = fig.colorbar(im, ax=axs, shrink=0.6)
    cb.set_label("standing water depth (mm), pour test (grey: cover top height)")
    fig.savefig(OUT, dpi=110)
    print(OUT)


if __name__ == "__main__" and "--slant" not in sys.argv:
    main()


SLANT = os.path.join(os.path.dirname(OUT), "tls2v2_pour_test_slant.png")


def slant(angle=None):
    """Issue #81: module + bracket turned about the spindle axis by the bed angle (receiver side
    up), standing water in blue, without (v2.6) and with (v2.7) the drain chamfers."""
    import tls2v2 as T
    angle = T.BED_TILT_DEG if angle is None else angle
    h = 1.0
    cases = [("v2.6, no drain chamfers", {"DRAIN_FILL": False, "COVER_FILLS": {}}),
             ("v2.7, drain chamfers", {"DRAIN_FILL": True, "COVER_FILLS": None})]
    fig, axs = plt.subplots(2, 2, figsize=(12, 10), layout="constrained")
    for c, (title, ov) in enumerate(cases):
        L, log, _ = S.capture(ov)
        for r, (mod, s) in enumerate((("rx", 1), ("tx", -1))):
            occ, lo, _ = S.voxelise(log, [f"tls2v2_{mod}_tray", f"tls2v2_{mod}_cover"], T.bracket_shapes(L, s), h)
            R = traps.tilted(occ, angle)
            A, d, _ = traps.top_traps(R, h)
            W = traps.wet_local(occ, angle, h)
            Wr = traps.tilted(W, angle)
            ax = axs[r, c]
            ax.imshow(np.where(R.any(1).T, 0.55, 1.0), origin="lower", cmap="Greys_r", vmin=0, vmax=1)
            ax.imshow(np.where(Wr.any(1).T, 1.0, np.nan), origin="lower", cmap="Blues", vmin=0, vmax=1.2)
            ax.set_title(f"{title}: {mod} module + bracket\n{A:.0f} mm² hold water (blue), deepest {d:.0f} mm", fontsize=10)
            ax.set_xticks([])
            ax.set_yticks([])
            ax.set_xlabel("view along the spindle axis; up is up")
    fig.suptitle(f"Pour test on a {angle:g}° slant bed (assumed), receiver side up "
                 "(prediction from the CAD prisms, 1 mm voxels)", fontsize=11)
    fig.savefig(SLANT, dpi=100)
    print(SLANT)


if __name__ == "__main__" and "--slant" in sys.argv:
    slant()
