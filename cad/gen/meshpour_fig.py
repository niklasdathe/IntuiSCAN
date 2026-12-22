"""Pour test on the tessellated v3 modules against the bed tilt (issue #85):
docs/figures/cad/tls2v3_pour_mesh.png.

    python3 cad/gen/meshpour_fig.py      # after tls2v3.py

Windows bonded inside the wall (PR 106): numbers of the meshpour run on that geometry, recorded
here because the generator no longer builds it. Windows outside: cad/reports/tls2v3.json.
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
INSIDE = {"rx": {-60: 36.5, -45: 27.0}, "tx": {45: 27.0, 60: 36.5}}     # mm2, others 0


def main():
    r = json.load(open(os.path.join(HERE, "..", "reports", "tls2v3.json")))
    ang = [float(a) for a in r["pour_mesh_rx"]]
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.4), sharey=True)
    for ax, mod, nm in zip(axs, ("rx", "tx"), ("receiver", "illuminator")):
        old = [INSIDE[mod].get(int(a), 0.0) for a in ang]
        new = [r[f"pour_mesh_{mod}"][f"{a:g}"]["trap_area_mm2"] for a in ang]
        x = range(len(ang))
        ax.bar([i - 0.2 for i in x], old, 0.38, color="#c9a227", label="window bonded inside the wall (PR 106)")
        ax.bar([i + 0.2 for i in x], new, 0.38, color="#2f6db5", label="window bonded outside (this PR)")
        for i, v in enumerate(new):
            ax.text(i + 0.2, v + 0.6, f"{v:g}", ha="center", fontsize=8, color="#222")
        ax.set_xticks(list(x), [f"{a:g}" for a in ang], fontsize=9)
        ax.set_xlabel("bed tilt (deg; + lifts the receiver side)", fontsize=9)
        ax.set_title(f"{nm}: standing coolant on the outside (mm2)", fontsize=10, loc="left")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    axs[0].legend(fontsize=8, frameon=False, loc="upper center")
    fig.suptitle("Pour test on the tessellated solids, voxels 0.5 mm (prediction)", fontsize=11, x=0.01, ha="left")
    fig.tight_layout()
    out = os.path.join(HERE, "..", "..", "docs", "figures", "cad", "tls2v3_pour_mesh.png")
    fig.savefig(out, dpi=110)
    print(out)


if __name__ == "__main__":
    main()
