"""Temporal speck check (issue #38) on the real-ray simulation.

A 50 um-class speck (Gaussian dip 10.6 %, sigma 0.09 mm; geometric model of
study_imaging.windows_contamination) settles on the receiver window after the flat,
centred 0.016-0.224 mm into the shadow of the top edge of a 20 mm shaft: the per-frame
check cannot see it (issue #38). Two captures of 60 frames each:

* shoulder: Z traverse from z = -11 to -5 over the 20 -> 14 mm shoulder at z = -8, so
  the edge moves 3 mm and the speck pixels are open beam in the 14 mm frames;
* static: the 20 mm diameter only (the stated limit: speck pixels never open).

Edges come from the Rust runtime (sim/e2e/pipeline.edges); the figure shows the edge
bias of the 20 mm frames and the fraction of them with edges-v1 bit 6.
Output: docs/figures/runtime_speck_temporal.png, sim/e2e/out/speck_temporal.json.
"""
from __future__ import annotations

import json
import tempfile
from pathlib import Path

import numpy as np

from . import campaign as C
from . import params as P
from . import pipeline as PL
from . import scenes as S
from .figstyle import C as COL, OUT, TEXT2, plt
from .params import REPO

UM_PER_PX = 16.0  # nominal object pixel (params receiver.magnification -0.5, 8 um pitch)


def run_case(p, case, off, root):
    rng = np.random.default_rng(5)
    sp = None if off is None else [(10.0 + off, 0.106, 0.09)]
    b = C.standard_build(p, 3, specks=sp, specks_in_flat=False)
    S.write_dark_flat(b, root, rng)
    n = 60
    m = S.Machine(seed=1, vz=(6.0 * b.frame_rate / n) if case == "shoulder" else 0.0)
    part = S.Part("stepped", D=20.0, steps=((-8.0, 0.0, 14.0),))
    shot = S.Shot(n=n, z0=-11.0 if case == "shoulder" else -10.0)
    S.capture(b, m, part, shot, root / "cap", rng)
    e = PL.edges(root / "cap")
    # Edges of the 20 mm diameter, away from the shoulder transition.
    big = e["z_mm"] < -8.2
    return dict(u=float(np.mean(e["u_px"][big])), n=int(big.sum()),
                flagged=int(np.sum((e["flags"][big] & 64) != 0)),
                flagged_all=int(np.sum((e["flags"] & 64) != 0)), edges=int(len(e["u_px"])))


def main():
    p = P.load()
    offs = [round(-0.016 * k, 3) for k in range(1, 15)]
    res = {}
    with tempfile.TemporaryDirectory() as td:
        for case in ("shoulder", "static"):
            clean = run_case(p, case, None, Path(td) / f"{case}_clean")
            rows = []
            for off in offs:
                r = run_case(p, case, off, Path(td) / f"{case}_{off}")
                r["off_mm"] = off
                r["bias_um"] = (r["u"] - clean["u"]) * UM_PER_PX
                rows.append(r)
                print(case, off, r, flush=True)
            res[case] = dict(clean=clean, rows=rows)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "speck_temporal.json").write_text(json.dumps(res, indent=1))
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.3))
    for i, case in enumerate(("static", "shoulder")):
        rows = res[case]["rows"]
        x = [r["off_mm"] for r in rows]
        y = [abs(r["bias_um"]) for r in rows]
        f = [r["flagged"] / r["n"] for r in rows]
        lab = "one diameter (no motion)" if case == "static" else "Z traverse over a shoulder"
        ax[0].plot(x, y, "-", color=COL[i], lw=1, label=lab)
        for xx, yy, ff in zip(x, y, f):
            ax[0].plot(xx, yy, "o", ms=5, color=COL[i], mfc=COL[i] if ff > 0.5 else "white")
        ax[1].plot(x, [100 * v for v in f], "o-", ms=4, color=COL[i], label=lab)
        c = res[case]["clean"]
        ax[1].plot([0.0], [100 * c["flagged_all"] / max(c["edges"], 1)], "s", ms=6, color=COL[i])
    ax[0].set(title="edge bias of the 20 mm frames (filled = flagged)",
              xlabel="speck centre - edge (mm, negative = in the shadow)", ylabel="|bias| (µm)")
    ax[0].legend(fontsize=7)
    ax[1].set(title="frames with bit 6 (square at 0 = clean window)",
              xlabel="speck centre - edge (mm)", ylabel="flagged (%)", ylim=(-5, 105))
    ax[1].legend(fontsize=7)
    fig.text(0.995, 0.005, "simulation (prediction): real-ray receiver, Rust runtime",
             ha="right", va="bottom", fontsize=7, color=TEXT2)
    fig.tight_layout()
    fig.savefig(REPO / "docs" / "figures" / "runtime_speck_temporal.png")
    plt.close(fig)


if __name__ == "__main__":
    main()
