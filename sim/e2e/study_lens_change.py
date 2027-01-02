"""What the double-convex first receiver lens (params/tls2.yaml 1.2.0) changes against the two
plano-convex lenses of 1.1.0 (issue #169): the 30-build results of both side by side.

    python3 -m sim.e2e.study_lens_change

Reads the records *_v1.1.0 and *_v1.2.0, both of the unity output of the sensor board.  Lens 1.1.0
cannot be run again from params/tls2.yaml.  No outside reference: it only collects numbers
(regression).
"""
from __future__ import annotations

import json

import numpy as np

from .figstyle import C, OUT, TEXT2, plt, save

OLD, NEW = "1.1.0, two plano-convex", "1.2.0, double-convex first"


def load(name):
    return json.loads((OUT / f"{name}.json").read_text())


def errors(mc, key="C_fit"):
    """All |D errors| (um) of one configuration, sorted."""
    return np.sort(np.abs([v for b in mc["builds"] for e in b["err"][key].values() for v in e]))


def main(argv=None):
    mc = {OLD: load("mc_tls2_v1.1.0"), NEW: load("mc_tls2_v1.2.0_30")}
    cal = {OLD: load("calib_b1_tls2_v1.1.0"), NEW: load("calib_b1_tls2_v1.2.0")}
    fig, ax = plt.subplots(1, 3, figsize=(12.5, 3.8))
    for c, (k, d) in zip((C[1], C[0]), mc.items()):
        e = errors(d)
        ax[0].plot(e, np.arange(1, len(e) + 1) / len(e) * 100, color=c, lw=2,
                   label=f"{k}: 95 % within {np.percentile(e, 95):.2f} µm")
        rep = np.sort([b["repeatability_um"]["A_fit"]["20_one"] for b in d["builds"]])
        ax[1].plot(np.arange(1, len(rep) + 1), rep, "o-", ms=3.5, lw=1.2, color=c,
                   label=f"{k}: {np.sum(rep <= 0.5)} of {len(rep)} within 0.5 µm")
        dep = cal[k]["depth"]
        y = sorted(dep, key=float)
        ax[2].plot([float(v) for v in y], [dep[v]["fit"]["err_one_um"] for v in y], "o-", ms=4, color=c, label=k)
        print(f"[lens_change] {k}: p95 {np.percentile(e, 95):.3f} um, max {e[-1]:.3f} um, n {len(e)}")
    ax[0].axhline(95, color=TEXT2, ls=":", lw=0.8)
    ax[0].set(title="30 builds, temperature compensated (target 3 µm)", xlabel="|D error| (µm)",
              ylabel="readings below (%)", ylim=(0, 101), xlim=(0, None))
    ax[1].axhline(0.5, color=TEXT2, ls="--", lw=0.8)
    ax[1].set(title="one frame, Ø20, one edge", xlabel="builds, best to worst", ylabel="std of D (µm)", ylim=(0, 0.75))
    ax[2].axhspan(-3, 3, color="#eeeeee", zorder=-1)
    ax[2].set(title="spindle axis nearer or farther than calibrated (build 1)",
              xlabel="axis offset along the light, Y (mm)", ylabel="D error (µm), grey: ±3 µm")
    for a in ax:
        a.legend(fontsize=7, loc="lower right" if a is ax[0] else "best")
    save(fig, "lens_change_tls2.png")


if __name__ == "__main__":
    main()
