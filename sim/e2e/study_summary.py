"""What each error source costs on the diameter of the adopted design (issue #147): one
figure for the head of docs/sim/report.md, read from the result files of the other studies.

    python3 -m sim.e2e.study_summary

No outside reference: it only collects numbers (regression).
"""
from __future__ import annotations

import json

import numpy as np

from .figstyle import C, OUT, TEXT2, plt, save
from .params import REPO


def load(name, folder=OUT):
    return json.loads((folder / f"{name}.json").read_text())


def terms():
    """(text, um on D, held down by the design?), largest first within each group."""
    mc, cal = load("mc_tls2")["summary"], load("calib_b1_tls2")
    datum, ref = load("tls2_chuck_datum"), load("reference_tls2")["rows"]
    tr = load("transfer")["cases"]
    # receiver of params/tls2.yaml since 1.2.0 (docs/optics/cheap-lenses.md, option 2)
    opt = load("cheap_lenses", REPO / "sim" / "optics" / "out")["options"]
    opt = opt["2 L1 double-convex f200 + plano f150"]["mc"]
    g = lambda k: abs(cal["geometries"][k]["fit"]["err_one_um"])
    depth = max(abs(cal["depth"][k]["fit"]["err_one_um"]) for k in ("-0.5", "+0.5"))
    worst = max(max(c["left_max_um"].values()) for c in tr.values())
    hour = next(r for r in ref if r["minute"] == 60)
    warm = datum["summary_after_4h_warmup"]["chuck datum before every scan"]["20.0"]["p95"]
    cold = next(v for k, v in datum.items() if "cold" in k)["chuck datum before every scan"]["20.0"]["p95"]
    held = [("calibration with set B, certificates included, p95", opt["dD_max_p95_um"]),
            ("centerline from the chuck band, warm machine, p95", warm),
            ("one frame, Ø20, median build (1 σ)", mc["repeatability"]["A_fit 20_one"]["median_um"]),
            ("30 builds, perfect certificates, drift compensated, p95", mc["C_fit"]["p95_abs_um"])]
    not_held = [("turned surface, Ra 1.6", g("turned Ra 1.6 D 20")),
                ("centerline from the chuck band, cold start, p95", cold),
                ("no centerline reading for 1 h", abs(hour["err_D_frozen_um"])),
                ("100 µm speck that came after the flat", g("speck 100 µm on window at edge, after flat")),
                ("matte steel, calibrated on polished pins", g("matte steel D 20")),
                ("spindle axis 0.5 mm nearer or farther", depth),
                ("light down 25 %, worst sensor assumption", 2 * worst)]
    key = lambda t: -t[1]
    return [(*t, True) for t in sorted(held, key=key)] + [(*t, False) for t in sorted(not_held, key=key)]


def main(argv=None):
    T = terms()
    fig, ax = plt.subplots(figsize=(9.5, 4.4))
    y = -np.arange(len(T)) - np.array([0 if t[2] else 1 for t in T])
    ax.barh(y, [t[1] for t in T], color=[C[0] if t[2] else C[1] for t in T], height=0.62)
    for yy, t in zip(y, T):
        ax.text(t[1] + 0.12, yy, f"{t[1]:.1f}", va="center", fontsize=8)
    ax.axvline(3, color=TEXT2, ls="--", lw=1)
    ax.text(3.08, y[-1] - 0.75, "3 µm target", fontsize=8, color=TEXT2, va="center")
    ax.set_yticks(y, [t[0] for t in T], fontsize=8)
    ax.set_axisbelow(True)
    ax.grid(axis="y", visible=False)
    n = sum(t[2] for t in T)
    ax.text(13.2, y[0], "what is left in normal use", color=C[0], ha="right", va="center", fontsize=9)
    ax.text(13.2, y[n] - 1, "what to avoid or correct", color=C[1], ha="right", va="center", fontsize=9)
    ax.set(xlim=(0, 13.4), ylim=(y[-1] - 1.1, 0.6), xlabel="error on the diameter (µm)", title="TLS-2e: what each error source costs")
    save(fig, "error_terms_tls2.png")
    for t in T:
        print(f"{t[1]:6.2f}  {t[0]}")


if __name__ == "__main__":
    main()
