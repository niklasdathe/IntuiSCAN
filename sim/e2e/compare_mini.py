"""TLS-1 vs TLS-mini side by side from the end-to-end results (no new simulation).

    python3 -m sim.e2e.compare_mini     # reads sim/e2e/out/*.json and sim/e2e/out/mini/*.json

Writes docs/figures/sim/mini_vs_tls1.png and sim/e2e/out/mini/compare.json.  All values
are predictions of the simulation (docs/sim/report.md, docs/sim/mini-report.md).
"""
from __future__ import annotations

import json

import numpy as np

from .figstyle import BASE_OUT, C, FIG, TEXT2, plt

SETS = {"TLS-1": BASE_OUT, "TLS-mini": BASE_OUT / "mini"}


def load(d, name):
    try:
        return json.loads((d / name).read_text())
    except Exception:
        return None


def summary(d):
    out = {}
    c = load(d, "calib_b1.json")
    if c:
        sz = sorted(c["sizes"].items(), key=lambda x: float(x[0]))
        out["sizes"] = [(float(D), v["fit"]["err_one_um"], v["fit"]["err_two_um"], v["fit"]["frame_std_D_um"]) for D, v in sz]
        out["depth_one"] = {k: v["fit"]["err_one_um"] for k, v in c["depth"].items()}
        out["depth_two"] = {k: v["fit"]["err_two_um"] for k, v in c["depth"].items()}
        out["temp_one"] = {k: v["fit"]["err_one_um"] for k, v in c["temperature"].items()}
        out["geom"] = {k: v["fit"]["err_one_um"] for k, v in c["geometries"].items()}
        out["cal_degree"] = c["calibration"]["fit"]["degree"]
    m = load(d, "mc.json")
    if m and "summary" in m:
        out["mc"] = {k: v for k, v in m["summary"].items() if k != "repeatability"}
        out["rep"] = m["summary"]["repeatability"]
        out["n_builds"] = len(m["builds"])
    p = load(d, "profile.json")
    if p:
        out["profile"] = {k: v["stats"] for k, v in p["parts"].items()}
    dt = load(d, "datum.json")
    if dt:
        out["datum"] = dt["thermal"]
        out["datum_time"] = {k: float(np.min(v)) for k, v in dt["time"]["strategies"].items()}
    s = load(d, "sensor.json")
    if s:
        out["light"] = s["budget"]
    return out


def main(argv=None):
    S = {k: summary(d) for k, d in SETS.items()}
    (BASE_OUT / "mini").mkdir(parents=True, exist_ok=True)
    (BASE_OUT / "mini" / "compare.json").write_text(json.dumps(S, indent=1, default=float))
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.6))
    cols = {"TLS-1": C[0], "TLS-mini": C[1]}
    for k, s in S.items():
        if "sizes" in s:
            D = np.array([r[0] for r in s["sizes"]])
            e = np.array([r[1] for r in s["sizes"]], float)
            ok = np.isfinite(e) & (np.abs(e) < 15)
            axs[0].semilogx(D[ok], e[ok], "o-", ms=3, color=cols[k], label=f"{k} (one edge, fit)")
        if "mc" in s:
            cfg = ["A_fit", "B_fit", "C_fit"]
            x = np.arange(3) + (0.0 if k == "TLS-1" else 0.38)
            axs[1].bar(x, [s["mc"][c]["pass_frac_3um"] * 100 for c in cfg], width=0.36, color=cols[k],
                       label=f"{k} ({s['n_builds']} builds)")
        if "rep" in s:
            keys = [kk for kk in s["rep"] if kk.startswith("B_fit")]
            x = np.arange(len(keys)) + (0.0 if k == "TLS-1" else 0.38)
            axs[2].bar(x, [s["rep"][kk]["median_um"] for kk in keys], width=0.36, color=cols[k], label=k)
            axs[2].set_xticks(np.arange(len(keys)) + 0.19, [kk.replace("B_fit ", "").replace("_", " ") for kk in keys])
    axs[0].axhspan(-3, 3, color=C[2], alpha=0.08)
    axs[0].set(xlabel="D (mm)", ylabel="diameter error (um)", title="frozen calibration, build 1, unseen + cal sizes")
    axs[0].legend(fontsize=7)
    axs[1].set_xticks(np.arange(3) + 0.19, ["A (base cal)", "B (dense cal)", "C = B + tempco"])
    axs[1].set(ylabel="readings with |dD| <= 3 um (%)", title="Monte Carlo, 0-60 min after calibration")
    axs[1].legend(fontsize=7)
    axs[2].axhline(0.5, color=TEXT2, ls=":")
    axs[2].set(ylabel="single-frame std of D (um), median build", title="static repeatability (fit)")
    axs[2].legend(fontsize=7)
    fig.text(0.995, 0.005, "simulation (prediction)", ha="right", va="bottom", fontsize=7, color=TEXT2)
    fig.tight_layout()
    fig.savefig(FIG / "mini_vs_tls1.png")
    plt.close(fig)
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk in ("mc", "rep", "profile", "cal_degree")} for k, v in S.items()},
                     indent=1, default=float)[:6000])


if __name__ == "__main__":
    main()
