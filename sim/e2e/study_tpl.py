"""Issue #42 — build-to-build robustness of the `tpl` (measured ESF template) method.

Per build (seed s, the same 'standard_build' as study_mc): the 10-pin calibration set A,
unseen sizes (study_mc.TESTS) at t = 0 in calibration conditions (no thermal drift, so
the head-temperature term of study_mc drops out and only the estimator and the map are
compared), and stationary repeatability (Ø20 one edge, Ø4.5 two edges, 100 frames).
Captures are written once and cached under /tmp/e2e/tpl/b<s>; the calibration and the
edges come from the ACTUAL Rust CLI (target/release/intuiscan), and optionally from a
second, baseline CLI binary (`--baseline-cli`, e.g. built from an older commit) on the
same captures.  Scoring reads truth.json; the estimator does not.  Predictions only.
The builds are TLS-1 (`params/tls1.yaml`, the design the results of issues #42 and #60
were found on; `--params` selects another set, cached separately).

    python -m sim.e2e.study_tpl --n 8 [--baseline-cli /path/to/old/intuiscan]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from . import campaign as K
from . import params as P
from . import pipeline as PL
from . import scenes as S
from .figstyle import C, OUT, TEXT2, plt, save
from .study_mc import TESTS

ROOT = Path("/tmp/e2e/tpl")
TLS1 = P.REPO / "params" / "tls1.yaml"


def write_build(p, seed, tag="tls1"):
    root = ROOT / (f"b{seed}" if tag == "tls1" else f"{tag}_b{seed}")
    if (root / "done").exists():
        return root
    rng = np.random.default_rng(5000 + seed)
    b = K.standard_build(p, seed)
    K.write_cal_set(b, K.cal_machine(seed=seed), root / "cal", rng)
    S.write_dark_flat(b, root / "t", rng, n=64)
    mt = K.cal_machine(seed=seed, rpm=120.0)
    for D in TESTS:
        S.capture(b, mt, S.Part("pin", D=D), S.Shot(n=63, z0=-10.0, theta0=rng.uniform(0, 6.28)),
                  root / "t" / f"D{D:g}", rng)
    ms = K.cal_machine(seed=seed, rpm=0.0)
    for D in (20.0, 4.5):
        S.capture(b, ms, S.Part("pin", D=D), S.Shot(n=100, z0=-10.0, theta0=rng.uniform(0, 6.28)),
                  root / "t" / f"rep{D:g}", rng)
    (root / "done").write_text("ok")
    return root


def score(root, cli, tag):
    PL.CLI, PL.BACKEND = Path(cli), "cli"
    cal = root / f"calib_{tag}.json"
    cj = PL.calibrate(root / "cal" / "artifacts.json", [root / "cal" / f"pin{D:g}" for D in K.CAL_D], cal)
    out = {"degree": {m: cj["maps"][m]["degree"] for m in cj["maps"]}, "template": cj.get("template")}
    for m in ("fit", "tpl"):
        errs = []
        for D in TESTS:
            c = root / "t" / f"D{D:g}"
            tr = json.loads((c / "truth.json").read_text())
            Dt = float(np.mean([f["D_true_mm"] for f in tr["frames"]]))
            _, top, _ = PL.per_frame(PL.edges(c, m, cal))
            errs.append(float((2 * np.nanmean(top) - Dt) * 1e3))
        _, top, _ = PL.per_frame(PL.edges(root / "t" / "rep20", m, cal))
        _, t2, b2 = PL.per_frame(PL.edges(root / "t" / "rep4.5", m, cal))
        out[m] = {"err_um": errs, "rep20_one_um": float(np.nanstd(2 * top, ddof=1) * 1e3),
                  "rep4.5_two_um": float(np.nanstd(t2 - b2, ddof=1) * 1e3)}
    return out


def summarise(builds, tag):
    s = {}
    for m in ("fit", "tpl"):
        e = np.array([b[tag][m]["err_um"] for b in builds])
        r1 = np.array([b[tag][m]["rep20_one_um"] for b in builds])
        r2 = np.array([b[tag][m]["rep4.5_two_um"] for b in builds])
        s[m] = {"build_to_build_std_um_t0": float(np.std(e, ddof=1)), "rms_um": float(np.sqrt(np.mean(e ** 2))),
                "max_abs_um": float(np.abs(e).max()), "rep20_one_median_um": float(np.median(r1)),
                "rep20_one_max_um": float(r1.max()), "rep4.5_two_median_um": float(np.median(r2)),
                "rep4.5_two_max_um": float(r2.max())}
    return s


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=8)
    ap.add_argument("--cli", default=str(PL.CLI))
    ap.add_argument("--baseline-cli", default=None)
    ap.add_argument("--params", default=str(TLS1))
    ap.add_argument("--plot-only", action="store_true")
    a = ap.parse_args(argv)
    if a.plot_only:
        return plot(json.loads((OUT / "tpl.json").read_text()))
    p = P.load(a.params)
    tag = Path(a.params).stem
    builds = []
    for seed in range(1, a.n + 1):
        root = write_build(p, seed, tag)
        b = {"seed": seed, "after": score(root, a.cli, "after")}
        if a.baseline_cli:
            b["before"] = score(root, a.baseline_cli, "before")
        builds.append(b)
        print(f"[tpl] build {seed}: tpl {np.round(b['after']['tpl']['err_um'], 2)}", flush=True)
    d = {"params": Path(a.params).name, "tests_mm": TESTS, "cal_A": K.CAL_D, "builds": builds,
         "summary": {t: summarise(builds, t) for t in ("before", "after") if t in builds[0]}}
    suffix = "" if tag == "tls1" else f"_{tag}"
    (OUT / f"tpl{suffix}.json").write_text(json.dumps(d, indent=1))
    plot(d, suffix)


def plot(d, suffix=""):
    builds = d["builds"]
    tags = [t for t in ("before", "after") if t in builds[0]]
    fig, ax = plt.subplots(1, 3, figsize=(13.0, 3.8), gridspec_kw={"width_ratios": [1.25, 1, 1]})
    # (a) unseen-size errors at t = 0, all builds
    cols = [("fit", "after", C[0], "fit"), ("tpl", "before", C[1], "tpl, before"), ("tpl", "after", C[2], "tpl, after")]
    cols = [c for c in cols if c[1] in tags]
    for i, (m, t, col, lab) in enumerate(cols):
        e = np.array([b[t][m]["err_um"] for b in builds])
        x = np.arange(len(d["tests_mm"])) + (i - (len(cols) - 1) / 2) * 0.24
        for j in range(e.shape[0]):
            ax[0].scatter(x, e[j], s=12, color=col, alpha=0.8, label=lab if j == 0 else None, zorder=3)
        sd = d["summary"][t][m]["build_to_build_std_um_t0"]
        ax[0].text(0.02, 0.97 - 0.07 * i, f"{lab}: build-to-build std {sd:.2f} µm", transform=ax[0].transAxes,
                   color=col, va="top", fontsize=8)
    ax[0].set_xticks(range(len(d["tests_mm"])), [f"Ø{D:g}" for D in d["tests_mm"]])
    ax[0].set(title=f"unseen sizes, t = 0, {len(builds)} {d.get('params', 'tls1.yaml')} builds (cal set A)", ylabel="ΔD (µm)")
    ax[0].axhline(0, color=TEXT2, lw=0.8)
    ax[0].legend(loc="lower left", fontsize=8)
    # (b) template of build 1: before (binned) vs after (P-spline), derivative
    for t, col in (("before", C[1]), ("after", C[2])):
        if t not in tags or not builds[0][t]["template"]:
            continue
        tp = builds[0][t]["template"]
        e = np.array(tp["esf"])
        dd = tp["d0_px"] + tp["step_px"] * np.arange(len(e))
        ax[1].plot(0.5 * (dd[1:] + dd[:-1]), np.diff(e) / tp["step_px"], color=col, lw=1.0,
                   label=f"{t}: σ {tp['sigma_px']:.2f} px")
    ax[1].set(title="build 1 template, dE/dd (line spread)", xlabel="d (px)", xlim=(-8, 8), ylim=(-0.1, 0.35))
    ax[1].legend(fontsize=8)
    # (c) width table of build 1
    tp = builds[0]["after"]["template"]
    if tp and tp.get("width_u_px"):
        ax[2].plot(tp["width_u_px"], tp["width_px"], "o-", color=C[2], ms=4)
        ax[2].axhline(tp["sigma_px"], color=TEXT2, lw=0.8, ls="--")
        ax[2].text(tp["width_u_px"][0], tp["sigma_px"] + 0.005, "template width", color=TEXT2, fontsize=8)
    ax[2].set(title="build 1 width table (erf σ per calibration edge)", xlabel="u (px)", ylabel="σ (px)")
    save(fig, f"tpl_builds{suffix}.png")


if __name__ == "__main__":
    main()
