"""TLS-mini tolerance Monte Carlo + simulated calibration with a cheap artifact set
(prediction, not measurement).  Reuses mc_builds (make_build, Fit, calibrate, evaluate,
build_field) with mini assumptions.

    INTUISCAN_PARAMS=params/tlsmini.yaml python3 -m sim.optics.mc_mini --n 100

Calibration set (docs/optics/mini.md sec. 6):
  datum:  one certified DIN 2269 gauge pin D 3 mm on the spindle axis (both edges in
          view), read 20 times.
  scale / distortion: precision steel balls (grade G10, ISO 3290-1 / DIN 5401) carried
          across the field by the cross-slide on a strip (centres = nuisance parameters,
          only g(u_top) - g(u_bot) = D_ball is used, as mc_builds does for translated
          pins).  Under collimated light a ball's silhouette is its equator; the
          equator is found by a Z search (error dz -> R - sqrt(R^2 - dz^2), < 0.05 um
          for dz <= 20 um, R >= 1.5 mm, included as a bias term).
  Ball diameter knowledge (two cases):
     "gauge":   lot sub-gauge marked on the box (interval 1 um) -> lot mean known to
                +-0.5 um (uniform), lot variation VDwL 0.5 um, single-ball variation
                VDws 0.25 um, sphericity 0.25 um.  sigma_D ~ 0.40 um [calculated from
                the G10 row; the table transcription is UNVERIFIED, see mini.md].
     "nominal": sub-gauge unknown -> uniform +-9 um (G10 sorting range -9..+9 um)
                -> sigma_D 5.2 um.
  Extra case "lensmatch": L1 and L2 EFL errors drawn independently (+-5 %): the
  magnification error m - 1 = f2/f1 - 1 is absorbed by the calibration.
"""
from __future__ import annotations

import argparse
import copy
import json
import os

import numpy as np

from . import mc_builds as MB
from .receiver import load_params

HERE = os.path.dirname(os.path.abspath(__file__))

BALL_SIGMA = {"gauge": 0.40, "nominal": 5.2}       # um, see module doc

A_MINI = copy.deepcopy(MB.ASSUMPTIONS)
A_MINI.update(
    sigma_edge_um=0.20,          # per averaged reading [assumed, as TLS-1; e2e to confirm]
    sigma_pin_um=0.25,           # DIN 2269 pin with certificate, U(k=2) 0.5 um [assumed]
    sigma_Y_cal_mm=0.05,
    datum_pin_mm=3.0, datum_repeats=20,
    # (ball D mm, sigma um, positions) -- sizes cheap and common: 3, 6, 12.7, 25.4 mm
    cal_refs=[(3.0, 0.40, 20), (6.0, 0.40, 20), (12.7, 0.40, 10), (25.4, 0.40, 3)],
    required_field_mm=[-3.0, 25.2],          # two edges up to D 6, one edge up to R 25 (+ 8 px)
    required_field_relaxed_mm=[-2.5, 25.1],
    unseen_pins_mm=[0.5, 1.0, 2.0, 4.0, 5.0],
    poly_degree=7, spline_knots=6, pass_limit_dD_um=1.0,
)


def record(params, seed, ball="gauge", matched=False):
    S, pert = MB.make_build(params, "cheap_k9", seed)
    if matched:
        # L2 chosen from the same batch / by an EFL measurement: |f2/f1 - 1| <= 0.5 % [assumed]
        from . import designs as dz
        pert = copy.deepcopy(pert)
        pert["L2"]["f_rel"] = pert["L1"]["f_rel"] + float(np.random.default_rng(30_000_000 + seed).uniform(-0.005, 0.005))
        S = dz.TracedReceiver(params, pert, cfg=MB._cfg(params, True))
    field = MB.build_field(S)
    A = copy.deepcopy(A_MINI)
    A["cal_refs"] = [(D, BALL_SIGMA[ball], n) for D, _, n in A["cal_refs"]]
    rng = np.random.default_rng(20_000_000 + seed)
    g, info = MB.calibrate(S, rng, field, "poly", A)
    ev = MB.evaluate(S, g, rng, field, A)
    eps = ev["eps_um"]
    # one-edge diameter error at R = 25 (top edge at X = 25) and two-edge unseen pins
    i25 = np.argmin(np.abs(ev["X"] - 25.0))
    m_axis = float(-S.map(np.array([S.Xa]), np.array([0.0]), transmission=False)["magnification"][0])
    return dict(seed=seed, ball=ball, field=field, m_axis=m_axis,
                efl1=float(S.b["info"]["efl1"]), efl2=float(S.b["info"]["efl2"]),
                field_ok=bool(field[0] <= A["required_field_mm"][0] and field[1] >= A["required_field_mm"][1]),
                field_hi_ok=bool(field[1] >= A["required_field_mm"][1]),
                max_abs_eps_um=float(np.max(np.abs(eps))), rms_eps_um=float(np.sqrt(np.mean(eps ** 2))),
                dD_one_edge_R25_um=float(2 * eps[i25]) if ev["X"][i25] <= field[1] else float("nan"),
                max_abs_eps_y1_um=float(np.max(np.abs(ev["eps_y1_um"]))),
                dD_unseen_um=ev["dD_unseen_um"].tolist(),
                passed=bool(2 * np.max(np.abs(eps)) <= A["pass_limit_dD_um"]),
                X=ev["X"].tolist(), eps_um=eps.tolist())


def summarise(recs):
    a = lambda k: np.array([r[k] for r in recs], float)
    pc = lambda v: dict(p50=float(np.nanpercentile(v, 50)), p95=float(np.nanpercentile(v, 95)),
                        max=float(np.nanmax(v)))
    m = a("m_axis")
    return dict(n=len(recs), pass_frac_mapping=float(np.mean(a("passed"))),
                field_ok_frac=float(np.mean(a("field_ok"))), field_hi_ok_frac=float(np.mean(a("field_hi_ok"))),
                max_abs_eps_um=pc(a("max_abs_eps_um")), rms_eps_um=pc(a("rms_eps_um")),
                abs_dD_R25_um=pc(np.abs(a("dD_one_edge_R25_um"))),
                eps_y1_um=pc(a("max_abs_eps_y1_um")),
                m_minus_1_pct=dict(std=float(np.std(m - 1) * 100), min=float((m.min() - 1) * 100), max=float((m.max() - 1) * 100)),
                field_lo=pc(np.array([r["field"][0] for r in recs])),
                field_hi=dict(p5=float(np.percentile([r["field"][1] for r in recs], 5)),
                              p50=float(np.percentile([r["field"][1] for r in recs], 50))),
                unseen_abs_dD_um=pc(np.abs(np.array([r["dD_unseen_um"] for r in recs], float)).ravel()))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=100)
    a = ap.parse_args(argv)
    params = load_params()
    out = dict(assumptions=A_MINI, ball_sigma_um=BALL_SIGMA, cases={})
    recs_all = {}
    for case in ("gauge", "nominal", "gauge_matched"):
        ball = case.split("_")[0]
        recs = [record(params, s, ball, matched=case.endswith("matched")) for s in range(a.n)]
        recs_all[case] = recs
        out["cases"][case] = summarise(recs)
        print(case, json.dumps(out["cases"][case]), flush=True)
    with open(os.path.join(HERE, "out", "mini_mc_summary.json"), "w") as fh:
        json.dump(MB._clean(out), fh, indent=1)
    _figure(recs_all)


def _figure(recs_all):
    from .studies.common import plt, savefig, C
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.5))
    for r in recs_all["gauge"][:40]:
        axs[0].plot(r["X"], 2 * np.array(r["eps_um"]), color=C["blue"], lw=0.5, alpha=0.5)
    axs[0].axhspan(-1, 1, color=C["green"], alpha=0.1)
    axs[0].set(xlabel="X (mm)", ylabel="diameter-equivalent error 2*eps (um)",
               title="after ball calibration (sub-gauge known), 40 builds")
    for k, col in (("gauge", C["blue"]), ("nominal", C["orange"]), ("gauge_matched", C["green"])):
        v = np.sort([r["max_abs_eps_um"] * 2 for r in recs_all[k]])
        lab = {"gauge": "sub-gauge known, sigma_D 0.4 um", "nominal": "sub-gauge unknown, sigma_D 5.2 um",
               "gauge_matched": "sub-gauge known + L1/L2 EFL matched 0.5 %"}[k]
        axs[1].plot(v, np.linspace(0, 1, len(v)), color=col, label=lab)
    axs[1].axvline(1.0, color="#999", ls=":")
    axs[1].set_xscale("log")
    axs[1].set(xlabel="max |2 eps| over the field (um)", ylabel="fraction of builds", title="mapping error CDF")
    axs[1].legend(fontsize=7)
    m = np.array([r["m_axis"] for r in recs_all["gauge"]])
    hi = np.array([r["field"][1] for r in recs_all["gauge"]])
    lo = np.array([r["field"][0] for r in recs_all["gauge"]])
    axs[2].scatter((m - 1) * 100, hi, s=8, color=C["blue"], label="field top X")
    axs[2].scatter((m - 1) * 100, lo + 25, s=8, color=C["orange"], label="field bottom X + 25")
    mm = np.array([r["m_axis"] for r in recs_all["gauge_matched"]])
    axs[2].scatter((mm - 1) * 100, [r["field"][1] for r in recs_all["gauge_matched"]], s=8, color=C["green"],
                   label="field top, matched pair")
    axs[2].axhline(25.2, color=C["blue"], ls=":")
    axs[2].axhline(-3 + 25, color=C["orange"], ls=":")
    axs[2].set(xlabel="magnification error m - 1 (%) from L1/L2 EFL mismatch", ylabel="X (mm)",
               title="field vs lens mismatch (+-5 % EFL each)")
    axs[2].legend(fontsize=7)
    fig.suptitle("TLS-mini tolerance Monte Carlo, cheap K9 set (prediction)", fontsize=9)
    savefig(fig, "mini_mc_mapping.png")


if __name__ == "__main__":
    main()
