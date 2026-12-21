"""Task 6: tolerance analysis and seeded Monte Carlo of the geometric mapping, with a
simulated calibration (prediction, not measurement).

    python -m sim.optics.mc_builds              # N = 200 builds per tolerance set
    python -m sim.optics.mc_builds --n 50 --dump 20

Per build (seed s):
  1. perturbation = receiver.sample_perturbation(s, set)        (justified in design.md sec. 7)
  2. traced mapping u(X, Y) on a grid (X in 0.5 mm steps over the field, Y in -2..2 mm)
  3. simulated calibration, no ground truth used by the fit:
       datum: a pin (D = 1 mm, between centres) with both edges in view, read 20 times;
              the centerline X = 0 is the mean of g(u_top) and g(u_bottom).
       scale/distortion: certified pins D = 5, 10, 16 mm (20 unknown positions each)
              and a 50 mm gauge block seen edge-on (6 positions), both edges in view;
              the fit only uses
              g(u_top) - g(u_bottom) = D_certified  ("known length shifted across the
              field": the positions are nuisance parameters that cancel).
       model: g(u) = Legendre polynomial of degree 7 in u (or a cubic B-spline, 6 knots).
       errors: edge reading noise sigma_e (object space, per averaged reading), pin
              certificate sigma_D, pin depth jitter sigma_Y (stage straightness), all
              ASSUMED and listed in OUT["assumptions"].
  4. test on unseen points: X grid at Y ~ U(-0.05, 0.05) mm (runout), unseen pin
     diameters 0.5, 2, 3, 8 mm on the axis, one-edge radii up to the field edge, and the
     error if the edge lies 1 mm off the calibration plane.

Pass criterion (mapping share of the 3 um diameter budget, ASSUMED allocation):
  |2 * eps(X)| <= 1.0 um over the whole field (eps = residual X error after calibration).

Outputs: sim/optics/out/builds_seedXXXX.json (first --dump builds of the default set),
sim/optics/out/mc_summary.json, docs/figures/optics/mc_mapping.png,
docs/figures/optics/tolerance_sensitivity.png.
"""
from __future__ import annotations

import argparse
import copy
import json
import os

import numpy as np
from numpy.polynomial import legendre as L
from scipy.interpolate import BSpline

from .receiver import load_params, sample_perturbation, TOLERANCE_SETS, DEFAULT_TOLERANCE_SET
from . import designs as dz

HERE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.path.join(HERE, "out")

ASSUMPTIONS = dict(
    sigma_edge_um=0.20,       # per averaged calibration reading, object space [assumed; e2e to confirm]
    sigma_pin_um=0.25,        # certified diameter, U(k=2) = 0.5 um (DAkkS certificate) [assumed]
    sigma_Y_cal_mm=0.05,      # depth jitter of a translated pin (stage straightness) [assumed]
    Y_meas_halfwidth_mm=0.05,  # depth spread of measured edges (runout, centres) [assumed]
    datum_pin_mm=1.0, datum_repeats=20,     # BOM fit pin D1 between centres
    # (length mm, certificate sigma um, positions): DIN 2269 class-1 pins with DAkkS
    # certificates and a 50 mm ISO 3650 gauge block seen edge-on (docs/bom/bom.md (d));
    # certificate sigmas ASSUMED (block value unverified)
    cal_refs=[(5.0, 0.25, 20), (10.0, 0.25, 20), (16.0, 0.25, 20), (50.0, 0.15, 6)],
    required_field_mm=[-4.0, 50.0],          # pins <= 8 mm with both edges, R50
    required_field_relaxed_mm=[-3.5, 49.5],  # pins <= 7 mm, R49.5
    unseen_pins_mm=[0.5, 2.0, 3.0, 8.0],
    poly_degree=7, spline_knots=6,
    pass_limit_dD_um=1.0,
)

SETS = {
    "edmund": dict(tol="edmund", align=True),
    "cheap_k9": dict(tol="cheap_k9", align=True),
    # commodity lenses placed at their NOMINAL focus without the alignment step
    "cheap_k9_unaligned": dict(tol="cheap_k9", align=False, stop_dy=0.5),
}


def _cfg(params, align):
    c = dz._cfg_from_params(params, "bitelecentric")
    c["align"] = {"stop_to_focus": align, "L2_to_stop": align}
    return c


def make_build(params, set_name, seed):
    spec = SETS[set_name]
    tol = copy.deepcopy(TOLERANCE_SETS[spec["tol"]])
    if "stop_dy" in spec:
        tol["stop"]["dy"] = ("n", spec["stop_dy"])
    pert = sample_perturbation(seed, tol)
    S = dz.TracedReceiver(params, pert, cfg=_cfg(params, spec["align"]))
    return S, pert


class Fit:
    """g(u): X from the sensor coordinate u (mm)."""

    def __init__(self, kind, umax, deg=7, knots=6):
        self.kind, self.umax, self.deg = kind, umax, deg
        if kind == "spline":
            k = 3
            inner = np.linspace(-1, 1, knots + 2)[1:-1]
            self.t = np.r_[[-1.0001] * (k + 1), inner, [1.0001] * (k + 1)]
            self.k = k
        self.c = None

    def basis(self, u):
        x = np.clip(np.asarray(u) / self.umax, -1.0, 1.0)
        if self.kind == "poly":
            return L.legvander(x, self.deg)
        return BSpline.design_matrix(x, self.t, self.k).toarray()

    def __call__(self, u):
        return self.basis(u) @ self.c


def calibrate(S, rng, field, kind="poly", A=ASSUMPTIONS):
    """Simulated calibration on build S. Returns the fitted g and the raw data."""
    m = 0.5
    se, sp, sy = A["sigma_edge_um"] * 1e-3, A["sigma_pin_um"] * 1e-3, A["sigma_Y_cal_mm"]
    Xlo, Xhi = field
    rows, rhs, w = [], [], []
    umax = S.npx * S.pitch / 2
    g = Fit(kind, umax, A["poly_degree"], A["spline_knots"])
    # translated certified pins (unknown centres)
    tops, bots, Ds, Ws = [], [], [], []
    for D, sig_um, npos in A["cal_refs"]:
        sD = sig_um * 1e-3 if sp > 0 else 0.0
        lo, hi = Xlo + D / 2 + 0.3, Xhi - D / 2 - 0.3
        if hi <= lo:
            continue
        c = np.linspace(lo, hi, npos) + rng.uniform(-0.5, 0.5, npos) * min(1.0, (hi - lo) / npos)
        c = np.clip(c, lo, hi)
        Dtrue = D + rng.normal(0, sD) if sD > 0 else D   # actual length vs certificate value
        y = rng.normal(0, sy, len(c))
        tops.append(np.stack([c + Dtrue / 2, y], 1))
        bots.append(np.stack([c - Dtrue / 2, y], 1))
        Ds.append(np.full(len(c), D))
        # one common certificate error per reference -> weight each reference as a group
        Ws.append(np.full(len(c), 1.0 / np.sqrt((se * np.sqrt(2)) ** 2 + len(c) * sD ** 2 + 1e-12)))
    T = np.concatenate(tops)
    B = np.concatenate(bots)
    Dc = np.concatenate(Ds)
    wd = np.concatenate(Ws)[:, None]
    # datum pin between centres, read repeatedly
    Dd = A["datum_pin_mm"] + rng.normal(0, sp)
    n_rep = A["datum_repeats"]
    P = np.concatenate([T, B, [[Dd / 2, 0.0]], [[-Dd / 2, 0.0]]])
    u = S.map(P[:, 0], P[:, 1], transmission=False)["u_mm"]
    nT = len(T)
    uT = u[:nT] + rng.normal(0, se * m, nT)
    uB = u[nT:2 * nT] + rng.normal(0, se * m, nT)
    ud_t = u[-2] + rng.normal(0, se * m, n_rep).mean()
    ud_b = u[-1] + rng.normal(0, se * m, n_rep).mean()
    Mdiff = g.basis(uT) - g.basis(uB)
    Mdat = (g.basis([ud_t]) + g.basis([ud_b]))[0]
    M = np.vstack([Mdiff * wd, Mdat[None] * 1e3])
    r = np.r_[Dc * wd[:, 0], 0.0]
    g.c = np.linalg.lstsq(M, r, rcond=None)[0]
    return g, dict(n_obs=len(r), datum_pin=Dd)


def evaluate(S, g, rng, field, A=ASSUMPTIONS):
    Xlo, Xhi = field
    X = np.arange(np.ceil(Xlo * 2) / 2, Xhi + 1e-9, 0.25)
    Y = rng.uniform(-A["Y_meas_halfwidth_mm"], A["Y_meas_halfwidth_mm"], len(X))
    o = S.map(X, Y, transmission=False)
    eps = g(o["u_mm"]) - X
    o1 = S.map(X, Y + 1.0, transmission=False)
    eps_y1 = g(o1["u_mm"]) - X
    pins = np.array(A["unseen_pins_mm"])
    up = S.map(np.r_[pins / 2, -pins / 2], 0 * np.r_[pins, pins], transmission=False)["u_mm"]
    dD_pins = g(up[:len(pins)]) - g(up[len(pins):]) - pins
    dD_pins = np.where(-pins / 2 >= Xlo, dD_pins, np.nan)     # bottom edge outside the field
    return dict(X=X, eps_um=eps * 1e3, eps_y1_um=eps_y1 * 1e3, dD_unseen_um=dD_pins * 1e3)


def build_field(S, margin_mm=0.05):
    """Object X range imaged on the active pixels of this build (Y = 0)."""
    span = min(33.0, 1.2 * S.cfg.get("field_h", 29.184))     # 33 for TLS-1; beyond the lens CA rays fold back
    XX = S.Xa + np.linspace(-span, span, 265)
    uu = S.map(XX, 0 * XX, transmission=False)["u_mm"]
    ok = np.isfinite(uu)
    umax = S.npx * S.pitch / 2 - margin_mm
    lo, hi = np.interp([-umax, umax], uu[ok], XX[ok])
    return float(lo), float(hi)


def build_record(params, set_name, seed, field=None, kind="poly"):
    S, pert = make_build(params, set_name, seed)
    field = build_field(S)
    rng = np.random.default_rng(10_000_000 + seed)
    g, info = calibrate(S, rng, field, kind)
    ev = evaluate(S, g, rng, field)
    # raw mapping on the grid (for the e2e workstream)
    Xg = np.arange(np.ceil(field[0] * 2) / 2, field[1] + 1e-9, 0.5)
    Yg = np.array([-2.0, -1.0, 0.0, 1.0, 2.0])
    XX, YY = np.meshgrid(Xg, Yg, indexing="ij")
    og = S.map(XX, YY, transmission=False)
    u0 = og["u_mm"][:, 2]
    i0 = np.argmin(np.abs(Xg - S.Xa))
    m_loc = np.gradient(u0, Xg)
    h = Xg - Xg[i0]
    dist = np.where(np.abs(h) > 1e-6, (u0 - u0[i0] - m_loc[i0] * h) / (m_loc[i0] * h + 1e-30), 0) * 100
    dmm = np.polyfit(h, (og["u_mm"][:, 3] - og["u_mm"][:, 1]) / 2 / m_loc[i0], 1)[0] * 1e6
    W = np.maximum(np.abs(og["defocus_waves"][:, 2]), np.abs(og["defocus_sag_waves"][:, 2]))
    eps = ev["eps_um"]
    rec = dict(
        seed=seed, set=set_name, perturbation=pert,
        grid=dict(X_mm=Xg, Y_mm=Yg, u_mm=og["u_mm"], chief_angle_rad=og["chief_angle_rad"],
                  defocus_waves=og["defocus_waves"], defocus_obj_mm=og["defocus_obj_mm"]),
        uncal=dict(max_distortion_pct=float(np.max(np.abs(dist))), max_chief_mrad=float(np.max(np.abs(og["chief_angle_rad"][:, 2])) * 1e3),
                   dm_over_m_ppm_per_mm=float(dmm), max_W_waves=float(W.max()), m_axis=float(m_loc[i0])),
        cal=dict(kind=kind, coeffs=g.c, umax=g.umax, n_obs=info["n_obs"]),
        field_mm=field,
        field_ok=bool(field[0] <= ASSUMPTIONS["required_field_mm"][0] and field[1] >= ASSUMPTIONS["required_field_mm"][1]),
        field_ok_relaxed=bool(field[0] <= ASSUMPTIONS["required_field_relaxed_mm"][0] and field[1] >= ASSUMPTIONS["required_field_relaxed_mm"][1]),
        test=dict(X=ev["X"], eps_um=eps, max_abs_eps_um=float(np.max(np.abs(eps))),
                  rms_eps_um=float(np.sqrt(np.mean(eps ** 2))),
                  max_abs_eps_y1_um=float(np.max(np.abs(ev["eps_y1_um"]))),
                  dD_unseen_um=ev["dD_unseen_um"],
                  max_abs_dD_um=float(2 * np.max(np.abs(eps))),
                  passed=bool(2 * np.max(np.abs(eps)) <= ASSUMPTIONS["pass_limit_dD_um"])))
    rec["passed_all"] = bool(rec["test"]["passed"] and rec["field_ok"])
    return rec


def _clean(o):
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return _clean(o.tolist())
    if isinstance(o, np.generic):
        return o.item()
    if isinstance(o, float):
        return round(o, 9)
    return o


def field_of(params):
    f = params["receiver"]["field_X_mm"]["value"]
    return float(f[0]) + 0.1, float(f[1]) - 0.1


def sensitivity(params, field, set_name="cheap_k9"):
    """One-at-a-time tolerance analysis: each parameter at its tolerance limit
    ('u': +limit, 'n': +2 sigma, 'r': full magnitude along X, 'f': upper P-V)."""
    tol = TOLERANCE_SETS[SETS[set_name]["tol"]]
    base = dz.TracedReceiver(params, {}, cfg=_cfg(params, True))
    rng = np.random.default_rng(1)
    Xg = np.linspace(field[0], field[1], 57)
    ob = base.map(Xg, 0 * Xg, transmission=False)
    rows = []
    for el, d in tol.items():
        for k, (dist, s) in d.items():
            p = {el: {}}
            if dist == "u":
                p[el][k] = s
            elif dist == "n":
                p[el][k] = 2 * s
            elif dist == "r":
                p[el][k + "_x"] = s
            elif dist == "f":
                p[el]["form"] = __import__("sim.optics.receiver", fromlist=["x"])._form_coeffs(np.random.default_rng(5), s[1])
            S = dz.TracedReceiver(params, p, cfg=_cfg(params, True))
            o = S.map(Xg, 0 * Xg, transmission=False)
            fb = build_field(S)
            g, _ = calibrate(S, np.random.default_rng(1), fb)
            ev = evaluate(S, g, np.random.default_rng(2), fb)
            du = (o["u_mm"] - ob["u_mm"]) / 0.5 * 1e3
            rows.append(dict(element=el, param=k, value=p[el],
                             dX_uncal_um_max=float(np.max(np.abs(du))),
                             dX_uncal_nonlinear_um=float(np.max(np.abs(du - np.polyval(np.polyfit(Xg, du, 1), Xg)))),
                             d_chief_mrad_max=float(np.max(np.abs(o["chief_angle_rad"] - ob["chief_angle_rad"])) * 1e3),
                             max_W_waves=float(np.max(np.abs(o["defocus_waves"]))),
                             cal_max_eps_um=float(np.max(np.abs(ev["eps_um"]))),
                             field_mm=fb,
                             eps_y1_um=float(np.max(np.abs(ev["eps_y1_um"])))))
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=200)
    ap.add_argument("--dump", type=int, default=20)
    ap.add_argument("--sets", default="edmund,cheap_k9,cheap_k9_unaligned")
    a = ap.parse_args(argv)
    params = load_params()
    field = field_of(params)
    os.makedirs(OUTDIR, exist_ok=True)
    summ = dict(assumptions=ASSUMPTIONS, field=field, sets={})
    allrecs = {}
    for sname in a.sets.split(","):
        recs = []
        for s in range(a.n):
            r = build_record(params, sname, s, field)
            recs.append(r)
            if sname == DEFAULT_TOLERANCE_SET and s < a.dump:
                with open(os.path.join(OUTDIR, f"builds_seed{s:04d}.json"), "w") as fh:
                    json.dump(_clean(r), fh)
        allrecs[sname] = recs
        mx = np.array([r["test"]["max_abs_eps_um"] for r in recs])
        rms = np.array([r["test"]["rms_eps_um"] for r in recs])
        y1 = np.array([r["test"]["max_abs_eps_y1_um"] for r in recs])
        dDu = np.array([np.nanmax(np.abs(r["test"]["dD_unseen_um"])) for r in recs])
        ch = np.array([r["uncal"]["max_chief_mrad"] for r in recs])
        di = np.array([r["uncal"]["max_distortion_pct"] for r in recs])
        dm = np.array([r["uncal"]["dm_over_m_ppm_per_mm"] for r in recs])
        Wm = np.array([r["uncal"]["max_W_waves"] for r in recs])
        pc = lambda v: {f"p{q}": float(np.percentile(v, q)) for q in (5, 50, 95, 99)} | {"max": float(v.max())}
        conv = {str(n): float(np.percentile(mx[:n], 95)) for n in (25, 50, 100, 200) if n <= len(mx)}
        summ["sets"][sname] = dict(
            n=len(recs), pass_fraction=float(np.mean(2 * mx <= ASSUMPTIONS["pass_limit_dD_um"])),
            pass_fraction_incl_field=float(np.mean([r["passed_all"] for r in recs])),
            max_abs_eps_um=pc(mx), rms_eps_um=pc(rms), max_abs_eps_at_Y_plus1mm_um=pc(y1),
            max_abs_dD_unseen_pins_um=pc(dDu), uncal_max_chief_mrad=pc(ch),
            uncal_max_distortion_pct=pc(di), uncal_dm_over_m_ppm_per_mm=pc(np.abs(dm)),
            uncal_max_W_waves=pc(Wm), convergence_p95_max_abs_eps_um=conv)
        summ["sets"][sname]["field_ok_fraction"] = float(np.mean([r["field_ok"] for r in recs]))
        summ["sets"][sname]["field_ok_relaxed_fraction"] = float(np.mean([r["field_ok_relaxed"] for r in recs]))
        summ["sets"][sname]["field_lo_mm"] = pc(np.array([r["field_mm"][0] for r in recs]))
        summ["sets"][sname]["field_hi_mm"] = pc(np.array([r["field_mm"][1] for r in recs]))
        print(sname, json.dumps(_clean(summ["sets"][sname]))[:900])
    # spline vs polynomial on the default set (first 50 builds)
    sp = [build_record(params, DEFAULT_TOLERANCE_SET, s, field, "spline")["test"]["max_abs_eps_um"]
          for s in range(min(50, a.n))]
    summ["spline_vs_poly_default_first50"] = dict(
        spline_p95=float(np.percentile(sp, 95)),
        poly_p95=float(np.percentile([r["test"]["max_abs_eps_um"] for r in allrecs.get(DEFAULT_TOLERANCE_SET, [])[:50]] or [np.nan], 95)))
    summ["sensitivity_cheap_k9"] = sensitivity(params, field)
    with open(os.path.join(OUTDIR, "mc_summary.json"), "w") as fh:
        json.dump(_clean(summ), fh, indent=1)
    _figures(allrecs, summ)
    return summ


def _figures(allrecs, summ):
    from .studies.common import plt, savefig, C
    cols = {"edmund": C["blue"], "cheap_k9": C["green"], "cheap_k9_unaligned": C["red"]}
    fig, axs = plt.subplots(1, 3, figsize=(13, 3.8))
    for sname, recs in allrecs.items():
        for r in recs[:30]:
            axs[0].plot(r["test"]["X"], r["test"]["eps_um"], color=cols[sname], lw=0.4, alpha=0.5)
        mx = np.sort([r["test"]["max_abs_eps_um"] for r in recs])
        axs[1].plot(2 * mx, np.arange(1, len(mx) + 1) / len(mx), color=cols[sname],
                    label=f"{sname}: pass {summ['sets'][sname]['pass_fraction'] * 100:.0f} %")
        ch = [r["uncal"]["max_chief_mrad"] for r in recs]
        axs[2].hist(ch, bins=30, color=cols[sname], alpha=0.5, label=sname)
    axs[0].set_xlabel("X (mm)")
    axs[0].set_ylabel("residual X error after calibration (um)")
    axs[0].set_title("30 builds per set (unseen points)", fontsize=8)
    axs[1].axvline(ASSUMPTIONS["pass_limit_dD_um"], color="k", ls=":")
    axs[1].set_xlim(0, 4)
    axs[1].set_xlabel("max |dD| = 2 max|eps| over the field (um)")
    axs[1].set_ylabel("cumulative fraction of builds")
    axs[1].legend(fontsize=7)
    axs[2].set_xlabel("max object-space chief angle (mrad), uncalibrated")
    axs[2].legend(fontsize=7)
    fig.suptitle("Monte Carlo builds of the bi-telecentric receiver: calibrated mapping residual (prediction)", fontsize=9)
    fig.tight_layout()
    savefig(fig, "mc_mapping.png")
    rows = summ["sensitivity_cheap_k9"]
    fig, ax = plt.subplots(figsize=(10, 5))
    lab = [f"{r['element']}.{r['param']}" for r in rows]
    y = np.arange(len(rows))
    ax.barh(y - 0.27, [max(r["dX_uncal_nonlinear_um"], 1e-3) for r in rows], 0.27, color=C["grey"], label="uncalibrated nonlinear X change (um)")
    ax.barh(y, [max(r["d_chief_mrad_max"] * 1e3, 1e-3) for r in rows], 0.27, color=C["orange"], label="chief-angle change (urad)")
    ax.barh(y + 0.27, [max(r["cal_max_eps_um"], 1e-4) for r in rows], 0.27, color=C["blue"], label="max |eps| after calibration (um)")
    ax.set_yticks(y)
    ax.set_yticklabels(lab, fontsize=6)
    ax.set_xscale("log")
    ax.legend(fontsize=7)
    ax.set_title("One-at-a-time tolerance sensitivity, cheap K9 set at its limits (prediction)", fontsize=9)
    fig.tight_layout()
    savefig(fig, "tolerance_sensitivity.png")


if __name__ == "__main__":
    main()
