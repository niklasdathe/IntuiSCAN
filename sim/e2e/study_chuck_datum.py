"""TLS-2: the D100 chuck as a running datum (issue #22).

python -m sim.e2e.study_chuck_datum [--n 300]

A one-edge head measures D = 2 (X_edge - X_c). TLS-2 keeps the R50 chuck edge in the field
(docs/optics/compact.md sec. 5), so before every part scan the head can read the chuck
over one revolution and set X_c = mean(X_chuck) - R_chuck, with R_chuck calibrated once.
This kinematic study (no image rendering) compares that with the TLS-1 datum strategies
on the same drift models as sim/e2e/study_datum.py:

- head temperature follows ambient (params mechanics.ambient_drift_K_per_h);
  apparent edge shift per K = traced TLS-2 optics (sim/optics/studies/compact.py, X = 0
  and X = 50) + sensor mount - bracket (scenes.Build defaults);
- headstock warm-up moves the spindle axis (scenes.Machine.headstock); chuck and part sit on
  the same spindle, so a common radial shift cancels; an axis TILT does not;
- chuck temperature rises with the spindle warm-up and grows its radius
  (steel 11.5e-6/K, mat.MOUNTS["steel"]);
- carriage straightness between the chuck Z and the part Z is mapped once with the
  rotating rod (study_datum part B); a residual is left;
- chuck runout is averaged over one revolution; edge noise per frame from the MC.

Every input marked [assumed] is a range sampled per run. Predictions only. Reference:
no outside reference for the drift models (regression); the averaging of a 1x sinusoid over
a full revolution to zero is closed form.
"""
from __future__ import annotations

import argparse
import json

import numpy as np

from . import params as P
from . import scenes as S
from .figstyle import C, OUT, plt, save

STEEL = 11.5e-6           # 1/K, sim/optics/materials.MOUNTS["steel"]


def tls2_optics_um_per_K():
    """Traced TLS-2 apparent edge shift per K of head temperature at X = 0 and X = 50 (um)."""
    from sim.optics.studies import compact as cp
    m = cp.nominal_metrics(cp.make_cfg(cp.CANDIDATES[cp.CHOSEN]))
    x0 = m["thermal_datum_um_per_K"] / 2                        # on X, not D
    x50 = x0 + m["thermal_scale_ppm_per_K"] * 50.0 * 1e-3       # ppm * mm -> um
    return x0, x50


def run(n, seed0=0, R_part=(5.0, 20.0, 40.0), warm_s=4 * 3600.0, ring_dz=(60.0,), ring_R=45.0):
    p = P.load()
    b = S.Build.__dataclass_fields__
    bracket = b["bracket_um_per_K"].default
    sens = b["sensor_lat_um_per_K"].default * 2
    o0, o50 = tls2_optics_um_per_K()
    st = P.v(p, "machine.carriage_straightness_um_per_300mm")
    t = np.arange(0.0, 7200.0 + 1, 60.0)          # one part scan per minute for 2 h
    z_chuck, z_part = -5.0, -60.0                 # mm: chuck edge just behind the face, part 55 mm out
    strategies = ["frozen X_c (calibrated at t = 0)", "re-zero on datum pin every 15 min",
                  "chuck datum before every scan", "chuck datum + chuck temperature (IR)"]
    # owner's reference ring (2026-12-21): ground steel ring on the spindle behind the chuck,
    # read before every scan; ring_dz = its Z distance BEHIND the chuck edge (mm)
    ring_names = [f"reference ring R{ring_R:g}, {dz:g} mm behind the chuck" for dz in ring_dz]
    strategies = strategies + ring_names
    out = {s: {str(R): [] for R in R_part} for s in strategies}
    for k in range(n):
        r = np.random.default_rng(seed0 + k)
        hs = r.uniform(2.0, 30.0)                  # um, params machine.headstock_thermal_drift range
        tilt_frac = r.uniform(0.0, 0.5)            # [assumed] axis tilt: this fraction of the rise per 150 mm of Z
        dTc_max = r.uniform(1.0, 6.0)              # [assumed] chuck warm-up rise, K
        drift = r.uniform(0.2, 3.0) * np.sign(r.normal())   # K/h, params mechanics.ambient_drift range
        st_res = r.normal(0, 0.3e-3)               # [assumed] mm, straightness-map residual chuck Z -> part Z
        m = S.Machine(seed=k, straight_um_per_300=st, headstock_drift_um=hs, t_since_start_s=warm_s)
        rise = lambda tt: m.headstock(tt) - m.headstock(0.0)          # mm, radial axis shift since cal
        axis = lambda tt, z: rise(tt) * (1 + tilt_frac * z / 150.0)  # axis position at Z (tilt about Z = 0)
        Tc = dTc_max * (np.exp(-warm_s / 1800.0) - np.exp(-(warm_s + t) / 1800.0))   # chuck K since cal
        Th = drift * t / 3600.0                                       # head K since cal
        e = lambda X: (o0 + (o50 - o0) * X / 50.0 + sens - bracket) * 1e-3   # mm per K at head X
        tz = np.floor(t / 900.0) * 900.0
        Thz = drift * tz / 3600.0
        # IR thermometer on a painted spot of the chuck body: its +-0.5 K absolute error
        # (Melexis MLX90614 datasheet, 0-50 C) is common to calibration and use and cancels;
        # 0.1 K rms reading noise left [assumed]
        Tc_meas = Tc + r.normal(0, 0.1, len(t))
        noise = r.normal(0, 0.02e-3, len(t))      # one-revolution mean of ~125 frames x 0.2 um
        for R in R_part:
            # error = D_measured - D_true = 2 (edge reading - true axis - R) - 2 (X_c estimate - true axis)
            D_f = 2 * (axis(t, z_part) + e(R) * Th)                               # X_c frozen at cal
            D_pin = 2 * (axis(t, z_part) - axis(tz, z_part) + e(R) * Th - e(0.5) * Thz)
            chuck_err = axis(t, z_chuck) + 50.0 * STEEL * Tc + e(50.0) * Th + noise + st_res
            D_ch = 2 * (axis(t, z_part) + e(R) * Th - chuck_err)
            D_chT = D_ch + 2 * 50.0 * STEEL * Tc_meas   # growth removed
            D_ring = []
            for dz_r in ring_dz:
                z_ring = z_chuck + dz_r            # opposite side of the chuck from the part
                ring_err = axis(t, z_ring) + ring_R * STEEL * Tc + e(ring_R) * Th + noise + st_res
                D_ring.append(2 * (axis(t, z_part) + e(R) * Th - ring_err))
            for s, D in zip(strategies, [D_f, D_pin, D_ch, D_chT] + D_ring):
                out[s][str(R)].append(float(np.max(np.abs(D)) * 1e3))
    summ = {s: {R: dict(p50=float(np.percentile(v, 50)), p95=float(np.percentile(v, 95)))
                for R, v in d.items()} for s, d in out.items()}
    return out, summ, dict(optics_um_per_K_X0=o0, optics_um_per_K_X50=o50, sensor=sens, bracket=bracket)


def ring_sweep(n=150, dzs=(0.0, 20.0, 40.0, 60.0, 90.0, 120.0)):
    """p95 worst |D error| (part D40) vs ring distance behind the chuck edge, warm and cold."""
    res = {}
    for warm in (4 * 3600.0, 3600.0, 0.0):
        _, summ, _ = run(n, R_part=(20.0,), warm_s=warm, ring_dz=dzs)
        res[f"{warm/3600:g} h"] = [summ[k]["20.0"]["p95"] for k in summ if k.startswith("reference ring")]
    return list(dzs), res


def figure_ring(dzs, res):
    fig, ax = plt.subplots(figsize=(6.5, 3.2))
    for i, (k, v) in enumerate(res.items()):
        ax.plot(dzs, v, "o-", color=C[i], label=f"calibrated after {k} of spindle running")
    ax.axhline(3.0, color=C[1], ls="--", lw=1)
    ax.set_xlabel("reference ring distance behind the chuck edge (mm); part 55 mm in front")
    ax.set_ylabel("p95 worst |D error| over 2 h (um)")
    ax.set_yscale("log")
    ax.set_title("Reference ring datum: the closer to the part, the better", fontsize=9)
    ax.legend(fontsize=7)
    fig.tight_layout()
    save(fig, "tls2_reference_ring.png")


def figure(out, summ):
    fig, ax = plt.subplots(figsize=(7.5, 3.3))
    names = list(out)
    data = [np.array(out[s]["20.0"]) for s in names]
    ax.boxplot(data, vert=False, whis=(5, 95))
    ax.set_yticks(range(1, len(names) + 1), names, fontsize=7)
    ax.axvline(3.0, color=C[1], ls="--", lw=1)
    ax.text(3.05, 0.6, "3 um target", color=C[1], fontsize=7)
    ax.set_xscale("log")
    ax.set_xlabel("worst |D error| from datum drift over 2 h after a 4 h warm-up, part D40 (um), TLS-2")
    ax.set_title("Datum strategies, Monte Carlo over drift ranges (whiskers p5-p95)")
    fig.tight_layout()
    save(fig, "tls2_chuck_datum.png")


def run_two(n, seed0=0, R_part=20.0, warm_s=4 * 3600.0, dz_flange=50.0, R_band=49.8, R_flange=48.0):
    """Owner's two-reference idea (2026-12-21 11:01): a band on the chuck rim AND a flange
    reference behind it on the spindle (a reference plate between spindle flange and chuck),
    both read before every scan.  Three ways to use them:
      band only            X_c from the chuck band (as reference-ring.md)
      flange only          X_c from the flange reference, dz_flange further from the part
      two-point (tilt)     linear extrapolation of the two axis readings to the part Z,
                           which removes the axis tilt but amplifies the growth difference
    Same kinematic model and assumed ranges as run(); the flange warms by a random
    fraction (0.5-1, assumed) of the chuck rise."""
    p = P.load()
    b = S.Build.__dataclass_fields__
    bracket = b["bracket_um_per_K"].default
    sens = b["sensor_lat_um_per_K"].default * 2
    o0, o50 = tls2_optics_um_per_K()
    st = P.v(p, "machine.carriage_straightness_um_per_300mm")
    t = np.arange(0.0, 7200.0 + 1, 60.0)
    z_band, z_part = -5.0, -60.0
    z_fl = z_band + dz_flange
    names = ["chuck band only", "flange reference only", "two-point: band + flange, tilt removed"]
    out = {k: [] for k in names}
    for k in range(n):
        r = np.random.default_rng(seed0 + k)
        hs = r.uniform(2.0, 30.0)
        tilt_frac = r.uniform(0.0, 0.5)
        dTc_max = r.uniform(1.0, 6.0)
        fl_frac = r.uniform(0.5, 1.0)              # [assumed] flange rise / chuck rise
        drift = r.uniform(0.2, 3.0) * np.sign(r.normal())
        st_res = r.normal(0, 0.3e-3)
        m = S.Machine(seed=k, straight_um_per_300=st, headstock_drift_um=hs, t_since_start_s=warm_s)
        rise = lambda tt: m.headstock(tt) - m.headstock(0.0)
        axis = lambda tt, z: rise(tt) * (1 + tilt_frac * z / 150.0)
        Tc = dTc_max * (np.exp(-warm_s / 1800.0) - np.exp(-(warm_s + t) / 1800.0))
        Th = drift * t / 3600.0
        e = lambda X: (o0 + (o50 - o0) * X / 50.0 + sens - bracket) * 1e-3
        n1 = r.normal(0, 0.02e-3, len(t))
        n2 = r.normal(0, 0.02e-3, len(t))
        st2 = r.normal(0, 0.3e-3)
        x_band = axis(t, z_band) + R_band * STEEL * Tc + e(R_band) * Th + n1 + st_res
        x_fl = axis(t, z_fl) + R_flange * STEEL * Tc * fl_frac + e(R_flange) * Th + n2 + st2
        lever = (z_part - z_band) / (z_band - z_fl)
        x_two = x_band + (x_band - x_fl) * lever
        truth = axis(t, z_part) + e(R_part) * Th
        for name, est in zip(names, (x_band, x_fl, x_two)):
            out[name].append(float(np.max(np.abs(2 * (truth - est))) * 1e3))
    return {k: dict(p50=float(np.percentile(v, 50)), p95=float(np.percentile(v, 95))) for k, v in out.items()}


def two_sweep(n=150):
    res = {}
    for warm in (4 * 3600.0, 3600.0, 0.0):
        res[f"{warm/3600:g} h"] = run_two(n, warm_s=warm)
    return res


def figure_two(res):
    names = list(next(iter(res.values())))
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    w = 0.26
    x = np.arange(len(res))
    for i, nm in enumerate(names):
        ax.bar(x + (i - 1) * w, [res[h][nm]["p95"] for h in res], w, label=nm, color=C[i])
    ax.axhline(3.0, color=C[1], ls="--", lw=1)
    ax.set_yscale("log")
    ax.set_xticks(x, [f"after {h} of spindle running" for h in res])
    ax.set_ylabel("p95 worst |D error| over 2 h (um)")
    ax.set_title("Chuck band + flange reference: the two-point fit helps only from cold", fontsize=9)
    ax.legend(fontsize=7, frameon=False)
    save(fig, "tls2_two_references.png")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=300)
    a = ap.parse_args(argv)
    out, summ, inp = run(a.n)
    _, summ_cold, _ = run(a.n, warm_s=0.0)
    dzs, sweep = ring_sweep()
    figure_ring(dzs, sweep)
    two = two_sweep()
    figure_two(two)
    res = dict(inputs=inp, n=a.n, summary_after_4h_warmup=summ, summary_from_cold_start=summ_cold,
               ring_sweep=dict(ring_dz_mm=dzs, p95_um_part_D40=sweep),
               two_references_part_D40=two)
    (OUT / "tls2_chuck_datum.json").write_text(json.dumps(res, indent=1))
    figure(out, summ)
    print(json.dumps(res, indent=1))
    return res


if __name__ == "__main__":
    main()
