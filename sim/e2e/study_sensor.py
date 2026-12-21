"""Task 3 — sensor model and photon budget (TCD1304DG on the Rossel STM32F401 board).

Questions: is there enough light at ~125 Hz, what exposure range, what does the
12-bit / 745-code read-out cost against a gain stage + 16-bit ADC, what do PRNU/DSNU do
with and without flat-field correction.  Single-frame edge precision is measured with
the ACTUAL estimator (intuiscan-core via sim/e2e/pipeline.py) on synthetic raw-v1
captures and compared with the Cramér–Rao bound.  All numbers are predictions.
"""
from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path

import numpy as np

from . import params as P
from . import pipeline as PL
from . import scenes as S
from .figstyle import TAG, C, OUT, TEXT2, plt, save
from .sensor import conversion_gain_estimate

TMP = Path("/tmp/e2e/" + (TAG + "_" if TAG else "") + "sensor")


def crb_edge_px(build, X_edge, exposure_us, half=12):
    """Cramér–Rao bound of the edge position (px) for one frame: Fisher information
    sum_k (d mu_k/d u0)^2 / var_k with Poisson + read + quantisation variance.
    Reference: Kay, Fundamentals of Statistical Signal Processing Vol. 1 (1993) §3.4,
    eq. 3.14 (Gaussian approximation, signal-dependent variance term neglected in the
    derivative — conservative by < 1 %)."""
    s = build.sensor
    Xu = build.rx.X_of_u(0.0)
    u_e = np.interp(X_edge, Xu(np.arange(s.active_count)), np.arange(s.active_count))
    k = np.arange(int(u_e) - half, int(u_e) + half + 1)

    def mu(u0):
        X = Xu(k.astype(float))
        sub = (np.arange(8) + 0.5) / 8 - 0.5
        XX = Xu((k[:, None] + sub[None, :]).astype(float)) - (Xu(np.array([u0]))[0] - X_edge)
        I = S.edge_profile(build.optics, XX.ravel(), [("top", X_edge)]).reshape(XX.shape).mean(1)
        return I * build.rate_e_per_s * exposure_us * 1e-6 * build.flat(X)
    d = 1e-3
    dmu = (mu(u_e + d) - mu(u_e - d)) / (2 * d)
    m = mu(u_e)
    lsb_e = s.lsb_mV / s.analog_gain / (s.cg_uV_per_e * 1e-3)
    var = m + (s.read_noise_mV * 1e3 / s.cg_uV_per_e) ** 2 + lsb_e ** 2 / 12
    return float(1 / np.sqrt(np.sum(dmu ** 2 / var)))


ADC = {
    "Rossel 12-bit, unity gain (745 codes)": dict(adc_bits=12, analog_gain=1.0, dark_level_counts=3103),
    "12-bit, gain-4 offset stage (2980 codes)": dict(adc_bits=12, analog_gain=4.0, dark_level_counts=3600),
    "16-bit SAR, gain-4 offset stage": dict(adc_bits=16, analog_gain=4.0, dark_level_counts=3600),
}


def precision(build, X_edge, n, rng, root, flat=True, tag="x", ndf=16):
    root = Path(root)
    if root.exists():
        shutil.rmtree(root)
    S.write_dark_flat(build, root, rng, n=ndf)
    m = S.Machine(seed=0, rpm=0, runout_sync_um=0, runout_async_um=0, vib_um=0,
                  headstock_drift_um=0, straight_um_per_300=0)
    part = S.Part("pin", D=2 * X_edge)
    shot = S.Shot(n=n, flat_ref="../flat" if flat else None, dark_ref="../dark")
    S.capture(build, m, part, shot, root / tag, rng)
    e = PL.edges(root / tag, "fit")
    # the edge nearest to its nominal sensor position (without a flat, spurious edges
    # appear at the vignetted field end and must not be picked)
    u_nom = float(build.rx.u_px(np.array([X_edge]))[0])
    fr = np.unique(e["frame"])
    top = np.full(len(fr), np.nan)
    for i, f in enumerate(fr):
        sel = (e["frame"] == f) & (np.abs(e["u_px"] - u_nom) < 20) & ((e["flags"] & 6) == 0)
        if sel.any():
            top[i] = e["u_px"][sel][np.argmin(np.abs(e["u_px"][sel] - u_nom))]
    return top


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args(argv)
    p = P.load()
    sm = P.sim(p)
    res = {"backend": PL._backend()}
    n = 40 if a.quick else 200
    photons, cg, fw = conversion_gain_estimate()
    res["conversion_gain_uV_per_e_range"] = cg
    res["full_well_e_range"] = fw
    rng = np.random.default_rng(3)
    # ---------------------------------------------------------------- photon budget
    b0 = S.Build(p, seed=None)
    rate = b0.rate_e_per_s
    flux_lo, flux_hi = sm["photometry"]["led_flux_range_W"]
    nom = sm["photometry"]["led_flux_W"]
    budget = {"pixel_power_W": b0.phot.pixel_power_W(), "e_per_s_nominal": rate,
              "full_well_e_nominal": b0.sensor.full_well_e,
              "frame_period_ms_125Hz": 8.0, "frame_period_ms_135Hz": 1e3 / 135.3}
    t_lo = 0.75 * fw[0] / (rate * flux_hi / nom * np.exp(0.4)) * 1e6     # brightest build
    t_hi = 0.75 * fw[1] / (rate * flux_lo / nom * np.exp(-0.4)) * 1e6     # dimmest build
    budget["exposure_us_nominal_75pct_fw"] = b0.exposure_us
    budget["exposure_us_range_builds"] = [t_lo, t_hi]
    budget["light_margin_at_125Hz"] = 8000.0 / t_hi
    res["budget"] = budget
    # ---------------------------------------------------------------- precision vs signal, ADC chain
    exps = [25, 50, 100, 200, 300] if a.quick else [12, 25, 50, 100, 150, 200, 250, 300]
    Xe = 10.0
    curves = {}
    for name, kw in ADC.items():
        bb = S.Build(p, seed=None, sensor_kw={k: v for k, v in kw.items() if k != "adc_bits"},
                     adc_bits=kw["adc_bits"])
        rows = []
        for ex in exps:
            bb.exposure_us = float(ex)
            top = precision(bb, Xe, n, rng, TMP / "prec", tag=f"e{ex}")
            fill = rate * ex * 1e-6 / bb.sensor.full_well_e
            rows.append(dict(exposure_us=ex, fill=fill, std_um=float(np.nanstd(top) * 16),
                             crb_um=crb_edge_px(bb, Xe, ex) * 16, n=int(np.isfinite(top).sum())))
            print(f"  {name} exp {ex}: std {rows[-1]['std_um']:.3f} µm crb {rows[-1]['crb_um']:.3f}", flush=True)
        curves[name] = rows
    res["precision_vs_exposure"] = curves
    # ---------------------------------------------------------------- PRNU: with/without flat
    bb = S.Build(p, seed=None)
    pr = {}
    xs = np.linspace(2.0, 4.0, 7 if a.quick else 21)
    for flat in (True, False):
        mean_u = []
        for X in xs:
            top = precision(bb, X, 8, rng, TMP / "prnu", flat=flat, tag="c", ndf=32)
            mean_u.append(np.nanmean(top))
        u = np.array(mean_u)
        ok = np.isfinite(u)
        Xu = bb.rx.u_px(xs)
        resid = (u - Xu)[ok] * 16
        resid -= np.polyval(np.polyfit(xs[ok], resid, 1), xs[ok])   # remove offset/scale (calibrated)
        pr["flat" if flat else "no_flat"] = {"X_mm": xs[ok].tolist(), "resid_um": resid.tolist(),
                                             "rms_um": float(np.std(resid)),
                                             "positions_without_edge": int((~ok).sum())}
    res["prnu"] = pr
    (OUT / "sensor.json").write_text(json.dumps(res, indent=1, default=float))
    # ---------------------------------------------------------------- figure
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.5))
    for i, (name, rows) in enumerate(curves.items()):
        f = [r["fill"] * 100 for r in rows]
        ax[0].loglog(f, [r["std_um"] for r in rows], "o-", color=C[i], label=f"{name}: estimator")
        ax[0].loglog(f, [r["crb_um"] for r in rows], ":", color=C[i], lw=1)
    ax[0].axhline(0.25, color=TEXT2, ls="--", lw=0.8)
    ax[0].text(f[0], 0.26, "0.25 µm/edge  (≙ 0.5 µm on D = 2·X)", fontsize=6, color=TEXT2)
    ax[0].set(title="single-frame edge repeatability (dotted: Cramér–Rao bound)",
              xlabel="peak signal (% of full well)", ylabel="std of X_edge (µm)")
    ax[0].legend(fontsize=6)
    for i, k in enumerate(("flat", "no_flat")):
        ax[1].plot(pr[k]["X_mm"], pr[k]["resid_um"], "o-", ms=3, color=C[i],
                   label=f"{'with' if k == 'flat' else 'without'} flat-field: rms {pr[k]['rms_um']:.2f} µm")
    ax[1].set(title=f"PRNU {P.v(p, 'sensor.prnu_pct')} % rms: edge bias along the field",
              xlabel="edge position X (mm)", ylabel="bias after linear cal. (µm)")
    ax[1].legend(fontsize=7)
    save(fig, "sensor_precision.png")
    print(json.dumps(res["budget"], indent=1, default=float))


if __name__ == "__main__":
    main()
