"""Tasks 4-6 — scenes -> raw-v1 -> ACTUAL Rust estimator + calibration (intuiscan CLI).

One build (seed 1 of the optics 'cheap_k9' tolerance set, real ray trace) is calibrated
on certified pins (campaign.CAL_D) at Z = -10 mm, 20 C, Y = 0; the calibration is frozen
and tested on unseen sizes, depths, Z positions, temperatures and geometries.  Also: the
estimator's sub-pixel phase response (thr vs fit vs tpl) and bias.  Predictions only.
"""
from __future__ import annotations

import argparse
import json
import shutil
import time
from pathlib import Path

import numpy as np

from . import campaign as K
from . import params as P
from . import pipeline as PL
from . import scenes as S
from .figstyle import TAG, C, OUT, TEXT2, plt, save

ROOT = Path("/tmp/e2e/" + (TAG + "_" if TAG else "") + "calib")
METHODS = ("fit", "thr", "tpl")


def err_um(r, two=False):
    return ((r.D_two if two else r.D_one) - r.D_true) * 1e3


def phase_sweep(build, root, rng, calib, n_steps=17):
    """Edge moved in sub-pixel steps across one pixel (stationary, no runout): estimator
    output minus truth, per method (calibrated X).  Reference for the expected shape:
    none outside the model (regression); the thr method's pixel-phase ripple is the
    known behaviour of linear interpolation of a sampled ESF (ISO 12233:2017 §D.3
    discusses the same sampling bias for slanted-edge methods)."""
    m = K.cal_machine(seed=1, rpm=0.0, runout_sync_um=0, runout_async_um=0, vib_um=0)
    X0 = 10.0
    res = {k: [] for k in METHODS}
    shifts = np.linspace(0, 0.016, n_steps)
    for i, d in enumerate(shifts):
        part = S.Part("pin", D=2 * (X0 + d))
        sh = S.Shot(n=8, z0=-10.0)
        path = root / f"ph{i}"
        S.capture(build, m, part, sh, path, rng)
        tr = json.loads((path / "truth.json").read_text())
        xt = np.mean([f["x_top_mm"] - f["x_c_mm"] for f in tr["frames"]])
        for meth in METHODS:
            e = PL.edges(path, meth, calib)
            _, top, _ = PL.per_frame(e)
            res[meth].append((np.nanmean(top) - xt) * 1e3)
        shutil.rmtree(path)
    return shifts / 0.016, res


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args(argv)
    t0 = time.time()
    p = P.load()
    rng = np.random.default_rng(100 + a.seed)
    b = K.standard_build(p, a.seed)
    m = K.cal_machine(seed=a.seed)
    root = ROOT / f"b{a.seed}"
    K.write_cal_set(b, m, root / "cal", rng)
    cal = K.calibrate(root / "cal")
    calp = root / "cal" / "calib.json"
    out = {"backend": PL._backend(), "build_seed": a.seed, "optics_model": b.rx.model,
           "exposure_us": b.exposure_us, "cg_uV_per_e": b.sensor.cg_uV_per_e,
           "calibration": {k: dict(degree=v["degree"], x_c_mm=v["x_c_mm"], side_bias_um=v["side_bias_mm"] * 1e3,
                                   n_obs=len(v["observations"]),
                                   resid_rms_um=float(np.sqrt(np.mean([o["resid_um"] ** 2 for o in v["observations"]]))))
                           for k, v in cal["maps"].items()},
           "u_range": cal["u_range"], "warnings": cal["warnings"]}
    print(f"[calib] calibrated ({time.time()-t0:.0f} s)", flush=True)
    n = 63
    rpm = 120.0
    mm = K.cal_machine(seed=a.seed, rpm=rpm)

    def run(name, part, shot_kw=None, build=None, table=None, methods=METHODS):
        sk = dict(n=n, z0=-10.0, theta0=rng.uniform(0, 2 * np.pi))
        sk.update(shot_kw or {})
        r = {}
        for meth in methods:
            rr = K.measure(build or b, mm, part, S.Shot(**sk), root / "t" / name, rng, calp, meth, table)
            r[meth] = dict(err_one_um=err_um(rr), err_two_um=err_um(rr, True), D_true=rr.D_true,
                           frame_std_D_um=float(np.nanstd(2 * rr.x_top) * 1e3),
                           n_valid=int(np.isfinite(rr.x_top).sum()))
        shutil.rmtree(root / "t" / name, ignore_errors=True)
        return r

    S.write_dark_flat(b, root / "t", rng, n=64)
    # --- unseen sizes
    sizes = {}
    for D in K.TEST_D + K.CAL_D:
        sizes[f"{D:g}"] = run(f"D{D:g}", S.Part("pin", D=D))
        print(f"  D {D}: " + ", ".join(f"{k} {v['err_one_um']:+.2f}/{v['err_two_um']:+.2f}" for k, v in sizes[f'{D:g}'].items()), flush=True)
    out["sizes"] = sizes
    out["cal_sizes"] = list(K.CAL_D)
    # --- depth (part axis off the object plane), Z position, temperature
    out["depth"] = {f"{Y:+g}": run(f"Y{Y}", S.Part("pin", D=D), dict(Y=Y)) | {"D": D}
                    for Y in (-2.0, -0.5, 0.5, 2.0) for D in (4.5,)}
    out["zpos"] = {f"{z:g}": run(f"z{z}", S.Part("pin", D=20.0), dict(z0=z)) for z in (-10.0, -60.0, -150.0)}
    out["temperature"] = {f"{dT:+g}": run(f"T{dT}", S.Part("pin", D=4.5), dict(dT=dT)) for dT in (0.5, 1.0, 3.0)}
    print(f"[calib] depth/z/T done ({time.time()-t0:.0f} s)", flush=True)
    # --- geometries and surfaces (1-D section scenes)
    g = {}
    g["eccentric 50 µm, D 20"] = run("ecc", S.Part("pin", D=20.0, ecc_mm=0.05))
    g["eccentric 50 µm, D 4.5"] = run("ecc2", S.Part("pin", D=4.5, ecc_mm=0.05))
    g["3-lobe 3 µm, D 20"] = run("lobe", S.Part("pin", D=20.0, lobes=3, lobe_amp_mm=0.003))
    g["wire 0.1 mm"] = run("wire", S.Part("pin", D=0.1))
    g["aluminium D 20"] = run("al", S.Part("pin", D=20.0, material="aluminium"))
    g["matte steel D 20"] = run("matte", S.Part("pin", D=20.0, surface="matte"))
    g["turned Ra 1.6 D 20"] = run("turned", S.Part("pin", D=20.0, surface="turned:1.6"))
    Xe = 10.0
    for lab, inflat in (("speck 100 µm on window at edge, in flat", True),
                        ("speck 100 µm on window at edge, after flat", False)):
        bs = K.standard_build(p, a.seed, specks=[(Xe + 0.05, 0.21, 0.15)], specks_in_flat=inflat)
        bs.rx = b.rx
        S.write_dark_flat(bs, root / "t", rng, n=64)
        g[lab] = run("speck", S.Part("pin", D=2 * Xe), build=bs)
    S.write_dark_flat(b, root / "t", rng, n=64)
    out["geometries"] = g
    print(f"[calib] geometries done ({time.time()-t0:.0f} s)", flush=True)
    # --- estimator: sub-pixel phase response
    ph, phr = phase_sweep(b, root / "t", rng, calp, 9 if a.quick else 17)
    out["phase_sweep"] = {"phase_px": ph.tolist(), **{k: v for k, v in phr.items()}}
    (OUT / f"calib_b{a.seed}.json").write_text(json.dumps(out, indent=1, default=float))
    # --- figure
    fig, ax = plt.subplots(1, 3, figsize=(12, 3.6))
    Ds = sorted(float(k) for k in sizes)
    for i, meth in enumerate(METHODS):
        e1 = [sizes[f"{D:g}"][meth]["err_one_um"] for D in Ds]
        e2 = [sizes[f"{D:g}"][meth]["err_two_um"] for D in Ds]
        ax[0].semilogx(Ds, e1, "o-", ms=3, color=C[i], label=f"{meth}: D = 2·X_top")
        ax[0].semilogx(Ds, e2, "s", ms=4, mfc="none", color=C[i], label=f"{meth}: two edges")
    for D in K.CAL_D:
        ax[0].axvline(D, color="#cccccc", lw=0.6, zorder=0)
    ax[0].axhspan(-3, 3, color="#eeeeee", zorder=-1)
    ax[0].set_ylim(-15, 15)
    ax[0].set(title=f"frozen calibration, build {a.seed}: diameter error\n(grey lines: calibration sizes; band ±3 µm)",
              xlabel="diameter (mm)", ylabel="D error (µm), θ-mean of 1 rev")
    ax[0].legend(fontsize=6, ncol=2)
    labels = list(g)
    yy = np.arange(len(labels))
    for i, meth in enumerate(METHODS):
        ax[1].plot([g[l][meth]["err_one_um"] for l in labels], yy + 0.2 * (i - 1), "o", color=C[i], label=meth)
    ax[1].set_yticks(yy, [l.replace(", ", "\n") for l in labels], fontsize=6)
    ax[1].axvspan(-3, 3, color="#eeeeee", zorder=-1)
    ax[1].set(title="geometry / surface / contamination", xlabel="D error (µm), D = 2·X_top")
    ax[1].legend(fontsize=7)
    for i, meth in enumerate(METHODS):
        ax[2].plot(ph, np.array(phr[meth]) - np.mean(phr[meth]), "o-", ms=3, color=C[i], label=meth)
    ax[2].set(title="sub-pixel phase response (stationary edge)", xlabel="edge phase (px)",
              ylabel="X error − mean (µm)")
    ax[2].legend(fontsize=7)
    save(fig, f"calib_frozen_b{a.seed}.png")
    print(f"[calib] done ({time.time()-t0:.0f} s)")


if __name__ == "__main__":
    main()
