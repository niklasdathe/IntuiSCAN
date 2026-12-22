"""Task 7 — seeded Monte Carlo over builds, with drift within a build and frame noise.

Per build (seed s: optics tolerances 'cheap_k9' via the ray-trace model, stop/NA,
conversion gain, LED/opal, falloff, stray light, PRNU pattern):
  * calibration A = baseline (10 certified pins), calibration B = dense (20 pins),
    both fitted by the ACTUAL Rust calibration and frozen;
  * unseen test sizes measured at t = 0, 30, 60 min after calibration; the head follows
    ambient (params mechanics.ambient_drift_K_per_h) plus a random offset; the headstock
    is warm (4 h) but still drifts with its time constant;
  * stationary repeatability: spindle stopped, 100 frames (D = 20 one edge, D = 4.5 two
    edges), std of independent unaveraged diameter readings;
  * improvement C = B + centre temperature coefficient from a 2-K step on the datum pin
    (proposed runtime feature, applied here in post-processing of Rust edges).
Results go to mc.json for TLS-1 and mc_<parameter set>.json for any other set.
Variance components: build-to-build (spread of t = 0 errors), within-build drift
(t = 60 min minus t = 0), frame noise (stationary std).  Predictions only.
"""
from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import shutil
import time
from pathlib import Path

import numpy as np

from . import campaign as K
from . import params as P
from . import pipeline as PL
from . import scenes as S
from .figstyle import C, OUT, TEXT2, plt, save

TAG = "mc" if P.PARAMS_PATH.stem == "tls1" else f"mc_{P.PARAMS_PATH.stem}"
ROOT = Path("/tmp/e2e") / TAG
DENSE = tuple(sorted(K.CAL_D + (1.6, 2.5, 4.0, 7.0, 13.0, 19.0, 30.0, 45.0, 66.0, 96.0)))
TESTS = (2.0, 8.0, 12.7, 35.5, 50.0, 75.0)
TIMES_MIN = (0.0, 30.0, 60.0)
METHODS = ("fit", "tpl")


def one_build(p, seed, quick, rng):
    t0 = time.time()
    b = K.standard_build(p, seed)
    root = ROOT / f"b{seed}"
    m0 = K.cal_machine(seed=seed)
    K.write_cal_set(b, m0, root / "cal", rng, sizes=DENSE)
    # baseline = subset of the dense captures (same frames, fewer artifacts)
    import json as _j
    arts = _j.loads((root / "cal" / "artifacts.json").read_text())
    calA, calB = root / "cal" / "calA.json", root / "cal" / "calB.json"
    sub = dict(arts, artifacts=[a for a in arts["artifacts"] if float(a["diameter_mm"]) in K.CAL_D])
    sub["captures"] = {a["id"]: a["id"] for a in sub["artifacts"]}
    (root / "cal" / "artA.json").write_text(_j.dumps(sub))
    PL.calibrate(root / "cal" / "artA.json", [root / "cal" / f"pin{D:g}" for D in K.CAL_D], calA)
    PL.calibrate(root / "cal" / "artifacts.json", [root / "cal" / f"pin{D:g}" for D in DENSE], calB)
    cals = {"A": calA, "B": calB}
    S.write_dark_flat(b, root / "t", rng, n=64)
    drift = P.v(p, "mechanics.ambient_drift_K_per_h")
    dT0 = 0.0
    out = {"seed": seed, "exposure_us": b.exposure_us, "cg": b.sensor.cg_uV_per_e,
           "degree": {}, "err": {}, "temp": {}}
    for c, path in cals.items():
        cj = _j.loads(Path(path).read_text())
        out["degree"][c] = {k: v["degree"] for k, v in cj["maps"].items()}

    def meas(part, shot, name, machine):
        S.capture(b, machine, part, shot, root / "t" / name, rng)
        tr = _j.loads((root / "t" / name / "truth.json").read_text())
        r = {"D_true": float(np.mean([f["D_true_mm"] for f in tr["frames"]]))}
        for c, cp in cals.items():
            for meth in METHODS:
                e = PL.edges(root / "t" / name, meth, cp)
                _, top, bot = PL.per_frame(e)
                r[f"{c}_{meth}"] = (top, bot)
        shutil.rmtree(root / "t" / name)
        return r

    # --- centre temperature coefficient (improvement C): datum pin D 4.5 at dT 0 and +2 K
    mrot = K.cal_machine(seed=seed, rpm=120.0)
    tc = {}
    rr = [meas(S.Part("pin", D=4.5), S.Shot(n=63, z0=-10.0, dT=d), f"tc{d}", mrot) for d in (0.0, 2.0)]
    for key in rr[0]:
        if key == "D_true":
            continue
        mid = [np.nanmean((r[key][0] + r[key][1]) / 2) for r in rr]
        tc[key] = (mid[1] - mid[0]) / 2.0            # mm per K
    out["tempco_um_per_K"] = {k: v * 1e3 for k, v in tc.items()}
    # --- unseen sizes over time
    for tmin in TIMES_MIN:
        dT = drift * tmin / 60.0 + rng.normal(0, 0.1)
        mt = K.cal_machine(seed=seed, rpm=120.0, t_since_start_s=4 * 3600.0 + tmin * 60.0)
        for D in TESTS:
            r = meas(S.Part("pin", D=D), S.Shot(n=63, z0=-10.0, dT=dT, theta0=rng.uniform(0, 6.28)),
                     f"D{D}", mt)
            for key, (top, bot) in ((k, v) for k, v in r.items() if k != "D_true"):
                eA = (2 * np.nanmean(top) - r["D_true"]) * 1e3
                eC = (2 * (np.nanmean(top) - tc[key] * dT) - r["D_true"]) * 1e3
                out["err"].setdefault(key, {}).setdefault(f"{D:g}", []).append(eA)
                if key.startswith("B"):
                    out["err"].setdefault("C" + key[1:], {}).setdefault(f"{D:g}", []).append(eC)
            out["temp"].setdefault(f"{D:g}", []).append(dT)
    # --- stationary repeatability
    ms = K.cal_machine(seed=seed, rpm=0.0)
    rep = {}
    for D, two in ((20.0, False), (4.5, True)):
        r = meas(S.Part("pin", D=D), S.Shot(n=100, z0=-10.0, theta0=rng.uniform(0, 6.28)), f"rep{D}", ms)
        for key, (top, bot) in ((k, v) for k, v in r.items() if k != "D_true"):
            d = (top - bot) if two else 2 * top
            rep.setdefault(key, {})[f"{D:g}{'_two' if two else '_one'}"] = float(np.nanstd(d, ddof=1) * 1e3)
            if D == 20.0 and key == "B_tpl":
                # averaged performance: std of means of N consecutive frames
                avg = {}
                for N in (1, 2, 5, 10, 25, 50):
                    k = len(d) // N
                    mns = np.nanmean(d[:k * N].reshape(k, N), axis=1)
                    avg[str(N)] = float(np.nanstd(mns, ddof=1) * 1e3) if k > 2 else float(np.nanstd(d) * 1e3 / np.sqrt(N))
                out["averaging_B_tpl_D20"] = avg
    out["repeatability_um"] = rep
    out["runtime_s"] = time.time() - t0
    shutil.rmtree(root, ignore_errors=True)
    return out


def summarise(builds):
    s = {}
    keys = sorted({k for b in builds for k in b["err"]})
    for k in keys:
        allv = np.array([v for b in builds for D in b["err"][k] for v in b["err"][k][D]])
        t0v = np.array([b["err"][k][D][0] for b in builds for D in b["err"][k]])
        drift = np.array([b["err"][k][D][-1] - b["err"][k][D][0] for b in builds for D in b["err"][k]])
        s[k] = {"n": int(len(allv)), "pass_frac_3um": float(np.mean(np.abs(allv) <= 3.0)),
                "rms_um": float(np.sqrt(np.mean(allv ** 2))), "p95_abs_um": float(np.percentile(np.abs(allv), 95)),
                "build_to_build_std_um_t0": float(np.std(t0v, ddof=1)), "mean_um_t0": float(np.mean(t0v)),
                "within_build_drift_rms_um_60min": float(np.sqrt(np.mean(drift ** 2)))}
    rep = {}
    for k in builds[0]["repeatability_um"]:
        for case in builds[0]["repeatability_um"][k]:
            v = np.array([b["repeatability_um"][k][case] for b in builds])
            rep[f"{k} {case}"] = {"median_um": float(np.median(v)), "max_um": float(v.max()),
                                  "pass_frac_0.5um": float(np.mean(v <= 0.5))}
    s["repeatability"] = rep
    return s


def _job(a):
    p, seed, quick, resume = a
    done = ROOT / f"build{seed}.json"
    if resume and done.exists():
        return json.loads(done.read_text())
    b = one_build(p, seed, quick, np.random.default_rng(5000 + seed))
    done.write_text(json.dumps(b, default=float))
    return b


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--n", type=int, default=None)
    ap.add_argument("--jobs", type=int, default=1, help="builds computed side by side")
    ap.add_argument("--resume", action="store_true", help="keep the builds an interrupted run finished")
    ap.add_argument("--plot-only", action="store_true")
    a = ap.parse_args(argv)
    p = P.load()
    n = a.n or (5 if a.quick else 30)
    if a.plot_only:
        d = json.loads((OUT / f"{TAG}.json").read_text())
        return plot(d["builds"], d["summary"], len(d["builds"]))
    builds = []
    with mp.get_context("fork").Pool(a.jobs) as pool:
        for b in pool.imap(_job, [(p, seed, a.quick, a.resume) for seed in range(1, n + 1)]):
            builds.append(b)
            print(f"[mc] build {b['seed']} done ({b['runtime_s']:.0f} s)", flush=True)
            (OUT / f"{TAG}.json").write_text(json.dumps({"backend": PL._backend(), "builds": builds,
                                                         "summary": summarise(builds)}, indent=1, default=float))
    summ = summarise(builds)
    (OUT / f"{TAG}.json").write_text(json.dumps({"backend": PL._backend(), "builds": builds, "summary": summ,
                                                 "tests": TESTS, "times_min": TIMES_MIN, "cal_A": K.CAL_D,
                                                 "cal_B": DENSE}, indent=1, default=float))
    plot(builds, summ, n)


def plot(builds, summ, n):
    fig, ax = plt.subplots(1, 3, figsize=(12.5, 3.6))
    for i, k in enumerate(["A_fit", "A_tpl", "C_fit", "C_tpl"]):
        v = np.array([x for b in builds for D in b["err"][k] for x in b["err"][k][D]])
        ax[0].hist(np.clip(v, -20, 20), bins=np.linspace(-20, 20, 41), histtype="step", lw=1.5, color=C[i],
                   label=f"{k}: pass {np.mean(np.abs(v) <= 3)*100:.0f} %")
    ax[0].axvspan(-3, 3, color="#eeeeee", zorder=-1)
    ax[0].set(title=f"|ΔD| over {n} builds × {len(TESTS)} unseen sizes × {len(TIMES_MIN)} times",
              xlabel="D error (µm, clipped ±20)", ylabel="count")
    ax[0].legend(fontsize=6)
    labs = ["A_fit", "A_tpl", "B_fit", "B_tpl", "C_fit", "C_tpl"]
    comp = ["build_to_build_std_um_t0", "within_build_drift_rms_um_60min"]
    x = np.arange(len(labs))
    for j, c in enumerate(comp):
        ax[1].bar(x + 0.27 * (j - 0.5), [summ[l][c] for l in labs], 0.27, color=C[j], label=c.replace("_", " "))
    fr = [summ["repeatability"][f"{l.replace('C_', 'B_')} 20_one"]["median_um"] for l in labs]
    ax[1].bar(x + 0.27 * 1.5, fr, 0.27, color=C[2], label="frame noise (stationary std, D 20 one edge)")
    ax[1].axhline(3, color=TEXT2, ls="--", lw=0.8)
    ax[1].set_xticks(x, labs)
    ax[1].set(title="error components (µm)", ylabel="µm")
    ax[1].set_ylim(0, 1.35 * ax[1].get_ylim()[1])  # room for the legend
    ax[1].legend(fontsize=6, loc="upper right")
    av = [b["averaging_B_tpl_D20"] for b in builds if "averaging_B_tpl_D20" in b]
    Ns = [1, 2, 5, 10, 25, 50]
    med = [np.median([v[str(N)] for v in av]) for N in Ns]
    ax[2].loglog(np.array(Ns) / 125 * 1e3, med, "o-", color=C[0], label="std of N-frame means (median build)")
    ax[2].loglog(np.array(Ns) / 125 * 1e3, med[0] / np.sqrt(Ns), ":", color=TEXT2, label="1/√N")
    ax[2].axhline(0.5, color=TEXT2, ls="--", lw=0.8)
    ax[2].set(title="averaged repeatability vs latency (B_tpl, D 20)", xlabel="latency (ms at 125 Hz)",
              ylabel="std of D (µm)")
    ax[2].legend(fontsize=6)
    save(fig, f"{TAG}.png")


if __name__ == "__main__":
    main()
