"""How far the light may fall before the edges suffer (issue #152), rendered frames of
TLS-2e through the ACTUAL Rust runtime.

    python3 -m sim.e2e.study_light

One calibrated head reads two rods (Ø20, Ø90) for a full turn while the lamp is dimmed; dark,
flat and calibration stay as they were. The sensor model contains the typical charge
transfer loss, proportional to the signal (study_transfer.py has the worst case).

Reference: the rod diameters put into the scene; the spread falls as 1/sqrt(light) where
shot noise dominates (EMVA 1288 R4.0 eq. 15). Predictions only.
"""
from __future__ import annotations

import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from . import campaign as K
from . import params as P
from . import pipeline as PL
from . import scenes as S
from .figstyle import C, OUT, TAG, TEXT2, plt, save

ROOT = Path("/tmp/e2e/light")
SEED = 4
LIGHT = (1.0, 0.85, 0.72, 0.68, 0.5, 0.35, 0.25, 0.15, 0.12)
RODS = (20.0, 90.0)


def job(a):
    D, k, seed = a
    b = K.standard_build(P.load(), SEED)
    rng = np.random.default_rng(seed)
    shot = S.Shot(n=125, led_scale=k, theta0=rng.uniform(0, 2 * np.pi), flat_ref="../cal/flat", dark_ref="../cal/dark")
    path = ROOT / f"D{D:g}_{k:g}"
    S.capture(b, K.cal_machine(seed=SEED), S.Part("rod", D=D), shot, path, rng)


def main(argv=None):
    ROOT.mkdir(parents=True, exist_ok=True)
    jobs = [(D, k, 200 + i) for i, (D, k) in enumerate((D, k) for D in RODS for k in LIGHT)]
    with ProcessPoolExecutor(4) as ex:
        futs = [ex.submit(job, j) for j in jobs]
        K.write_cal_set(K.standard_build(P.load(), SEED), K.cal_machine(seed=SEED), ROOT / "cal",
                        np.random.default_rng(9))
        K.calibrate(ROOT / "cal")
        for f in futs:
            f.result()
    res = {}
    for D in RODS:
        r = res[f"{D:g}"] = dict(light=LIGHT, err_D_um=[], frame_std_X_um=[], frames_with_edge=[])
        for k in LIGHT:
            path = ROOT / f"D{D:g}_{k:g}"
            _, top, _ = PL.per_frame(PL.edges(path, "fit", ROOT / "cal" / "calib.json"))
            tr = json.loads((path / "truth.json").read_text())["frames"]
            ok = np.isfinite(top)
            res_x = top - np.array([f["x_top_mm"] for f in tr])[:len(top)] if ok.all() and len(top) == len(tr) else np.array([np.nan])
            r["err_D_um"].append(2e3 * float(np.nanmean(top)) - 1e3 * D)
            r["frame_std_X_um"].append(1e3 * float(np.nanstd(res_x)))
            r["frames_with_edge"].append(int(ok.sum()))
            print(D, k, {n: v[-1] for n, v in r.items() if n != "light"}, flush=True)
    (OUT / f"light{TAG}.json").write_text(json.dumps(res, indent=1))
    figure(res)


def figure(res):
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.9))
    x = 100 * np.array(LIGHT)
    for a in ax:
        a.axvspan(5, 70, color="#fdeee5", zorder=-2)
        a.set(xlabel="light, % of the calibration", xlim=(103, 5))
    ax[0].text(68, 2.55, "no edges at all here before issue #152", fontsize=8, color=C[1])
    for y in (-3, 3):
        ax[0].axhline(y, color=TEXT2, ls="--", lw=0.9)
    for i, (D, r) in enumerate(res.items()):
        ax[0].plot(x, r["err_D_um"], "o-", color=C[(0, 2)[i]], label=f"Ø{D} rod")
        ax[1].plot(x, r["frame_std_X_um"], "o-", color=C[(0, 2)[i]], label=f"Ø{D} rod")
    s = res[f"{RODS[0]:g}"]["frame_std_X_um"][0]
    ax[1].plot(x, s / np.sqrt(x / 100), ":", color=TEXT2, label="1/√light")
    ax[0].set(ylabel="D error, mean of one turn (µm)", ylim=(-3.4, 3.4), title="Diameter with a fading lamp (dashed: ±3 µm)")
    ax[1].set(ylabel="σ of one frame, one edge (µm)", ylim=(0, None), title="Noise of a single frame")
    ax[0].legend(fontsize=8, loc="center left", bbox_to_anchor=(0, 0.72))
    ax[1].legend(fontsize=8, loc="upper left")
    save(fig, f"light{TAG}.png")


if __name__ == "__main__":
    main()
