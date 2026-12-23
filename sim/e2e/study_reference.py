"""The chuck band and the spindle flange as the running centerline (issue #143), rendered
frames through the ACTUAL Rust runtime (`intuiscan reference`, `replay --ref --band`).

    python3 -m sim.e2e.study_reference

One calibrated head (traced receiver of the parameter set) works for two hours while the
room warms its frame and the headstock is still rising. Every 20 min a ground rod is
measured twice from the same frames: with the centerline frozen at the calibration, and
with the centerline from the band read before and after the scan. After an hour the chuck
is taken off and put back 25 um off its old place, and the band table is made again from
the flange, without a gauge pin.

Not in this scene: axis tilt and the growth of the chuck (kinematic study,
study_chuck_datum.py: 1.2 um p95 on D once warm) and carriage straightness between band and
part (mapped with a rod, study_datum.py). Predictions only.

Reference: closed form, docs/optics/reference-ring.md sec. 1, X_c = X_band - R_band; the
truth is the rod diameter put into the scene.
"""
from __future__ import annotations

import json
import subprocess
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from . import campaign as K
from . import params as P
from . import pipeline as PL
from . import scenes as S
from .figstyle import C, OUT, TAG, TEXT2, plt, save

ROOT = Path("/tmp/e2e/reference")
SEED = 4
D_ROD = 40.0
Z_BAND, Z_FLANGE, Z_ROD = 2.0, -62.0, 60.0    # mm, reference-ring.md sec. 3b
HEAD_K_PER_H = 1.5                            # inside params mechanics.ambient_drift_K_per_h
WARM_S = 3600.0                               # spindle running time at the calibration
MINUTES = (0, 20, 40, 60, 80, 100, 120)
CHUCK_CHANGE = 70                             # min

FLANGE = S.Part("flange", D=96.0, ecc_mm=0.004, ecc_phase=0.4)
BAND = S.Part("band", D=99.6, ecc_mm=0.012, ecc_phase=2.0, lobes=2, lobe_amp_mm=0.001)
BAND2 = S.Part("band", D=99.6, ecc_mm=0.031, ecc_phase=-0.9, lobes=2, lobe_amp_mm=0.001)


def machine():
    # straightness is mapped separately: 0 here, so that only the centerline is tested
    return K.cal_machine(seed=SEED, t_since_start_s=WARM_S, straight_um_per_300=0.0)


def job(a):
    """Render one capture of one revolution."""
    name, part, z, minute, seed = a
    b = K.standard_build(P.load(), SEED)
    rng = np.random.default_rng(seed)
    shot = S.Shot(n=125, z0=z, theta0=rng.uniform(0, 2 * np.pi), t0_s=60.0 * minute,
                  dT=HEAD_K_PER_H * minute / 60.0, flat_ref="../cal/flat", dark_ref="../cal/dark")
    S.capture(b, machine(), part, shot, ROOT / name, rng)
    return name


def cli(*args):
    r = subprocess.run([str(PL.CLI), *map(str, args)], capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(r.stderr)
    return r.stderr + r.stdout


def x_top(csv):
    """Mean of the clean upper edge (mm)."""
    _, top, _ = PL.per_frame(PL._parse_csv(Path(csv).read_text()))
    return float(np.nanmean(top))


def info(csv):
    return dict(ln[1:].strip().split("=", 1) for ln in Path(csv).read_text().splitlines()
                if ln.startswith("#") and "=" in ln)


def table_at(t, theta):
    k = np.arange(1, len(t["r"]["cos_mm"]) + 1)[:, None]
    return (np.array(t["r"]["cos_mm"]) @ np.cos(k * theta)
            + np.array(t["r"]["sin_mm"]) @ np.sin(k * theta)) * 1e3


def main(argv=None):
    ROOT.mkdir(parents=True, exist_ok=True)
    rod = S.Part("rod", D=D_ROD, ecc_mm=0.008, ecc_phase=1.0)
    jobs = [("flange0", FLANGE, Z_FLANGE, 0.0), ("band0", BAND, Z_BAND, 0.0),
            ("flange1", FLANGE, Z_FLANGE, CHUCK_CHANGE), ("band1", BAND2, Z_BAND, CHUCK_CHANGE)]
    for m in MINUTES:
        b = BAND if m < CHUCK_CHANGE else BAND2
        jobs += [(f"b{m}", b, Z_BAND, m), (f"rod{m}", rod, Z_ROD, m + 0.2), (f"a{m}", b, Z_BAND, m + 0.4)]
    jobs.append(("wrong", BAND2, Z_BAND, CHUCK_CHANGE + 2))
    b = K.standard_build(P.load(), SEED)
    with ProcessPoolExecutor(4) as ex:
        futs = [ex.submit(job, (*j, 100 + i)) for i, j in enumerate(jobs)]
        K.write_cal_set(b, machine(), ROOT / "cal", np.random.default_rng(9))
        K.calibrate(ROOT / "cal")
        for f in futs:
            f.result()
    cal, ref = ROOT / "cal" / "calib.json", ROOT / "ref.json"
    cli("reference", "flange", ROOT / "flange0", "--calib", cal, "--out", ref)
    cli("reference", "band", ROOT / "band0", "--flange", ROOT / "flange0", "--ref", ref, "--calib", cal, "--out", ref)
    tab = [json.loads(ref.read_text())["band"]]
    rows, seat, refused = [], None, None
    for m in MINUTES:
        if m > CHUCK_CHANGE and seat is None:
            # the old table on the moved chuck: the runtime must say so
            e = ROOT / "wrong.csv"
            cli("replay", ROOT / "rod80", "--calib", cal, "--ref", ref, "--band", ROOT / "wrong", "--out", e)
            refused = info(e).get("datum_invalid")
            seat = cli("reference", "band", ROOT / "band1", "--flange", ROOT / "flange1", "--ref", ref,
                       "--calib", cal, "--out", ref)
            tab.append(json.loads(ref.read_text())["band"])
        frozen, banded = ROOT / f"frozen{m}.csv", ROOT / f"band{m}.csv"
        cli("replay", ROOT / f"rod{m}", "--calib", cal, "--out", frozen)
        cli("replay", ROOT / f"rod{m}", "--calib", cal, "--ref", ref, "--band", ROOT / f"b{m}",
            "--band-after", ROOT / f"a{m}", "--ref-out", ref, "--out", banded)
        rows.append(dict(minute=m, head_K=HEAD_K_PER_H * m / 60,
                         err_D_frozen_um=2e3 * x_top(frozen) - 1e3 * D_ROD,
                         err_D_band_um=2e3 * x_top(banded) - 1e3 * D_ROD,
                         invalid=info(banded).get("datum_invalid")))
        print(rows[-1], flush=True)
    res = dict(rows=rows, seating_message=seat, old_table_message=refused, D_mm=D_ROD, seed=SEED,
               warm_s=WARM_S, chuck_change_min=CHUCK_CHANGE, tables=tab)
    (OUT / f"reference{TAG}.json").write_text(json.dumps(res, indent=1))
    figure(res)
    print(refused, seat, sep="\n")


def figure(res):
    r = res["rows"]
    t = [x["minute"] for x in r]
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.9), width_ratios=(1.25, 1))
    a = ax[0]
    a.axhspan(-3, 3, color="#eeeeee", zorder=-1)
    a.text(1, -2.9, "±3 µm target", fontsize=7, color=TEXT2, va="bottom")
    f, b = [x["err_D_frozen_um"] for x in r], [x["err_D_band_um"] for x in r]
    a.plot(t, f, "o-", color=C[1])
    a.plot(t, b, "o-", color=C[0])
    a.text(5, -9, "centerline frozen at the calibration", color=C[1],
           ha="left", va="center", fontsize=8)
    a.text(42, 0.9, "centerline from the chuck band", color=C[0], ha="center", va="bottom", fontsize=8)
    a.axvline(res["chuck_change_min"], color=TEXT2, ls="--", lw=0.9)
    a.annotate("chuck taken off and put back,\nband recorded again from the flange",
               (res["chuck_change_min"], 0.04), xycoords=("data", "axes fraction"), xytext=(5, 0),
               textcoords="offset points", fontsize=7, color=TEXT2, va="bottom")
    a.set(title=f"Ø{res['D_mm']:g} rod: diameter error while the machine warms up",
          xlabel="time after calibration (min)", ylabel="D error (µm)")
    th = np.linspace(0, 2 * np.pi, 361)
    for i, (tb, l) in enumerate(zip(res["tables"], ("first mounting", "after the chuck change"))):
        y = table_at(tb, th)
        ax[1].plot(np.degrees(th), y, color=C[0] if i == 0 else C[2], label=l)
    ax[1].set(title="Band runout table R(θ) in the runtime", xlabel="spindle angle (deg)",
              ylabel="R(θ) − mean (µm)", xticks=range(0, 361, 90))
    ax[1].legend(fontsize=8, loc="upper right")
    save(fig, f"reference_band{TAG}.png")


if __name__ == "__main__":
    main()
