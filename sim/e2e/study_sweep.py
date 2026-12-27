"""Swept-pin calibration against wavy window glass, end to end (issue #103).

One TLS-2e build gets a wavy receiver window (study_stray.waviness, bias d (n - 1) h').
It is calibrated by the ACTUAL Rust `calibrate`: from ten pins and masters on the spindle
axis (campaign.CAL_D), and with `--sweep` from D1, D10 and D50 on the axis and two to four
pins moved across the field.  Then cylinders the calibration never saw are measured on the axis with one
edge.  Sweep positions are not given to the calibration.  All results are predictions.

Assumed: the pin stands still during a frame (0.14 mm between frames; a slow hand slide);
the 50 mm gauge block is modelled as a D50 cylinder; certificates are exact in the
simulation but declared with u = 0.25 um.

Reference: the diameters in truth.json.
"""
from __future__ import annotations

import argparse
import json
import shutil
import subprocess
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from . import campaign as K
from . import params as P
from . import pipeline as PL
from . import scenes as S
from .figstyle import C, OUT, TEXT2, plt, save
from .study_stray import waviness

ROOT = Path("/tmp/e2e/sweep")
KEEP = False                # keep the captures for debugging
FIELD = (-3.8, 52.5)        # X range the edges of a swept pin cover, mm
SETS = {"10 pins on the axis": (), "swept Ø10, 50": (10.0, 50.0), "swept Ø1, 10, 50": (1.0, 10.0, 50.0),
        "swept Ø1, 3, 10, 50": (1.0, 3.0, 10.0, 50.0)}
AXIS = (1.0, 10.0, 50.0)    # on the axis for the swept sets; without a sweep: campaign.CAL_D
TURN = 25                   # frames per spindle turn and per static capture
TESTS = tuple(np.round(np.r_[2.0, np.arange(4.4, 103, 3.3)], 1))
CASES = {"no waviness": 0.0, "polished": 0.01, "float, best": 0.03, "float, middle": 0.15}


class Slide(S.Machine):
    """Carries the pin across the field; one position per frame."""
    lo = hi = 0.0
    n = 1
    rate = 125.0

    def Xc(self, z, t, theta, rng=None):
        k = np.round(np.asarray(t) * self.rate)
        return self.lo + (self.hi - self.lo) * k / (self.n - 1)


def one(job):
    name, wca, seed, n = job
    p = P.load()
    rng = np.random.default_rng(100 + seed)
    root = ROOT / f"{name.replace(' ', '_').replace(',', '')}_{seed}"
    shutil.rmtree(root, ignore_errors=True)
    b = K.standard_build(p, seed)
    if wca:
        d, x = P.v(p, "object.clearance_window_y_mm"), np.arange(-8, 56.01, 0.1)
        w = d * (1.52 - 1) * (waviness(rng, x, wca)[1] + waviness(rng, x, wca)[1])
        b.l1_bias = lambda X: np.interp(X, x, w)
    m = K.cal_machine(seed, rpm=60.0 * b.frame_rate / TURN)
    K.write_cal_set(b, m, root, rng, sizes=K.CAL_D + (50.0,), n=TURN)
    arts = json.loads((root / "artifacts.json").read_text())
    arts["artifacts"] = [dict(id=f"pin{D:g}", kind="pin", diameter_mm=D, u_diameter_um=0.25, center_x_mm=0.0,
                              certificate="simulated")
                         for D in sorted({3.0, 50.0, *K.CAL_D})]
    for D in (1.0, 3.0, 10.0, 50.0):
        s = Slide(seed=seed)
        s.lo, s.hi, s.n, s.rate = FIELD[0] + D / 2 + 0.2, FIELD[1] - D / 2, n, b.frame_rate
        S.capture(b, s, S.Part("pin", D=D), S.Shot(n=n, sub_exposures=1, artifact_id=f"pin{D:g}"), root / f"sweep{D:g}", rng)
    (root / "artifacts.json").write_text(json.dumps(arts))
    for D in TESTS:
        S.capture(b, m, S.Part("pin", D=float(D)), S.Shot(n=TURN, theta0=1.0), root / f"test{D:g}", rng)
    res = {}
    for label, sw in SETS.items():
        out = root / f"calib{len(sw)}.json"
        cmd = [str(PL.CLI), "calibrate", *[str(root / f"pin{D:g}") for D in (AXIS if sw else K.CAL_D)], "--artifacts",
               str(root / "artifacts.json"), "--out", str(out)]
        if sw:
            cmd += ["--sweep", ",".join(str(root / f"sweep{D:g}") for D in sw)]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode:
            raise RuntimeError(r.stderr)
        cal = json.loads(out.read_text())
        err = []
        for D in TESTS:
            _, top, _ = PL.per_frame(PL.edges(root / f"test{D:g}", "fit", out))
            err.append(float(2 * np.nanmean(top) - D) * 1e3)
        f = cal["maps"]["fit"].get("field")
        res[label] = dict(err_um=err, warnings=[w for w in cal["warnings"] if w.startswith("fit")],
                          u_max_um=max(f["u_mm"]) * 1e3 if f else None)
    if not KEEP:
        shutil.rmtree(root)
    return name, seed, res


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", type=int, default=4)
    ap.add_argument("--n", type=int, default=400, help="frames per sweep")
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--cases", default=",".join(map(str, range(len(CASES)))))
    ap.add_argument("--plot-only", action="store_true")
    a = ap.parse_args(argv)
    f = OUT / "sweep.json"
    if not a.plot_only:
        cs = [list(CASES.items())[int(i)] for i in a.cases.split(",")]
        jobs = [(k, w, s, a.n) for k, w in cs for s in range(1, a.seeds + 1)]
        res = {"tests_mm": TESTS, "frames_per_sweep": a.n, "wca_um": CASES, "runs": []}
        with ProcessPoolExecutor(a.jobs) as ex:
            for name, seed, r in ex.map(one, jobs):
                res["runs"].append(dict(case=name, seed=seed, sets=r))
                print(name, seed, {k: (round(max(map(abs, v["err_um"])), 2), v["u_max_um"] and round(v["u_max_um"], 2))
                                   for k, v in r.items()}, flush=True)
        f.write_text(json.dumps(res, indent=1))
    figure(json.loads(f.read_text()))


def figure(res):
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.9), gridspec_kw=dict(width_ratios=(1.25, 1)))
    show = [("10 pins on the axis", C[1]), ("swept Ø1, 3, 10, 50", C[0])]
    for label, c in show:
        for i, r in enumerate(r for r in res["runs"] if r["case"] == "float, best"):
            ax[0].plot(res["tests_mm"], r["sets"][label]["err_um"], "-", color=c, lw=1.1,
                       label=label if i == 0 else None)
    for s in (-3, 3):
        ax[0].axhline(s, color=TEXT2, ls="--", lw=0.8)
    ax[0].set(title="error of unseen diameters, best float-glass window, one line per build",
              xlabel="diameter (mm)", ylabel="D error (µm)")
    ax[0].legend(fontsize=8)
    cases = list(dict.fromkeys(r["case"] for r in res["runs"]))
    for j, label in enumerate(SETS):
        for i, k in enumerate(cases):
            v = [max(map(abs, r["sets"][label]["err_um"])) for r in res["runs"] if r["case"] == k]
            x = i + (j - 1.5) * 0.18
            ax[1].plot([x] * len(v), v, "o", ms=4, color=C[(1, 3, 2, 0)[j]], label=label if i == 0 else None)
    ax[1].axhline(3, color=TEXT2, ls="--", lw=0.8)
    ax[1].text(-0.4, 3.15, "target 3 µm", fontsize=7, color=TEXT2)
    ax[1].set_yscale("log")
    ax[1].set_xticks(range(len(cases)), cases)
    ax[1].set(title="largest error of each build", ylabel="|D error| (µm)", xlabel="window glass")
    ax[1].legend(fontsize=7)
    save(fig, "sweep.png")


if __name__ == "__main__":
    main()
