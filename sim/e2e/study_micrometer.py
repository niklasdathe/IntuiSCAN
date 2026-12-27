"""Our scanner against a published test of a 2D laser micrometer in a CNC lathe (issue #211).
Ours is simulated (prediction) through the ACTUAL Rust runtime, theirs was measured.

    python3 -m sim.e2e.study_micrometer [--builds 3]

Reference: G. Valino, R. Wdowik, J. Misiura, P. Zapico, Non-contact measurement of grinding pins by
means of a 2D laser micrometer, Procedia Manufacturing 13 (2017) 534-541,
doi 10.1016/j.promfg.2017.09.080: Keyence LS-7070, smooth steel shaft of 4 mm.
  Table 1   accuracy +-3 um, repeatability +-0.2 um (2 sigma)
  2.2       U = 3.17 um (k = 2) after calibration on cylindrical gauges;
            one reading per degree, 2.28 turns per place, 5 repeats
  3.1       standard deviation of D over the repeats, shaft: <= 1.6 um (pin turned by hand),
            <= 0.9 um (by the spindle), for 95 % of the places
  3.2       t_R = (Dmax - Dmin)/2 of the shaft <= 0.4 um for 95 % of the places
No reference diameter of the pins is given, so nothing can be said about errors of size.

The simulated shaft is perfectly round.  So its t_R is noise alone, theirs holds the real form too.
Groups of k frames in a row are averaged, so a larger k also means fewer readings in the range.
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
from .figstyle import C, OUT, plt, save

ROOT = Path("/tmp/e2e/micrometer")
D = 4.0
REPEATS, PER_TURN, TURNS = 5, 360, 2.28
N = round(PER_TURN * TURNS)
MEAN_OF = (1, 2, 4, 8, 16)
PAPER = dict(t_R_um=0.4, sigma_D_spindle_um=0.9, sigma_D_hand_um=1.6, repeatability_2s_um=0.2, U_k2_um=3.17)


def run_build(seed):
    b = K.standard_build(P.load(), seed)
    m = K.cal_machine(seed=seed)
    rng = np.random.default_rng([211, seed])
    root = ROOT / f"b{seed}"
    cal = root / "cal/calib.json"
    if not cal.exists():
        K.write_cal_set(b, m, root / "cal", rng, n=63)
        K.calibrate(root / "cal")
    S.write_dark_flat(b, root, rng, n=64)
    m.rpm = 60.0 * b.frame_rate / PER_TURN          # one frame per degree
    d = []
    for _ in range(REPEATS):
        S.capture(b, m, S.Part("cylinder", D=D), S.Shot(n=N, z0=-20.0), root / "s", rng)
        e = PL.edges(root / "s", "fit", cal)
        x = np.full((N, 2), np.nan)
        for f, v, pol, fl in zip(e["frame"], e["x_mm"], e["polarity"], e["flags"]):
            if fl == 0:
                x[int(f), 0 if pol > 0 else 1] = v
        d.append(np.abs(x[:, 0] - x[:, 1]))
    d = np.array(d)
    ok = np.isfinite(d).all(axis=0)
    t_R = {k: float(np.mean([np.ptp(r[: len(r) // k * k].reshape(-1, k).mean(axis=1)) / 2 for r in d[:, ok]]))
           * 1e3 for k in MEAN_OF}
    r = dict(build=seed, frames_used=int(ok.sum()), of=N,
             sigma_frame_um=round(1e3 * float(np.mean(d[:, ok].std(axis=1, ddof=1))), 3),
             sigma_repeats_p95_um=round(1e3 * float(np.quantile(d[:, ok].std(axis=0, ddof=1), 0.95)), 3),
             t_R_um={str(k): round(v, 3) for k, v in t_R.items()},
             mean_error_um=round(1e3 * float(d[:, ok].mean() - D), 3))
    print(r, flush=True)
    return r


def figure(rows):
    fig, ax = plt.subplots(figsize=(6.6, 3.2))
    for r in rows:
        ax.plot(MEAN_OF, [r["t_R_um"][str(k)] for k in MEAN_OF], "o-", color=C[0], lw=1.2, ms=4,
                label="our scanner, simulated, one line per build" if r is rows[0] else None)
    ax.axhline(PAPER["t_R_um"], color=C[1], ls="--", lw=1.4, label="laser micrometer, measured: at most 0.4 µm")
    ax.set_xscale("log", base=2)
    ax.set_xticks(MEAN_OF, MEAN_OF)
    ax.set_ylim(0, None)
    ax.set_xlabel("frames averaged for one reading")
    ax.set_ylabel("(Dmax − Dmin)/2 over 2.28 turns (µm)")
    ax.set_title("Apparent roundness of a smooth Ø4 shaft", loc="left")
    ax.legend(fontsize=8)
    save(fig, "micrometer_tls2.png", note="ours: simulation (prediction)")


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("--builds", type=int, default=3)
    n = a.parse_args().builds
    rows = [run_build(s) for s in range(1, n + 1)]
    (OUT / "micrometer_tls2.json").write_text(json.dumps(dict(paper=PAPER, D_mm=D, builds=rows), indent=1) + "\n")
    figure(rows)
