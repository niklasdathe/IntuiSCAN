"""Writes the example captures sim/e2e/examples/build1 (docs/sim/report.md §13): dark and flat, a Ø20 pin,
a Ø0.1 wire and the calibration of build 1, as the sensor board delivers them (params/tls2.yaml).

    python3 -m sim.e2e.make_example

Reference: none of its own; the pin's true diameter is checked in crates/intuiscan-cli/tests/e2e.rs.
"""
from __future__ import annotations

import shutil
from pathlib import Path

import numpy as np

from . import campaign as K
from . import params as P
from . import scenes as S

SEED = 1
OUT = P.REPO / "sim" / "e2e" / "examples" / f"build{SEED}"
ROOT = Path("/tmp/e2e/example")


def main():
    b = K.standard_build(P.load(), SEED)
    rng = np.random.default_rng(SEED)
    K.write_cal_set(b, K.cal_machine(seed=SEED), ROOT, rng)
    K.calibrate(ROOT)
    shutil.rmtree(OUT, ignore_errors=True)
    S.write_dark_flat(b, OUT, rng, n=8)
    shutil.copy(ROOT / "calib.json", OUT / "calib.json")
    m = K.cal_machine(seed=SEED, rpm=120.0)
    for D in (20.0, 0.1):
        name = f"{'pin' if D > 1 else 'wire'}{D:g}"
        S.capture(b, m, S.Part("pin", D=D, id=name), S.Shot(n=16), OUT / name, rng)


if __name__ == "__main__":
    main()
