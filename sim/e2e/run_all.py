"""Regenerate every end-to-end simulation result (figures in docs/figures/sim, numbers in
sim/e2e/out) in dependency order.

    python3 -m sim.e2e.run_all --quick     # ~1.5 h on 4 cores (5 Monte Carlo builds)
    python3 -m sim.e2e.run_all --full      # many hours (30 builds, finer sweeps)

Results of the adopted design are named *_tls2; run with the TLS-1 parameter file to get the
TLS-1 record (figstyle.TAG).

Needs the Rust CLI (`cargo build --release` at the repo root) or builds the fallback
bridge sim/e2e/rust_bridge; scratch captures go to /tmp/e2e.
"""
from __future__ import annotations

import argparse
import importlib
import time

STEPS = ["study_imaging", "study_l1", "study_sensor", "study_calib", "study_datum",
         "study_profile", "study_join", "study_extend", "study_transfer", "study_reference", "study_light", "study_mc",
         "study_summary", "study_lens_change"]


def main(argv=None):
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--quick", action="store_true")
    g.add_argument("--full", action="store_true")
    ap.add_argument("--only", nargs="*", default=None)
    a = ap.parse_args(argv)
    flag = [] if a.full else ["--quick"]
    from . import pipeline as PL
    print(f"[run_all] estimator backend: {PL._backend()}")
    for s in STEPS:
        if a.only and s not in a.only:
            continue
        t = time.time()
        print(f"[run_all] {s} {' '.join(flag)}", flush=True)
        importlib.import_module(f"sim.e2e.{s}").main(flag)
        print(f"[run_all] {s} done in {time.time() - t:.0f} s", flush=True)


if __name__ == "__main__":
    main()
