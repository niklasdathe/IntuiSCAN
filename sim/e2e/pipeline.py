"""Run the ACTUAL Rust edge estimator and calibration (crates/intuiscan-core) on raw-v1
captures written by the simulation. with the
`intuiscan` program (`cargo build --release` at the repo root).  It never reads truth.json.
"""
from __future__ import annotations

import csv
import json
import subprocess
from pathlib import Path

import numpy as np

from .params import REPO

CLI = REPO / "target" / "release" / "intuiscan"


def run(*args) -> str:
    """Run the program, return what it printed; its error message is raised."""
    if not CLI.exists():
        raise FileNotFoundError(f"{CLI}: run `cargo build --release` first")
    r = subprocess.run([str(CLI), *map(str, args)], capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(f"intuiscan {args[0]}: {r.stderr[-3000:]}")
    return r.stdout


def _parse_csv(text):
    # "# key=value" lines before the header: docs/formats/edges-v1.md
    rd = csv.DictReader(ln for ln in text.splitlines() if not ln.startswith("#"))
    rows = list(rd)
    out = {k: np.array([float(r[k]) for r in rows]) for k in rd.fieldnames if k != "method"}
    out["frame"] = out["frame"].astype(int)
    out["flags"] = out["flags"].astype(int)
    return out


def edges(capture, method="fit", calib=None):
    """edges-v1 rows of a capture as a dict of arrays."""
    out = Path(capture) / f"_edges_{method}.csv"
    run("replay", capture, "--out", out, "--method", method, *(["--calib", calib] if calib else []))
    text = out.read_text()
    out.unlink()
    return _parse_csv(text)


def calibrate(artifacts_json, captures, out):
    run("calibrate", *captures, "--artifacts", artifacts_json, "--out", out)
    return json.loads(Path(out).read_text())


def per_frame(e, orientation=+1, use="x_mm"):
    """Top and bottom edge per frame.  Top-type edges have polarity == orientation (dark
    below, bright above in X; sign(dX/du) = orientation, +1 for the TLS-1 optics), the top
    edge is the largest-X one; the bottom edge is the bottom-type edge just below it.
    Edges with bits 1 (low contrast) or 2 (fit not converged) are ignored.
    Returns (frames, x_top, x_bot) arrays (NaN where absent)."""
    fr = np.unique(e["frame"])
    top = np.full(len(fr), np.nan)
    bot = np.full(len(fr), np.nan)
    if len(fr) == 0:
        return fr, top, bot
    ok = ((e["flags"] & 0b110) == 0) & np.isfinite(e[use])
    pol = e["polarity"] * orientation
    for i, f in enumerate(fr):
        sel = (e["frame"] == f) & ok
        xt = e[use][sel & (pol > 0)]
        if len(xt):
            top[i] = xt.max()
            xb = e[use][sel & (pol < 0)]
            xb = xb[xb < top[i]]
            if len(xb):
                bot[i] = xb.max()
    return fr, top, bot
