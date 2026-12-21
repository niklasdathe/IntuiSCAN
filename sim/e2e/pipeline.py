"""Run the ACTUAL Rust edge estimator and calibration (crates/intuiscan-core) on raw-v1
captures written by the simulation.

Order of preference:
1. the `intuiscan` CLI (target/release/intuiscan) when it offers `replay`/`calibrate`
   subcommands (runtime workstream);
2. sim/e2e/rust_bridge (`e2e-bridge`): a thin file-I/O driver over intuiscan-core —
   the same library functions the CLI wraps (process_capture, to_rows, calibrate).
   Built on demand into $INTUISCAN_E2E_TARGET (default /tmp/e2e/rust_target).
The Python port ref_estimator.py is used only for cross-checks, or when neither Rust
path builds (then `BACKEND == "python"` and every result says so).
Neither path reads truth.json.
"""
from __future__ import annotations

import csv
import io
import json
import os
import subprocess
from pathlib import Path

import numpy as np

from .params import REPO

TARGET = Path(os.environ.get("INTUISCAN_E2E_TARGET", "/tmp/e2e/rust_target"))
BRIDGE_DIR = Path(__file__).resolve().parent / "rust_bridge"
BRIDGE = TARGET / "release" / "e2e-bridge"
CLI = REPO / "target" / "release" / "intuiscan"


def _cli_ok() -> bool:
    if not CLI.exists():
        return False
    try:
        r = subprocess.run([str(CLI), "--help"], capture_output=True, text=True, timeout=10)
        return "replay" in (r.stdout + r.stderr) and "calibrate" in (r.stdout + r.stderr)
    except Exception:
        return False


def _bridge_ok() -> bool:
    src = max(p.stat().st_mtime for p in list((REPO / "crates" / "intuiscan-core" / "src").glob("*.rs"))
              + list((BRIDGE_DIR / "src").glob("*.rs")))
    if BRIDGE.exists() and BRIDGE.stat().st_mtime > src:
        return True
    r = subprocess.run(["cargo", "build", "--release", "--offline", "--quiet"], cwd=BRIDGE_DIR,
                       env={**os.environ, "CARGO_TARGET_DIR": str(TARGET)},
                       capture_output=True, text=True)
    return r.returncode == 0 and BRIDGE.exists()


def backend() -> str:
    if os.environ.get("INTUISCAN_E2E_BACKEND"):
        return os.environ["INTUISCAN_E2E_BACKEND"]
    if _cli_ok():
        return "cli"
    if _bridge_ok():
        return "rust-core"
    return "python"


BACKEND = None


def _backend():
    global BACKEND
    if BACKEND is None:
        BACKEND = backend()
    return BACKEND


def _parse_csv(text):
    # "# key=value" lines before the header: docs/formats/edges-v1.md
    lines = [ln for ln in text.splitlines() if not ln.startswith("#")]
    rows = list(csv.DictReader(io.StringIO("\n".join(lines))))
    out = {}
    for k in ("frame", "t_us", "z_mm", "theta_rad", "u_px", "x_mm", "sigma_um", "polarity",
              "flags", "sigma_px", "width_px", "contrast"):
        if rows and k in rows[0]:
            out[k] = np.array([float(r[k]) if r[k] not in ("", "nan") else np.nan for r in rows])
    if not rows:
        out = {k: np.array([]) for k in ("frame", "u_px", "x_mm", "polarity", "flags", "z_mm", "theta_rad")}
    out["frame"] = out["frame"].astype(int)
    out["flags"] = np.nan_to_num(out["flags"]).astype(int)
    return out


def edges(capture, method="fit", calib=None):
    """edges-v1 rows of a capture as a dict of arrays."""
    b = _backend()
    if b == "cli":
        outp = Path(capture) / f"_edges_{method}.csv"
        cmd = [str(CLI), "replay", str(capture), "--out", str(outp), "--method", method] + \
            (["--calib", str(calib)] if calib else [])
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError(f"{' '.join(cmd)} failed: {r.stderr[-2000:]}")
        text = outp.read_text()
        outp.unlink()
        return _parse_csv(text)
    elif b == "rust-core":
        cmd = [str(BRIDGE), "edges", str(capture), "--method", method] + (["--calib", str(calib)] if calib else [])
    else:
        from . import ref_estimator as R
        rows = R.estimate(capture, method=method)
        return {k: np.array([r[k] for r in rows]) for k in ("frame", "u_px", "polarity", "z_mm", "theta_rad")} | \
            {"x_mm": np.full(len(rows), np.nan), "flags": np.zeros(len(rows), int)}
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"{' '.join(cmd)} failed: {r.stderr[-2000:]}")
    return _parse_csv(r.stdout)


def calibrate(artifacts_json, captures, out):
    b = _backend()
    if b == "cli":
        cmd = [str(CLI), "calibrate"] + [str(c) for c in captures] + ["--artifacts", str(artifacts_json), "--out", str(out)]
    elif b == "rust-core":
        cmd = [str(BRIDGE), "calibrate", "--artifacts", str(artifacts_json), "--out", str(out)] + [str(c) for c in captures]
    else:
        raise RuntimeError("calibration needs the Rust core (python fallback has none)")
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"calibrate failed: {r.stderr[-3000:]}")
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
