"""Building blocks shared by the calibration, Monte Carlo, datum and speed studies:
write a calibration set (certified pins) for one build, calibrate it with the ACTUAL
Rust calibration, measure parts with the frozen calibration, and score the results
against truth.json (only this scoring code reads truth; the estimator never does)."""
from __future__ import annotations

import dataclasses
import json
import shutil
from pathlib import Path

import numpy as np

from . import params as P
from . import pipeline as PL
from . import scenes as S

# Calibration artifacts: DIN 2269 gauge pins up to 20 mm, cylindrical setting masters /
# plug gauges above (ISO 286 / ISO 1938 type).  Certified-diameter uncertainty
# u = 0.5 µm (k = 1) is ASSUMED (a calibration certificate of a class-0 pin or master).
CAL_D = (1.0, 3.0, 6.0, 10.0, 16.0, 25.0, 40.0, 60.0, 80.0, 100.0)
TEST_D = (0.1, 0.5, 2.0, 4.5, 8.0, 12.7, 20.0, 32.0, 50.0, 70.0, 90.0, 104.0)
U_CERT_UM = 0.5
U_CERT = {}             # per-size certificate sigma (um), default U_CERT_UM
TRUE_SIGMA = {}         # per-size sigma of (true - certified) diameter (um), default 0
# Parameter sets other than TLS-1 give their own artifact lists in simulation.campaign
# (params/tlsmini.yaml: G10 balls + one DIN 2269 datum pin).
_camp = (P.load().get("simulation") or {}).get("campaign") or {}
if _camp:
    _cv = lambda k: _camp[k]["value"] if isinstance(_camp.get(k), dict) else _camp.get(k)
    CAL_D = tuple(float(x) for x in _cv("cal_D"))
    TEST_D = tuple(float(x) for x in _cv("test_D"))
    U_CERT = {float(k): float(v) for k, v in (_cv("cal_u_um") or {}).items()}
    TRUE_SIGMA = {float(k): float(v) for k, v in (_cv("cal_true_sigma_um") or {}).items()}


def cal_machine(seed=0, **kw):
    """Machine state for a calibration / measurement session: warmed up (4 h), spindle
    turning at 60 r/min (one revolution = 125 frames at 125 Hz)."""
    base = dict(seed=seed, rpm=60.0, t_since_start_s=4 * 3600.0)
    base.update(kw)
    return S.Machine(**base)


def write_cal_set(build, machine, root, rng, sizes=CAL_D, n=125, z0=-10.0, dT=0.0, Y=0.0,
                  true_sizes=None):
    """Captures of certified pins + artifacts.json.  true_sizes: actual diameters if they
    differ from the certified values (certificate error)."""
    root = Path(root)
    if root.exists():
        shutil.rmtree(root)
    S.write_dark_flat(build, root, rng, n=64, dT=dT)
    arts, caps = [], {}
    for i, D in enumerate(sizes):
        aid = f"pin{D:g}"
        Dt = true_sizes[i] if true_sizes is not None else D
        if true_sizes is None and TRUE_SIGMA.get(D, 0.0) > 0:
            # uncertified artifact (e.g. G10 ball): actual diameter differs from the value used
            Dt = D + float(np.random.default_rng(int(D * 1000) + 7 * (machine.seed or 0)).normal(0, TRUE_SIGMA[D])) * 1e-3
        part = S.Part("pin", D=Dt, id=aid, surface="polished")
        shot = S.Shot(n=n, z0=z0, theta0=rng.uniform(0, 2 * np.pi), artifact_id=aid, dT=dT, Y=Y)
        S.capture(build, machine, part, shot, root / aid, rng)
        arts.append(dict(id=aid, kind="pin", diameter_mm=D, u_diameter_um=U_CERT.get(D, U_CERT_UM), center_x_mm=0.0,
                         certificate="simulated DIN 2269 / setting master"))
        caps[aid] = aid
    (root / "artifacts.json").write_text(json.dumps(
        {"format": "intuiscan-artifacts-v1", "artifacts": arts, "captures": caps}, indent=1))
    return root


def calibrate(root, sizes=CAL_D):
    root = Path(root)
    return PL.calibrate(root / "artifacts.json", [root / f"pin{D:g}" for D in sizes], root / "calib.json")


@dataclasses.dataclass
class Result:
    D_true: float
    D_one: float            # 2 * mean X_top (calibrated centerline)
    D_two: float            # mean (X_top - X_bot), NaN when one edge only
    x_top: np.ndarray       # per frame
    x_bot: np.ndarray
    truth: dict


def measure(build, machine, part, shot, path, rng, calib, method="fit", table=None):
    """Capture + Rust edges with the frozen calibration; returns Result."""
    S.capture(build, machine, part, shot, path, rng, table=table)
    e = PL.edges(path, method, calib)
    fr, top, bot = PL.per_frame(e)
    truth = json.loads((Path(path) / "truth.json").read_text())
    Dt = float(np.mean([f["D_true_mm"] for f in truth["frames"]]))
    return Result(Dt, float(2 * np.nanmean(top)), float(np.nanmean(top - bot)) if np.isfinite(bot).any() else np.nan,
                  top, bot, truth)


# ---------------------------------------------------------------------------
# Edge physics not contained in the thin-screen tables (from study_imaging)
# ---------------------------------------------------------------------------

def _thick_table():
    from .figstyle import OUT, BASE_OUT
    for d in (OUT, BASE_OUT):      # parameter-set table first, TLS-1 table as fallback
        try:
            return json.loads((d / "thick_bias.json").read_text())
        except Exception:
            pass
    return None


_TB = _thick_table()


def physics_bias(R, surface="polished", material="steel"):
    """Outward shift (mm) of the 50 % edge of a real cylinder relative to the thin-screen
    model: thick-object (exact Mie / Leontovich) bias for polished metal, interpolated
    in log D and extrapolated beyond the computed range with the fitted power law
    (UNVERIFIED extrapolation, see report §2); 'matte' -> 0 (thin screen); 'turned:<Ra>'
    adds the optical edge depth below the peak envelope found in the 2-D feed-mark
    model (edge ~ 1.32 Ra below the peaks, nose radius 0.4 mm)."""
    D = 2 * R
    b = 0.0
    surf = surface.split(":")[0]
    if _TB is not None and surf in ("polished", "turned"):
        key = "Al unpolarised" if material.lower().startswith("al") else "steel unpolarised"
        Ds = np.array(_TB["D_mm"])
        v = np.array(_TB[key])
        if D <= Ds[-1]:
            b = float(np.interp(np.log(D), np.log(Ds), v))
        else:
            f = _TB["powerlaw_fit"][key]
            b = float(v[-1] * (D / Ds[-1]) ** f["exponent"])
        b *= 1e-3
    if surf == "turned":
        Ra = float(surface.split(":")[1]) if ":" in surface else 1.6
        b -= 1.32 * Ra * 1e-3
    return b


def standard_build(p, seed, **kw):
    """The baseline build used by the studies: real-ray-trace receiver with tolerances
    (sim/optics, set 'cheap_k9'), thick-object and surface physics, PRNU 1 % rms
    (see report: with 3 % the runtime's contamination flag rejects most calibration
    edges — a runtime gap)."""
    base = dict(optics_model="trace", thick_bias=physics_bias, sensor_kw=dict(prnu_rms=0.01))
    sk = kw.pop("sensor_kw", None)
    if sk:
        base["sensor_kw"] = {**base["sensor_kw"], **sk}
    base.update(kw)
    return S.Build(p, seed=seed, **base)


def profile(capture, calib, method="fit", dz=0.1):
    """profile-v1 of a capture via the Rust CLI (edges -> profile)."""
    import subprocess
    capture = Path(capture)
    if PL._backend() != "cli":
        raise RuntimeError("profile needs the intuiscan CLI")
    e = capture / f"_edges_{method}.csv"
    out = capture / f"_profile_{method}.json"
    r = subprocess.run([str(PL.CLI), "replay", str(capture), "--out", str(e), "--method", method,
                        "--calib", str(calib)], capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(r.stderr)
    r = subprocess.run([str(PL.CLI), "profile", str(e), "--out", str(out), "--calib", str(calib),
                        "--method", method, "--dz", str(dz)], capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(r.stderr)
    return json.loads(out.read_text())
