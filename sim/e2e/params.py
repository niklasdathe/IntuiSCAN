"""Access to the single parameter set params/tls1.yaml.

Every number the end-to-end simulation uses comes from params/tls1.yaml or is
defined (with a tag and a reason) in SIM_DEFAULTS below.  SIM_DEFAULTS mirrors the
`simulation:` section proposed for params/tls1.yaml (see docs/sim/report.md); when
that section exists in the YAML, the YAML values win.
"""
from __future__ import annotations

import copy
import functools
import os
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[2]
PARAMS_PATH = Path(os.environ.get("INTUISCAN_PARAMS", REPO / "params" / "tls2.yaml"))

# Simulation-only parameters (tag: assumed unless stated).  Values in µm, mm, s.
SIM_DEFAULTS = {
    # spectrum: Gaussian of params.source.spectral_fwhm_nm sampled at n points
    "n_wavelengths": 5,
    # number of source points across the illumination pupil (X direction)
    "n_source_points": 300,         # converged to < 0.05 µm at sigma 3.6 (docs/sim/report.md §2)
    # object-space sampling of the optical field (µm)
    "dx_um": 1.0,
    "window_mm": 16.384,
    # Sensor model (TCD1304DG). Datasheet values marked 'sourced' are transcribed from
    # the Toshiba TCD1304DG datasheet, typical values, checked against rev. 1.5 (2026-05-20)
    # p. 3 on 2026-12-22 (issue #141).
    "sensor": {
        "elements": 3694,                 # sourced: 32 dummy + 3648 active + 14 dummy
        "active_first": 32,               # sourced (D0..D31 dummy/shielded outputs)
        "dark_ref_pixels": [16, 28],      # sourced: light-shielded (optical black) outputs
        "sensitivity_V_per_lxs": 160.0,   # sourced typ (min 110)
        "saturation_exposure_lxs": 0.004, # sourced typ
        "dark_signal_mV": 2.0,            # sourced typ at 25 C, 10 ms integration
        "conversion_uV_per_e": 5.0,       # calculated from sensitivity + illuminant A (sensor.py)
        "conversion_range_uV_per_e": [2.9, 12.0],  # -> full well 50k..210k e
        "qe_525nm": 0.55,                 # assumed (silicon CCD, no AR coating), range [0.4, 0.7]
        "readout_noise_mV_rms": 1.0,      # params.sensor.dark_noise_mV_rms (assumed)
        "prnu_pct_rms": 3.0,              # params.sensor.prnu_pct (assumed); datasheet max is 10 % p-p
        "dsnu_mV_rms": 0.5,               # assumed
        "adc_vref_mV": 3300.0,            # STM32 ADC full scale (assumed)
        "video_offset_mV": 2500.0,        # sourced typ OS DC level ~2.5 V (range 1.5-3.5)
        # Baseline read-out = Esben Rossel STM32F401 board (docs/electronics/design.md §3):
        # unity-gain follower into the 3.3 V 12-bit ADC; OS DC ~2.5 V -> 3103 counts dark,
        # 600 mV swing = 745 codes.  Option (design.md §3): gain-4 offset stage + 16-bit ADC.
        "analog_gain": 1.0,               # sourced (board topology), unverified gain accuracy
        "dark_level_counts": 3103,        # calculated: 2500 mV / 0.806 mV
        "transfer_loss_exponent": 1.0,    # assumed: 1 = lost charge proportional to the packet,
                                          # 0 = a fixed charge per transfer (sensor.py)
    },
    "photometry": {
        "led_flux_W": 0.27,               # sourced: Luminus SST-10-G, 270 [190, 350] mW at 350 mA
                                          # (docs/bom/params-proposals.md)
        "led_flux_range_W": [0.19, 0.35],
        "led_current_mA": 350.0,
        "diffuser_transmission": 0.40,    # assumed (opal PMMA 2 mm)
        "diffuser_spot_diam_mm": 4.0,     # assumed spot of the LED on the opal
        "optics_transmission": 0.80,      # TLS-1: 4 uncoated surfaces; TLS-2e value in params/tls2.yaml
        "window_transmission": 0.92,      # assumed, two uncoated glass windows ~0.96 each
    },
    "timing": {
        "frame_rate_hz": 125.0,
        "exposure_us": 700.0,             # ~70 % full well at nominal LED (sensor.py budget)
        "latch_jitter_us_rms": 2.0,       # assumed MCU latch jitter
    },
    "scan": {
        "spindle_rpm": 120.0,             # assumed, during a profile scan
        "vz_mm_per_s": 1.0,               # assumed traverse speed
        "z_um_per_count": 1.0,            # params.machine.z_scale_resolution_um
    },
}


@functools.lru_cache(maxsize=4)
def _load(path: str) -> dict:
    with open(path, "r", encoding="utf-8") as f:
        return yaml.safe_load(f)


def load(path: str | os.PathLike | None = None) -> dict:
    """Return the YAML parameter set as a nested dict (a copy)."""
    return copy.deepcopy(_load(str(path or PARAMS_PATH)))


def v(p: dict, dotted: str):
    """Value of a tagged entry, e.g. v(p, 'receiver.NA_object')."""
    node = p
    for k in dotted.split("."):
        node = node[k]
    if isinstance(node, dict) and "value" in node:
        return node["value"]
    return node


def sim(p: dict | None = None) -> dict:
    """Simulation parameters: SIM_DEFAULTS overlaid by params.simulation if present."""
    p = p if p is not None else load()
    out = copy.deepcopy(SIM_DEFAULTS)
    extra = p.get("simulation") or {}

    def merge(a, b):
        for k, val in b.items():
            if isinstance(val, dict) and "value" in val:
                val = val["value"]
            if isinstance(val, dict) and isinstance(a.get(k), dict):
                merge(a[k], val)
            else:
                a[k] = val
    merge(out, extra)
    return out


def version(p: dict | None = None) -> str:
    p = p if p is not None else load()
    return str(p.get("version", "unknown"))


def sigma_ill(p: dict | None = None) -> float:
    """Illumination fill factor in X: sigma = a_x / (2 NA f_T) (source aperture width a_x
    in the front focal plane of the collimator, f_T).  Reference: Hopkins partial
    coherence; params source.aperture_x_mm, receiver.NA_object, collimator.focal_mm."""
    p = p if p is not None else load()
    return float(v(p, "source.aperture_x_mm") / (2 * v(p, "receiver.NA_object") * v(p, "collimator.focal_mm")))
