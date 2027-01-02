"""Bench test T2 rehearsed (issue #13): photon-transfer captures of the simulated TCD1304,
evaluated by `intuiscan ptc`, for the range of conversion gains the datasheet leaves open.
The runtime sees raw-v1 only; the true full well is compared afterwards.  Simulation.

Reference: EMVA 1288 photon transfer; the expected values are the inputs of the sensor model.
"""
from __future__ import annotations

import json
import subprocess
from pathlib import Path

import numpy as np

from . import params as P
from . import pipeline as PL
from .figstyle import C, OUT, TEXT2, plt, save
from .sensor import TCD1304

ROOT = Path("/tmp/e2e/ptc")
FRACS = (0.05, 0.10, 0.20, 0.30, 0.45, 0.60, 0.75, 0.85, 0.90, 0.95, 1.0, 1.1, 1.3)
EXP_SAT_US = 400.0      # exposure at which the mean pixel is full
CG = (2.9, 4.0, 5.0, 7.0, 9.0, 12.0)     # uV/e, params simulation.sensor range


def write(path, sensor, frac, n, rng, kind, exposure_us):
    path.mkdir(parents=True, exist_ok=True)
    # illumination falls off by 10 % towards the field ends
    x = np.linspace(-1, 1, sensor.active_count)
    mean_e = frac * sensor.full_well_e * (1 - 0.1 * x ** 2)
    fr = np.stack([sensor.expose(mean_e, exposure_us * 1e-6, rng) for _ in range(n)])
    fr.astype("<u2").tofile(path / "frames.u16")
    (path / "meta.json").write_text(json.dumps({
        "format": "intuiscan-raw-v1", "sensor": "TCD1304DG", "pixels": sensor.elements,
        "active_first": sensor.active_first, "active_count": sensor.active_count,
        "pitch_um": sensor.pitch_um, "adc_bits": sensor.adc_bits, "polarity": sensor.polarity,
        "dark_ref_pixels": list(sensor.dark_ref), "frame_rate_hz": 125.0, "params_version": P.version(), "source": "sim",
        "kind": kind, "notes": "synthetic capture, sim/e2e/study_ptc.py"}))
    head = "frame,t_us,z_counts,theta_counts,exposure_us,led_mA,temp_head_C,temp_lens_C,flags\n"
    (path / "aux.csv").write_text(head + "".join(
        f"{i},{i * 8000},0,0,{exposure_us},{0 if kind == 'dark' else 350},22,22,0\n" for i in range(n)))


def run(cg, seed=1):
    p = P.load()
    s = TCD1304.from_params(p, cg_uV_per_e=cg, seed=seed)
    rng = np.random.default_rng(1300 + seed)
    d = ROOT / f"cg{cg:g}"
    darks, flats = [], []
    for name, f in (("dark_short", FRACS[0]), ("dark_long", FRACS[-1])):
        write(d / name, s, 0.0, 100, rng, "dark", f * EXP_SAT_US)
        darks.append(str(d / name))
    for f in FRACS:
        write(d / f"flat_{f * 100:03.0f}", s, f, 40, rng, "flat", f * EXP_SAT_US)
        flats.append(str(d / f"flat_{f * 100:03.0f}"))
    out = d / "ptc.json"
    subprocess.run([str(PL.CLI), "ptc", *flats, "--dark", ",".join(darks), "--out", str(out)], check=True)
    r = json.loads(out.read_text())
    r["true"] = {"full_well_e": s.full_well_e, "gain_dn_per_e": s.dn_per_e,
                 "read_noise_e": s.read_noise_mV * 1e3 / cg}
    return r


def main():
    res = {f"{cg:g}": run(cg) for cg in CG}
    (OUT / "ptc.json").write_text(json.dumps(res, indent=1))
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    for i, k in enumerate(("2.9", "5", "12")):
        r = res[k]
        lv = r["levels"]
        x, y = [l["signal_dn"] for l in lv], [l["variance_dn2"] for l in lv]
        ax[0].plot(x, y, "o", ms=4, color=C[i], label=f"{k} µV/e⁻ (true): full well {r['full_well_e'] / 1e3:.0f} k e⁻")
        xx = np.array([0, r["saturation_dn"]])
        ax[0].plot(xx, r["gain_dn_per_e"] * xx, "-", lw=1, color=C[i])
    ax[0].set(title="photon transfer, 13 exposures × 40 frames", xlabel="signal (counts)",
              ylabel="temporal variance − dark (counts²)")
    ax[0].legend(fontsize=7)
    t = np.array([r["true"]["full_well_e"] for r in res.values()]) / 1e3
    m = np.array([r["full_well_e"] for r in res.values()]) / 1e3
    ax[1].plot([40, 220], [40, 220], ":", color=TEXT2, label="exact")
    ax[1].plot(t, m, "o", color=C[0], label="variance peak (full_well_e, EMVA 1288)")
    ax[1].plot(t, [r["plateau_e"] / 1e3 for r in res.values()], "s", ms=4, color=C[1], label="plateau (plateau_e)")
    ax[1].axhline(100, color=TEXT2, ls="--", lw=0.8)
    ax[1].text(42, 103, "bench pass limit 100 k e⁻", fontsize=7, color=TEXT2)
    ax[1].set(title="full well: recovered against true", xlabel="true (k e⁻)", ylabel="recovered (k e⁻)")
    ax[1].legend(fontsize=7)
    save(fig, "ptc.png")
    for k, r in res.items():
        print(k, *(f"{q} {r[q] / r['true'][q] - 1:+.3f}" for q in r["true"]),
              f"plateau {r['plateau_e'] / r['true']['full_well_e'] - 1:+.3f}", r["linearity_error_pct"], r["warnings"])


if __name__ == "__main__":
    main()
