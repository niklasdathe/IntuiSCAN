"""What reading the amplified output of the sensor board (gain -4.02, params/tls2.yaml 1.3.0) changes
against the unity output that was simulated up to 1.2.0 (issue #237).

    python3 -m sim.e2e.study_gain

Renders one frame through each output and reads the results of study_mc and study_sensor; the 30 builds
of 1.2.0 are the record mc_tls2_v1.2.0_30.json.  Both campaigns draw the same electrons (same seeds), so each
build is compared with itself.  No outside reference: it only collects numbers (regression).
"""
from __future__ import annotations

import json

import numpy as np

from . import campaign as K
from . import params as P
from . import scenes as S
from .figstyle import C, OUT, TEXT2, plt, save
from .study_lens_change import errors
from .study_sensor import ADC

UNITY, AMPL = "unity output (1.2.0)", "amplified output (1.3.0)"


def load(name):
    return json.loads((OUT / f"{name}.json").read_text())


def frame(**sensor_kw):
    """One frame of a 20 mm pin on build 1."""
    b = K.standard_build(P.load(), 1, sensor_kw=sensor_kw)
    return b.render([("top", 10.0)], np.random.default_rng(1))


def main(argv=None):
    mc = {UNITY: load("mc_tls2_v1.2.0_30"), AMPL: load("mc_tls2")}
    col = {UNITY: C[1], AMPL: C[0]}
    unity = {k: v for k, v in ADC["unity output, 12 bit (745 codes)"].items() if k != "adc_bits"}
    fig, ax = plt.subplots(1, 4, figsize=(16, 3.8))
    for k, kw in ((UNITY, unity), (AMPL, {})):
        ax[0].plot(frame(**kw), lw=0.8, color=col[k], label=k)
    ax[0].set(title="one frame of a Ø20 pin, build 1", xlabel="sensor output number", ylabel="ADC counts", ylim=(0, 4095))
    for i, (k, rows) in enumerate(load("sensor_tls2")["precision_vs_exposure"].items()):
        ax[1].loglog([r["fill"] * 100 for r in rows], [r["std_um"] for r in rows], "o-", ms=3.5, lw=1.2,
                     color=(C[0], C[1], C[2])[i], label=k)
    ax[1].set(title="one resting edge, 40 frames a point", xlabel="light (% of full well)", ylabel="std of the edge X (µm)")
    for k, d in mc.items():
        e = errors(d)
        rep = [b["repeatability_um"]["A_fit"]["20_one"] for b in d["builds"]]
        ax[2].plot(e, np.arange(1, len(e) + 1) / len(e) * 100, color=col[k], lw=1.6,
                   label=f"{k}: 95 % within {np.percentile(e, 95):.2f} µm")
        print(f"[gain] {k}: p95 {np.percentile(e, 95):.3f} um, max {e[-1]:.3f} um; one frame median "
              f"{np.median(rep):.3f}, worst {max(rep):.3f} um, {sum(r <= 0.5 for r in rep)} of {len(rep)} within 0.5")
    ax[2].set(title="30 builds, temperature compensated (target 3 µm)", xlabel="|D error| (µm)", ylabel="readings below (%)",
              ylim=(0, 101), xlim=(0, None))
    for c, key, lab in ((C[0], "20_one", "Ø20, one edge"), (C[2], "4.5_two", "Ø4.5, two edges")):
        x, y = ([b["repeatability_um"]["A_fit"][key] for b in mc[k]["builds"]] for k in (UNITY, AMPL))
        ax[3].plot(x, y, "o", ms=4, color=c, label=lab)
        print(f"[gain] {lab}: change of one build {np.min(np.subtract(y, x)):+.3f} to {np.max(np.subtract(y, x)):+.3f} um, "
              f"mean {np.mean(np.subtract(y, x)):+.4f} um")
    ax[3].plot([0.15, 0.7], [0.15, 0.7], ":", color=TEXT2, lw=1)
    ax[3].axhline(0.5, color=TEXT2, ls="--", lw=0.8)
    ax[3].set(title="one frame, std of D, each build against itself", xlabel=f"{UNITY} (µm)", ylabel=f"{AMPL} (µm)")
    for a in ax:
        a.legend(fontsize=7)
    save(fig, "gain_change_tls2.png")


if __name__ == "__main__":
    main()
