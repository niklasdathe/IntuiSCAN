"""What too much light does to an edge: the pixels fill up, the converter does not (issue #237).

    python3 -m sim.e2e.study_overexposed

One Ø20 pin at rest on build 1, flat and dark taken at the normal light (75 % of full well).
No outside reference: it shows what the runtime reports (regression).
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from . import campaign as K
from . import params as P
from . import pipeline as PL
from . import scenes as S
from .figstyle import C, OUT, TAG, TEXT2, plt, save

ROOT = Path("/tmp/e2e/overexposed")
LIGHT = (0.75, 0.90, 0.95, 1.0, 1.03, 1.06, 1.12, 1.2, 1.35, 1.5)      # of full well, brightest pixel
SATURATED, SPECK = 1, 64                                      # edges-v1 flags, bits 0 and 6


def main(argv=None):
    b = K.standard_build(P.load(), 1)
    rng = np.random.default_rng(4)
    S.write_dark_flat(b, ROOT, rng, n=32)
    m = S.Machine(seed=0, rpm=0, runout_sync_um=0, runout_async_um=0, vib_um=0, headstock_drift_um=0,
                  straight_um_per_300=0)
    um_per_px = P.v(b.params, "sensor.pitch_um") / abs(P.v(b.params, "receiver.magnification"))
    rows = []
    for k in LIGHT:
        frames, _, _ = S.capture(b, m, S.Part("pin", D=20.0), S.Shot(n=24, led_scale=k / 0.75), ROOT / f"k{k}", rng)
        e = PL.edges(ROOT / f"k{k}", "fit")
        rows.append(dict(light=k, brightest_counts=int(frames.max()), u_px=float(e["u_px"].mean()),
                         flagged_saturated=int(((e["flags"] & SATURATED) != 0).sum()),
                         flagged_speck=int(((e["flags"] & SPECK) != 0).sum()), edges=len(e["u_px"])))
        rows[-1]["shift_D_um"] = 2 * um_per_px * (rows[-1]["u_px"] - rows[0]["u_px"])
        print(rows[-1], flush=True)
    (OUT / f"overexposed{TAG}.json").write_text(json.dumps(rows, indent=1) + "\n")
    x = [100 * r["light"] for r in rows]
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.5))
    ax[0].plot(x, [r["shift_D_um"] for r in rows], "-", color=C[0], lw=1.2)
    for f, c, lab in ((False, C[0], "no flag"), (True, C[1], "flagged as dirt (bit 6), never as saturated (bit 0)")):
        s = [r for r in rows if (r["flagged_speck"] > 0) == f]
        ax[0].plot([100 * r["light"] for r in s], [r["shift_D_um"] for r in s], "o", color=c, label=lab)
    ax[0].set(title="Ø20 pin, error of D from too much light", xlabel="light, brightest pixel (% of full well)",
              ylabel="shift of D (µm)")
    ax[1].plot(x, [r["brightest_counts"] for r in rows], "o-", color=C[0], label="brightest pixel of the capture")
    ax[1].axhline(4095, color=TEXT2, ls="--", lw=1, label="4095: where the runtime looks for saturation")
    ax[1].set(title="the pixel is full before the converter", xlabel="light, brightest pixel (% of full well)",
              ylabel="ADC counts", ylim=(2500, 4300))
    for a in ax:
        a.legend(fontsize=7)
    save(fig, f"overexposed{TAG}.png")


if __name__ == "__main__":
    main()
