"""Issue #141 — what charge transfer loss, shutter lag and odd/even imbalance of the TCD1304DG
do to the edge position.

A steady edge is put at 24 places along the line and read by the ACTUAL Rust estimator
(`replay`, method fit), once with the plain sensor and once with each effect at its datasheet
value. The difference is the shift of the edge. A calibration takes up what is smooth along the
line and always the same, so a degree-5 polynomial is fitted at the calibration light level and
taken off everywhere; what is left at other light levels, or on the other side of a part, is
the error on the lathe. Noise is switched off (many electrons per count). Predictions only.
"""
from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path

import numpy as np

from . import params as P
from . import pipeline as PL
from . import scenes as S
from .figstyle import C, OUT, TEXT2, plt, save

TMP = Path("/tmp/e2e/transfer")
FILL_CAL = 0.75
FILLS = (0.75, 0.66, 0.56)      # the runtime finds no edge below 70 % of the light of the flat
DEG = 5
QUIET = dict(prnu_rms=0.0, dsnu_mV=0.0, read_noise_mV=0.5)
OFF = dict(tte=1.0, imbalance=0.0, lag_mV=0.0)
CASES = {
    "transfer loss 5 %, proportional": dict(tte=0.95),
    "transfer loss 8 % (worst), proportional": dict(tte=0.92),
    "transfer loss 5 %, fixed charge": dict(tte=0.95, loss_exponent=0.0),
    "transfer loss 5 %, between the two": dict(tte=0.95, loss_exponent=0.5),
    "shutter lag 10 mV, proportional": dict(lag_mV=10.0),
    "shutter lag 10 mV, fixed charge": dict(lag_mV=10.0, lag_trap=True),
    "odd/even 3 %": dict(imbalance=0.03),
}


def edge_u(p, X, side, fill, root, rng, flat=True, n=6, **kw):
    """Mean u (px) of a steady edge at each X; the flat is taken at the calibration light."""
    b = S.Build(p, seed=None, cg_uV_per_e=0.02, sensor_kw={**QUIET, **OFF, **kw}, flat_a2=0.0)
    b.exposure_us = 500.0
    b.rate_e_per_s = FILL_CAL * b.sensor.full_well_e / 500e-6
    if root.exists():
        shutil.rmtree(root)
    S.write_dark_flat(b, root, rng, n=16)
    u = []
    for i, x in enumerate(X):
        fr = [b.render([(side, x)], rng, led_scale=fill / FILL_CAL) for _ in range(n)]
        aux = [dict(frame=k, t_us=k * 8000, z_counts=0, theta_counts=0, exposure_us=500, led_mA=350,
                    temp_head_C=20, temp_lens_C=20, flags=0) for k in range(n)]
        m = S.meta_dict(b, "measure", dark_capture="../dark", **({"flat_capture": "../flat"} if flat else {}))
        S.write_capture(root / "c", fr, aux, m)
        e = PL.edges(root / "c", "fit")
        near = np.abs(e["u_px"] - b.rx.u_px(np.array([x]))[0]) < 10
        u.append(np.mean(e["u_px"][near]) if near.any() else np.nan)
    return np.array(u), b


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args(argv)
    p = P.load()
    rng = np.random.default_rng(141)
    lo, hi = P.v(p, "object.required_field_X_mm")
    X = np.linspace(lo + 0.5, hi - 0.5, 12 if a.quick else 24)
    um = P.v(p, "sensor.pitch_um") / abs(P.v(p, "receiver.magnification"))     # um on X per px
    ref = {}
    for f in FILLS:
        ref["top", f], b = edge_u(p, X, "top", f, TMP, rng)
    ref["bottom", FILL_CAL], _ = edge_u(p, X, "bottom", FILL_CAL, TMP, rng)
    sgn = np.sign(b.rx.u_px(np.array([X[1]]))[0] - b.rx.u_px(np.array([X[0]]))[0])
    t = (X - X.mean()) / np.ptp(X)
    out = {"X_mm": X, "um_per_px": um, "fills": FILLS, "cases": {}}
    for name, kw in CASES.items():
        d = {f: sgn * um * (edge_u(p, X, "top", f, TMP, rng, **kw)[0] - ref["top", f]) for f in FILLS}
        bot = sgn * um * (edge_u(p, X, "bottom", FILL_CAL, TMP, rng, **kw)[0] - ref["bottom", FILL_CAL])
        cal = np.polyval(np.polyfit(t, d[FILL_CAL], DEG), t)
        r = {"shift_um": d[FILL_CAL], "shift_max_um": float(np.abs(d[FILL_CAL]).max()),
             "left_um": {f"{f:.2f}": d[f] - cal for f in FILLS},
             "left_max_um": {f"{f:.2f}": float(np.abs(d[f] - cal).max()) for f in FILLS},
             "other_side_um": bot - d[FILL_CAL],
             "other_side_max_um": float(np.abs(bot - d[FILL_CAL]).max())}
        out["cases"][name] = r
        print(f"{name:42s} shift {r['shift_max_um']:.2f} um on X; left after calibration "
              + ", ".join(f"{100 * float(k):.0f} %: {v:.3f}" for k, v in r["left_max_um"].items())
              + f"; other edge side {r['other_side_max_um']:.2f}", flush=True)
    nf0 = edge_u(p, X, "top", FILL_CAL, TMP, rng, flat=False)[0]
    nf = um * (edge_u(p, X, "top", FILL_CAL, TMP, rng, flat=False, imbalance=0.03)[0] - nf0)
    out["odd_even_without_flat_max_um"] = float(np.nanmax(np.abs(nf)))
    print("odd/even 3 % without a flat:", out["odd_even_without_flat_max_um"])
    (OUT / "transfer.json").write_text(json.dumps(out, indent=1, default=lambda v: np.asarray(v).tolist()))
    figure(out)


def figure(o):
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.1), width_ratios=[1, 1.15])
    X = o["X_mm"]
    pick = ["transfer loss 8 % (worst), proportional", "transfer loss 5 %, proportional",
            "transfer loss 5 %, fixed charge", "shutter lag 10 mV, fixed charge", "odd/even 3 %"]
    for i, k in enumerate(pick):
        ax[0].plot(X, 2 * np.asarray(o["cases"][k]["shift_um"]), "o-", ms=3, color=C[i % len(C)], label=k)
    ax[0].set(title="before calibration: shift of the edge along the line", xlabel="edge position X (mm)",
              ylabel="shift of D = 2·X (µm)")
    ax[0].set_ylim(top=ax[0].get_ylim()[1] * 1.0 + 0.45 * np.ptp(ax[0].get_ylim()))
    ax[0].legend(fontsize=7, loc="upper left")
    names = list(o["cases"])[::-1]
    y = np.arange(len(names))
    for i, f in enumerate(("0.75", "0.66", "0.56")):
        ax[1].barh(y + 0.27 * (1 - i), [2 * o["cases"][k]["left_max_um"][f] for k in names], 0.26, color=C[i],
                   label=f"{100 * float(f):.0f} % of full well" + (" (as calibrated)" if i == 0 else ""))
    ax[1].axvline(3, color=TEXT2, ls="--", lw=0.8)
    ax[1].text(2.97, len(names) - 0.6, "target 3 µm", fontsize=7, color=TEXT2, ha="right")
    ax[1].set_yticks(y, names, fontsize=7)
    ax[1].set(title="after calibration at 75 %: largest error on D", xlabel="|D error| (µm)")
    ax[1].legend(fontsize=7, loc="lower right")
    save(fig, "sensor_transfer.png")


if __name__ == "__main__":
    main()
