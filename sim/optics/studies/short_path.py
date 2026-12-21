"""TLS-2: can the receiver path (object -> sensor 303 mm) be shorter at the same cost?

python -m sim.optics.studies.short_path [--n 60]

Why the path is this long (closed form, thin lenses): a bi-telecentric relay is
object -f1- L1 -f1- stop -f2- L2 -f2- sensor, so its length is about 2 (f1 + f2) =
2 f1 (1 + |m|).  |m| is fixed by the sensor (TCD1304, 29.2 mm active) over the field
(-4 ... 51 mm plus margin): |m| ~ 0.48.  So the only lever is f1, and f1 has two floors:
the L1 front focal distance must keep L1 outside a D100 part (window back face at
path Y 64), and a shorter f1 bends the chief rays more (pupil aberration), which costs
calibrated accuracy through the depth term (1 mrad = 1 um per mm of part depth).

Traced candidates (all commodity D75 / D40 plano-convex singlets, same TCD1304, NA 0.003):
  2d  (current) L1 = 2 x f200, L2 = 2 x f80 (gap 30)
  2e  L1 = f200 + f150 (gap 14), L2 = 2 x f80 (gap 18)
  2f  L1 = 2 x f150 (gap 20), L2 = 2 x f80 (gap 2)
  2g  L1 = 2 x f100 -> rejected on geometry (L1 vertex inside the part radius)
plus cylinder lenses (one-axis power) via the closed-form Z slice of strip_fold.py, and
an extra fold (shorter module, same path).

Every number is a prediction of the ray-trace model.  References used (Rule 1): afocal
relay m = -f2/f1 and the Gullstrand pair formula (Hecht, Optics, 5th ed., sec. 6.2), checked
in tests/test_short_path.py; lens data Edmund #45-369 (D75 EFL 150, CT 12.7 assumed from
the TLS-1 BOM) and #45-371 (D75 EFL 200, CT 8.74).
"""
from __future__ import annotations

import argparse

import numpy as np

from .common import plt, savefig, save_json, C
from .. import designs as dz
from . import compact as cp
from .strip_fold import cylinder_slice

L2_F80 = ("pcx_pair", 40.0, 36.0, 7.0)         # 2 x D40 f80 K9 PCX (eBay 389269425000)
WINDOW_BACK_Y = 64.0                           # cad_params tls2: window glass 62..64
CAL_B = "B: 1 certified pin D10 + 50 mm block (EUR 119)"

CANDIDATES = {
    "2d (current): L1 2 x f200, L2 2 x f80 gap 30": cp.CANDIDATES[cp.CHOSEN],
    # unequal L1 pair: f200 first (toward the object), then f150; the reverse order traced at
    # 2.1-2.4 % distortion and 4.6-10.7 mrad chief angle and is not used
    "2e: L1 f200 + f150 gap 14, L2 2 x f80 gap 18": dict(
        L1=("pcx_pair", 100.0, 72.0, 8.74), L1_extra=dict(f_ratio_b=0.75, tc_b=12.7),
        L2=L2_F80, Xa=23.5, gap1=14.0, gap2=18.0),
    # gap1 20: a 30 mm gap would put the L1 vertex at 64.4, on the window
    "2f: L1 2 x f150 gap 20, L2 2 x f80 gap 2": dict(
        L1=("pcx_pair", 75.0, 72.0, 12.7), L2=L2_F80, Xa=23.5, gap1=20.0, gap2=2.0),
}
PROPOSED = "2e: L1 f200 + f150 gap 14, L2 2 x f80 gap 18"
# 2 x D75 f100: R = 51.7 mm, sag 16 mm at r 37.5 -> CT 18 mm [calculated]
REJECTED_F100 = dict(L1=("pcx_pair", 50.0, 72.0, 18.0), L2=L2_F80, Xa=23.5, gap1=8.0, gap2=2.0)

# lens prices per element, delivered DE incl. VAT (docs/bom/tls2_bom.csv; Edmund EUR net +19 %)
PRICES = {
    "K9 D75 f200 PCX (eBay, estimate)": 30.0,
    "K9 D75 f150 PCX (eBay, estimate)": 30.0,   # same listing family; not read [uncertain]
    "Edmund #45-371 D75 f200": 86.50 * 1.19,
    "Edmund #45-369 D75 f150": 86.50 * 1.19,    # bom.csv A12, page read 2026-12-20
    "K9 D40 f80 PCX (eBay 389269425000)": 25.95,
}


def surfaces(c):
    S = dz.TracedReceiver(None, cfg=c)
    return {s.name: float(s.origin[1]) for s in S.sys.surfaces}


def module_metrics(c, tx):
    """Receiver module length along the path after the 45 deg fold, fold placed 14.6 mm
    behind the L1 rear vertex as in the v2.1 CAD (fold_rx 136 for an L1 end at 121.4)."""
    y = surfaces(c)
    l1_front = y["L1.1"]
    l1_end = max(v for k, v in y.items() if k.startswith("L1"))
    fold = l1_end + 14.6
    return dict(L1_vertex_y=l1_front, L1_clearance_to_window_mm=l1_front - WINDOW_BACK_Y,
                L1_end_y=l1_end, fold_rx_y=fold, rx_arm_after_fold_mm=y["sensor"] - fold,
                stop_y=y["stop"], L2_y=[y["L2.1"], y["L2.4"]], sensor_y=y["sensor"],
                source_y=-tx["source_to_object_mm"],
                unfolded_source_to_sensor_mm=y["sensor"] + tx["source_to_object_mm"])


def fig_trains(cfgs, res):
    fig, ax = plt.subplots(figsize=(9.0, 4.6))
    for i, (name, c) in enumerate(cfgs.items()):
        y0 = -i * 95
        y = surfaces(c)
        ax.plot([0, y["sensor"]], [y0, y0], color="#bbb", lw=0.8, zorder=0)
        for k, v in y.items():
            if k.startswith("L1"):
                ax.plot([v, v], [y0 - 37.5, y0 + 37.5], color=C["blue"], lw=1.6)
            elif k.startswith("L2"):
                ax.plot([v, v], [y0 - 20, y0 + 20], color=C["blue"], lw=1.6)
            elif k == "stop":
                ax.plot([v, v], [y0 - 6, y0 + 6], color=C["red"], lw=2)
            elif k == "sensor":
                ax.plot([v, v], [y0 - 15, y0 + 15], color=C["green"], lw=3)
            elif k.startswith("window"):
                ax.plot([v, v], [y0 - 38, y0 + 38], color=C["sky"], lw=1)
        ax.add_patch(plt.Circle((0, y0), 50, fill=False, color=C["grey"], ls="--", lw=0.8))
        r = res[name]
        ax.text(60, y0 + 40, f"{name}\nobject -> sensor {r['object_to_sensor_mm']:.0f} mm, "
                f"chief {r['max_chief_mrad']:.1f} mrad, distortion {r['distortion_pct']:.2f} %",
                fontsize=7, va="bottom", bbox=dict(fc="white", ec="none", alpha=0.85, pad=1))
    ax.set_aspect("equal")
    ax.set_xlim(-60, 320)
    ax.set_xlabel("Y along the unfolded receiver path (mm); dashed circle = D100 part, light blue = window")
    ax.set_yticks([])
    ax.set_title("Receiver trains to scale: lenses (blue), stop (red), sensor (green)")
    return savefig(fig, "short_path_trains.png")


def fig_mc(mcres):
    fig, ax = plt.subplots(figsize=(7.5, 2.6))
    names = list(mcres)
    ax.boxplot([np.array(mcres[k]["dD_max_um"]) for k in names], vert=False, whis=(5, 95))
    ax.set_yticks(range(1, len(names) + 1), [k.split(":")[0] for k in names])
    ax.axvline(1.0, color=C["red"], lw=1, ls="--")
    ax.set_xlabel("worst diameter error over -4 ... 51 mm after calibration set B (um), 60 cheap-K9 builds")
    ax.set_title("Calibrated accuracy vs path length (whiskers p5-p95)")
    fig.tight_layout()
    return savefig(fig, "short_path_mc.png")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=60)
    a = ap.parse_args(argv)
    out = dict(candidates={}, module={}, calibration_set_B={}, cylinder={}, prices_eur=PRICES)
    cfgs = {}
    for name, spec in CANDIDATES.items():
        c = cp.make_cfg(spec)
        cfgs[name] = c
        m = cp.nominal_metrics(c)
        out["candidates"][name] = m
        tx = cp.transmitter_metrics(c, "bcx_pair", 100.0, 8.5)
        out["module"][name] = dict(module_metrics(c, tx), tx_mismatch_mrad=tx["mismatch_mrad"])
        # cylinder lenses with the same focal lengths: Z slice of one pixel (no Z power)
        out["cylinder"][name] = dict(stop_slit_0p6_mm=cylinder_slice(c, 0.6)[0],
                                     stop_slit_0p1_mm=cylinder_slice(c, 0.1)[0])
        print(name, {k: m[k] for k in ("field_mm", "object_to_sensor_mm", "max_chief_mrad", "distortion_pct")},
              out["module"][name]["rx_arm_after_fold_mm"], flush=True)
    rej = cp.make_cfg(REJECTED_F100)
    out["rejected_2x_f100"] = dict(L1_vertex_y=surfaces(rej)["L1.1"], part_radius_mm=50.0,
                                   window_back_y=WINDOW_BACK_Y, metrics=cp.nominal_metrics(rej))
    fig_trains(cfgs, out["candidates"])
    for name, c in cfgs.items():
        out["calibration_set_B"][name] = cp.mc(c, cp.CAL_SETS[CAL_B], a.n)
        r = out["calibration_set_B"][name]
        print(name, {k: v for k, v in r.items() if k != "dD_max_um"}, flush=True)
    fig_mc(out["calibration_set_B"])
    save_json(out, "short_path.json")
    return out


if __name__ == "__main__":
    main()
