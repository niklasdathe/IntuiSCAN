"""TLS-2e with cheaper receiver lenses: what do they do to accuracy, field and light?

python -m sim.optics.studies.cheap_lenses [--n 240] [--jobs 4]

Options asked for (docs/optics/cheap-lenses.md): L1 as two double-convex D75 f200 lenses (the
collimator part), L1 as one of those plus the plano-convex f150 of today, L2 as one lens, and
L2 as two double-convex D40 lenses.  The L2 pair gap follows from the L1 pair so that the
magnification stays at today's -0.496 (EFL2 = 0.496 EFL1), and the stop scales with EFL1, so
every option sees the same numerical aperture and the same radiance at the sensor.

Every number is a prediction of the ray-trace model.  References (Rule 1): afocal relay
m = -f2/f1 and the pair formula (Hecht, Optics, 5th ed., sec. 6.1-6.2), Rayleigh's quarter-wave
limit for defocus (Born & Wolf, Principles of Optics, 7th ed., sec. 9.3), Fresnel reflection at
normal incidence ((n-1)/(n+1))^2 (Hecht sec. 4.6); checked in sim/optics/tests/test_cheap_lenses.py.

The Monte Carlo judges where the edge lands, not how sharp it is: a blurred option can look
good there, so the defocus column is a second, separate test.  Centration error (wedge) is
drawn for the first L1 lens and both L2 lenses, as in receiver.TOLERANCE_SETS["cheap_k9"].
"""
from __future__ import annotations

import argparse
from multiprocessing import Pool

import numpy as np

from .common import C, plt, save_json, savefig
from .. import designs as dz
from . import compact as cp
from . import short_path as sp

RAYLEIGH_WAVES = 0.25
M_TARGET = 0.496                       # today's |m|: the 29.2 mm sensor row over the field

# (shape, focal length, centre thickness); shapes see designs.lens_surfaces kind "train"
BCX200 = ("bcx", 200.0, 8.5)           # eBay 173875481691, the collimator part
PCX200 = ("cx", 200.0, 8.74)
PCX150 = ("cx", 150.0, 12.7)
L2_TODAY = [("px", 80.0, 7.0), ("cx", 80.0, 7.0)]
L2_BCX = [("bcx", 80.0, 6.5)] * 2      # CT 6.5 [assumed]: sag 2 x 2.4 at r 20 leaves ET 1.6
L2_ONE_PCX = [("px", 50.0, 12.0)]      # CT 12 [assumed]: R 25.8, sag 9.5 at r 20
L2_ONE_BCX = [("bcx", 50.0, 10.0)]     # CT 10 [assumed]: R 51.7, sag 2 x 4.0 at r 20

OPTIONS = {
    # name: (L1 elements, L1 gap, L2 elements)
    "0 today": ([PCX200, PCX150], 14.0, L2_TODAY),
    "1 L1 2 x double-convex f200": ([BCX200, BCX200], 8.0, L2_TODAY),
    "2 L1 double-convex f200 + plano f150": ([BCX200, PCX150], 14.0, L2_TODAY),
    "3a L2 one plano-convex f50": ([PCX200, PCX150], 14.0, L2_ONE_PCX),
    "3b L2 one double-convex f50": ([PCX200, PCX150], 14.0, L2_ONE_BCX),
    "3c L2 2 x double-convex f80": ([PCX200, PCX150], 14.0, L2_BCX),
    "1+3c": ([BCX200, BCX200], 8.0, L2_BCX),
    "2+3c": ([BCX200, PCX150], 20.0, L2_BCX),
}
TODAY = "0 today"
# The listing gives CT 8.5 and ET 2.5: a sag of 3.0 mm per face at r 37.5 is R = 236 mm, so
# f = 228 mm, not 200.  Either the edge or the focal length is off; option 2 is run with both.
CHECK = {"2, if the double-convex lens is really f228": ([("bcx", 228.0, 8.5), PCX150], 14.0, L2_TODAY)}


def efl(elements, gap):
    s = dict(kind="train", elements=elements, gaps=[gap], CA=72.0, f=1.0, tc=1.0, material="N-BK7")
    return dz.paraxial_of(dz.lens_surfaces(s), 0.65)[0]


def option_cfg(opt):
    """Receiver of one option; returns (cfg, L2 gap)."""
    l1, gap1, l2 = opt
    e1 = efl(l1, gap1)
    gap2 = 0.0
    if len(l2) == 2:
        g = np.arange(1.0, 50.0, 1.0)
        gap2 = float(g[np.argmin([abs(efl(l2, x) - M_TARGET * e1) for x in g])])
    # `f` only sizes the stop (0.60 mm at today's EFL1) and scales the L2 shift
    e1_today, e2_today = efl(*OPTIONS[TODAY][:2]), efl(L2_TODAY, 18.0)
    spec = dict(L1=("train", 100.0 * e1 / e1_today, 72.0, 8.5), L1_extra=dict(elements=l1, gaps=[gap1]),
                L2=("train", 40.0 * efl(l2, gap2) / e2_today, 36.0, 7.0),
                L2_extra=dict(elements=l2, gaps=[gap2]), Xa=23.5)
    return cp.make_cfg(spec), gap2


def surfaces_transmission(n_elements, n=1.5143):
    """Uncoated lens faces only, normal incidence; n of N-BK7 at 650 nm."""
    return (1 - ((n - 1) / (n + 1)) ** 2) ** (2 * n_elements)


def _job(a):
    name, opt, seed0, n = a
    c, gap2 = option_cfg(opt)
    if n:
        return name, cp.mc(c, cp.CAL_SETS[sp.CAL_B], n, seed0=seed0)
    m = cp.nominal_metrics(c)
    tx = cp.transmitter_metrics(c, "bcx_pair", 100.0, 8.5)
    y = sp.surfaces(c)
    n_el = len(opt[0]) + len(opt[2])
    l1_end = max(v for k, v in y.items() if k.startswith("L1"))
    return name, dict(
        L1=opt[0], L1_gap_mm=opt[1], L2=opt[2], L2_gap_mm=gap2, vertices_y_mm=y,
        rx_arm_after_fold_mm=y["sensor"] - (l1_end + 14.6), lens_transmission=surfaces_transmission(n_el),
        slit_needed_mm=[tx["slit_needed_x_mm"], tx["slit_needed_z_mm"]], beam_mismatch_mrad=tx["mismatch_mrad"],
        **{k: m[k] for k in ("field_mm", "max_defocus_waves", "max_chief_mrad", "m_axis",
                             "distortion_pct", "object_to_sensor_mm", "efl1", "efl2", "stop_mm")})


def summarise(dD, field_ok, n):
    return dict(n=n, dD_max_p50_um=float(np.percentile(dD, 50)), dD_max_p95_um=float(np.percentile(dD, 95)),
                dD_max_worst_um=float(np.max(dD)), pass_3um=float(np.mean(dD <= 3.0)), field_ok=field_ok)


def verdict(r, ref):
    """Sharp enough (Rayleigh) and p95 within 10 % of today's (limit chosen here, no standard)?"""
    y = r["vertices_y_mm"]
    if y["sensor"] <= max(v for k, v in y.items() if k.startswith("L2")):
        return "no usable focus"       # the best compromise focus falls inside the lens
    if r["max_defocus_waves"] > RAYLEIGH_WAVES:
        return "blurred"
    if r["mc"]["dD_max_p95_um"] > 1.1 * ref["mc"]["dD_max_p95_um"]:
        return "less accurate"
    return "holds up"


def fig(res, dD):
    f, (a, b) = plt.subplots(1, 2, figsize=(11, 5.2), gridspec_kw=dict(width_ratios=[1.75, 1]))
    names = list(res)
    col = {"holds up": C["green"], "less accurate": C["orange"], "blurred": C["red"], "no usable focus": C["red"]}
    for i, k in enumerate(names):
        y0, r = -i * 100, res[k]
        y = r["vertices_y_mm"]
        a.plot([0, y["sensor"]], [y0, y0], color="#bbb", lw=0.8, zorder=0)
        for tag, els, h in (("L1", r["L1"], 37.5), ("L2", r["L2"], 20.0)):
            for j, (shape, fe, _) in enumerate(els):
                R = (2 if shape == "bcx" else 1) * fe * 0.5168
                t = np.linspace(-h, h, 31)
                s = R - np.sqrt(R ** 2 - t ** 2)
                v1, v2 = y[f"{tag}.{2 * j + 1}"], y[f"{tag}.{2 * j + 2}"]
                left, right = v1 + (s if shape != "px" else 0 * s), v2 - (s if shape != "cx" else 0 * s)
                a.fill(np.r_[left, right[::-1]], y0 + np.r_[t, t[::-1]], lw=0.6, ec="k",
                       fc=C["sky"] if shape != "bcx" else C["blue"])
        a.plot([y["stop"]] * 2, [y0 - 9, y0 + 9], color=C["red"], lw=2)
        a.plot([y["sensor"]] * 2, [y0 - 15, y0 + 15], color=C["green"], lw=3)
        a.text(-5, y0, f"{k}\nblur {r['max_defocus_waves']:.2f} waves, {r['object_to_sensor_mm']:.0f} mm long",
               fontsize=7, ha="right", va="center")
        note = f"{r['verdict']}\nfield in {100 * r['mc']['field_ok']:.0f} %"
        if r["verdict"] in ("blurred", "no usable focus"):
            p50 = r["mc"]["dD_max_p50_um"]
            b.text(0.1, y0, f"rejected, median error {p50:.1f} um", fontsize=7, va="center", color=C["red"])
            b.text(3.05, y0, r["verdict"], fontsize=7, va="center")
            continue
        bp = b.boxplot([dD[k]], positions=[y0], widths=45, orientation="horizontal", whis=(5, 95), showfliers=False,
                       patch_artist=True, medianprops=dict(color="k"))
        bp["boxes"][0].set_facecolor(col[r["verdict"]])
        b.text(3.05, y0, note, fontsize=7, va="center")
    a.set_xlim(-190, 320)
    a.set_xlabel("mm from the spindle axis along the light path")
    a.set_title("Receiver to scale: plano-convex light, double-convex dark, sensor green", fontsize=9)
    b.text(3.05, 48, "field = builds that see\n-4 ... 51 mm", fontsize=6, va="center", color=C["grey"])
    ylim = (-(len(names) - 1) * 100 - 55, 75)
    a.set_ylim(*ylim)
    b.set_ylim(*ylim)
    a.set_xticks([0, 100, 200, 300])
    for x in (a, b):
        x.set_yticks([])
    b.set_xlim(0, 4.1)
    b.set_xticks([0, 1, 2, 3])
    b.axvline(res[TODAY]["mc"]["dD_max_p95_um"], color=C["grey"], ls="--", lw=1)
    b.set_xlabel("worst diameter error after calibration (um)\nwhiskers p5-p95, dashed: p95 today")
    b.set_title("Simulated toleranced builds", fontsize=9)
    f.tight_layout()
    return savefig(f, "cheap_lenses.png")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=240)
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args(argv)
    todo = {**OPTIONS, **CHECK}
    step = 60
    jobs = [(k, o, 0, 0) for k, o in todo.items()]
    jobs += [(k, o, s, min(step, a.n - s)) for k, o in todo.items() for s in range(0, a.n, step)]
    with Pool(a.jobs) as p:
        done = p.map(_job, jobs, chunksize=1)
    res = {k: r for k, r in done if "field_mm" in r}
    dD = {}
    for k in res:
        parts = [r for q, r in done if q == k and "dD_max_um" in r]
        dD[k] = np.concatenate([r["dD_max_um"] for r in parts])
        ok = sum(r["field_ok"] * r["n"] for r in parts) / a.n
        res[k]["mc"] = summarise(dD[k], ok, a.n)
    for k, r in res.items():
        r["verdict"] = verdict(r, res[TODAY])
        print(f"{k:45s} p50 {r['mc']['dD_max_p50_um']:.2f} p95 {r['mc']['dD_max_p95_um']:.2f} max "
              f"{r['mc']['dD_max_worst_um']:.2f} field ok {r['mc']['field_ok']:.2f} {r['field_mm']} "
              f"blur {r['max_defocus_waves']:.2f} chief {r['max_chief_mrad']:.1f} len {r['object_to_sensor_mm']:.1f} "
              f"arm {r['rx_arm_after_fold_mm']:.1f} slit {r['slit_needed_mm'][0]:.2f}x{r['slit_needed_mm'][1]:.2f} "
              f"T {r['lens_transmission']:.3f} g2 {r['L2_gap_mm']:.0f}  {r['verdict']}")
    fig(res, dD)
    save_json(dict(calibration=sp.CAL_B, label="prediction", options=res), "cheap_lenses.json")
    return res


if __name__ == "__main__":
    main()
