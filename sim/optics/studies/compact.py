"""Compact, low-cost TLS-2 study: shorter bi-telecentric layouts with commodity lenses
that still cover the full D100 chuck (radius field -4 ... 51 mm).

python -m sim.optics.studies.compact [--n 60]

Compares the TLS-1 baseline (L1 = one D75 f150 PCX) with layouts whose L1 is a PAIR of
D75 f200 lenses (EFL ~100) and whose L2 is a pair of D40 f100 lenses (EFL ~50), m = -0.5.
Every number is a prediction of the ray-trace model (sim/optics/raytrace.py).

References used for checking (Rule 1):
- paraxial bi-telecentric magnification m = -f2/f1 (closed form; Hecht, Optics, 5th ed.,
  sec. 6.2); the traced axial magnification must agree to < 1 %;
- pair focal length 1/f = 1/f_a + 1/f_b - d/(f_a f_b) (thick-lens combination, Hecht
  sec. 6.1) for the EFL of two D75 f200 lenses;
- lens data: Edmund #45-371 D75 EFL 200 N-BK7 (CT 8.74 mm, ET 1.70, EFL +-1 %, page read
  2026-12-21); eBay "D75 double convex f200" (CT 8.5, ET 2.5, page read 2026-12-21).
"""
from __future__ import annotations

import argparse
import copy

import numpy as np

from .common import plt, savefig, save_json, C
from .. import designs as dz
from .. import transmitter as txm
from .. import mc_builds as mcb
from ..receiver import load_params, sample_perturbation, TOLERANCE_SETS

REQUIRED_FIELD = (-4.0, 51.0)      # D <= 8 mm with both edges; D100 chuck edge + 1 mm runout [owner spec]

CANDIDATES = {
    # name: L1 (kind, f, CA, tc), L2 (kind, f, CA, tc), X_axis
    "TLS-1 (baseline)": dict(L1=("pcx", 150.0, 72.0, 12.7), L2=("pcx_pair", 75.0, 46.0, 5.0), Xa=23.5),
    # gap1: air gap of the L1 pair; 8 mm raises the pair EFL to ~104 (m -0.48) so the field
    # covers -4 ... 51 in every +-5 % focal-length build (1 mm gap: 92 %)
    "TLS-2a: L1 = 2 x PCX D75 f200": dict(L1=("pcx_pair", 100.0, 72.0, 8.74), L2=("pcx_pair", 50.0, 36.0, 4.0), Xa=23.5, gap1=8.0),
    # 2d = 2a with the listed D40 F80 K9 PCX (eBay 389269425000) for L2: two f80 with a 30 mm
    # gap give EFL ~49; the gap also trims the magnification (issue #23). CT 7.0 [assumed]:
    # R = 41.3 mm has a 5.16 mm sag at r 20, so CT 5 would give a negative edge (ET 1.8 at CT 7)
    "TLS-2d: 2a with L2 = 2 x PCX D40 f80, gap 30": dict(L1=("pcx_pair", 100.0, 72.0, 8.74), L2=("pcx_pair", 40.0, 36.0, 7.0), Xa=23.5, gap1=8.0, gap2=30.0),
    "TLS-2b: L1 = 2 x biconvex D75 f200": dict(L1=("bcx_pair", 100.0, 72.0, 8.5), L2=("bcx_pair", 50.0, 36.0, 4.0), Xa=23.5, gap1=8.0),
    "TLS-2c: L1 = 2 x PCX D75 f250 (EFL 125)": dict(L1=("pcx_pair", 125.0, 72.0, 7.5), L2=("pcx_pair", 62.5, 36.0, 4.0), Xa=23.5),
}
CHOSEN = "TLS-2d: 2a with L2 = 2 x PCX D40 f80, gap 30"

# Calibration reference sets for the Monte Carlo (length mm, certificate sigma um, positions).
CAL_SETS = {
    # TLS-1 BOM: DIN 2269 class-1 pins D5/D10/D16 + 50 mm ISO 3650 block, all DAkkS-certified
    "A: 3 certified pins + 50 mm block (TLS-1 set, EUR 430)": [(5.0, 0.25, 20), (10.0, 0.25, 20), (16.0, 0.25, 20), (50.0, 0.15, 6)],
    # cost-down: one certified pin + one certified block
    "B: 1 certified pin D10 + 50 mm block (EUR 119)": [(10.0, 0.25, 20), (50.0, 0.15, 10)],
    # G10 balls from a lot whose ball gauge is stated (ISO 3290-1 gauge interval 1 um ->
    # sigma 0.29 um, unverified), plus the same 50 mm block
    "C: 3 gauge-marked G10 balls + 50 mm block (price not checked)": [(6.35, 0.29, 20), (12.7, 0.29, 20), (25.4, 0.29, 20), (50.0, 0.15, 10)],
    # same pin + block without certificates: DIN 2269 class-1 / ISO 3650 grade-1 tolerance
    # taken as uniform +-1 um / +-0.4 um -> sigma 0.58 / 0.23 um (tolerances unverified)
    "E: uncertified pin D10 + 50 mm block (EUR 95)": [(10.0, 0.58, 20), (50.0, 0.23, 10)],
    # no certified long reference: balls only up to 25.4 mm
    "D: 3 G10 balls, no block (price not checked)": [(6.35, 0.29, 20), (12.7, 0.29, 20), (25.4, 0.29, 20)],
}


def make_cfg(spec, struct="aluminium_6060", mount="PETG", mount_ref=40.0):
    c = dz._cfg_from_params(load_params("tls1"), "bitelecentric")
    k1, f1, ca1, t1 = spec["L1"]
    k2, f2, ca2, t2 = spec["L2"]
    c["X_axis"] = spec["Xa"]
    c["L1"].update(kind=k1, f=f1, CA=ca1, D=ca1 + 3, tc=t1, orient="convex_object", pair_gap=spec.get("gap1", 1.0))
    c["L2"].update(kind=k2, f=f2, CA=ca2, D=ca2 + 4, tc=t2,
                   orient="facing" if k2 == "pcx_pair" else "convex_object", pair_gap=spec.get("gap2", 1.0))
    c["L1"].update(spec.get("L1_extra", {}))      # e.g. unequal pair: f_ratio_b, tc_b
    c["L2"].update(spec.get("L2_extra", {}))
    c["L2"]["shift"] = -6.0 * f2 / 75.0
    c["stop_x"] = c["stop_z"] = 2 * c["NA"] * f1
    c["thermal"] = {"struct": struct, "mount": mount, "mount_ref_mm": mount_ref}
    if not (k1 == "pcx" and f1 == 150.0):
        # object at the L1 front focal plane (scale insensitive to L1-L2 spacing, design.md sec. 6)
        c["L1"]["y"] = dz.ffl_of(dz.lens_surfaces(c["L1"], 20.0, None, "L1"), c["lam_um"])
        c["stop"]["shift"] = None
        c["sensor"]["shift"] = None
        st, sh = dz.compute_nominal(c, n=15)
        c["stop"]["shift"], c["sensor"]["shift"] = st, sh
    return c


def nominal_metrics(c):
    S = dz.TracedReceiver(None, cfg=c)
    X = np.arange(-8.0, 56.01, 0.25)
    o = S.map(X, 0 * X, transmission=True)
    ok = np.isfinite(o["u_mm"]) & (np.abs(o["u_mm"]) <= S.npx * S.pitch / 2) & (o["transmission"] > 0.9)
    W = np.maximum(np.abs(o["defocus_waves"]), np.abs(o["defocus_sag_waves"]))[ok]
    m = o["magnification"][ok]
    m0 = float(np.interp(c["X_axis"], X, o["magnification"]))
    ua = float(np.interp(c["X_axis"], X, o["u_mm"]))
    h = X - c["X_axis"]
    lin = -m0 * h
    with np.errstate(divide="ignore", invalid="ignore"):
        dist = np.where(np.abs(h) > 1, (o["u_mm"] - ua - lin) / lin * 100, 0.0)
    surf = S.sys.surfaces
    length = float(surf[-1].origin[1])
    # thermal: uniform +1 K, object-space shift of the reading at X = 0 (centreline) and scale
    St = S.perturb_thermal(1.0)
    Xt = np.array([0.0, 50.0])
    u0 = S.map(Xt, 0 * Xt, transmission=False)["u_mm"]
    u1 = St.map(Xt, 0 * Xt, transmission=False)["u_mm"]
    slope = np.gradient(S.map(X, 0 * X, transmission=False)["u_mm"], X)
    s0 = float(np.interp(0.0, X, slope))
    dX = (u1 - u0) / s0
    return dict(field_mm=[float(X[ok].min()), float(X[ok].max())], max_defocus_waves=float(W.max()),
                max_chief_mrad=float(np.max(np.abs(o["chief_angle_rad"][ok])) * 1e3),
                m_axis=m0, m_range=[float(m.min()), float(m.max())],
                distortion_pct=float(np.nanmax(np.abs(dist[ok]))),
                object_to_sensor_mm=length, efl1=S.b["info"]["efl1"], efl2=S.b["info"]["efl2"],
                stop_mm=c["stop_x"],
                thermal_datum_um_per_K=float(dX[0] * 1e3 * 2),         # on the diameter, D = 2(X - Xc)
                thermal_scale_ppm_per_K=float((dX[1] - dX[0]) / 50.0 * 1e6))


SLIT_DECENTRE_MM = 0.45      # stop stays fully lit for a slit this far off centre [assumed, as TLS-1 in X]


def tx_config(c, kind, f, tc, ax=50.0, az=50.0):
    """Transmitter configuration for receiver `c`; the default source aperture never clips."""
    t = copy.deepcopy(txm.TX_DESIGN)
    t["X_axis"], t["lam_um"] = c["X_axis"], c["lam_um"]
    t["collimator"].update(kind=kind, f=f, tc=tc, y=70.0, pair_gap=1.0)
    t["source"].update(ax=ax, az=az)
    return t


def stop_rays(S, X, n=9):
    """Object points and forward directions of the rays through an n x n grid that covers
    the receiver stop up to its rim, for each X (shape: len(X) * n^2 rays)."""
    hx, hz = S.stop_half
    g = np.linspace(-1, 1, n)
    grid = np.array([(a * hx, b * hz) for a in g for b in g])
    D, P0 = S.rays_through_stop(np.stack([X, 0 * X, 0 * X], 1), grid)
    return P0, D.reshape(-1, 3)


def slit_need(T, rays, nx):
    """Half-size (mm) in X and Z of the source that lights the whole stop, per object point:
    the receiver's own rays are followed back through the collimator to the source plane."""
    q, _, alive = T.source_hit(*rays)
    q = np.where(alive[:, None], np.abs(q), np.nan)
    return np.nanmax(q[:, 0].reshape(nx, -1), 1), np.nanmax(q[:, 1].reshape(nx, -1), 1)


def transmitter_metrics(c, kind, f, tc):
    """Collimator choice vs the receiver: source distance that needs the shortest slit, the
    max |beam angle - receiver chief angle| there, and the slit size.

    Light passes the object point in one direction, so the beam angle has to equal the chief
    angle, with the same sign. Until issue #129 this function minimised their *sum*, which
    is zero for a mirrored pair of identical lenses although such a pair misses by twice the
    chief angle (docs/optics/design.md sec. 5)."""
    from scipy.optimize import minimize_scalar
    S = dz.TracedReceiver(None, cfg=c)
    X = np.linspace(REQUIRED_FIELD[0], REQUIRED_FIELD[1], 31)
    th = S.map(X, 0 * X, transmission=False)["chief_angle_rad"]
    t = tx_config(c, kind, f, tc)
    rays = stop_rays(S, X)

    def fn(s):
        return np.max(slit_need(txm.Transmitter(t, source_shift=s), rays, len(X))[0])
    r = minimize_scalar(fn, bounds=(-15, 15), method="bounded")
    T = txm.Transmitter(t, source_shift=r.x)
    need = slit_need(T, rays, len(X))
    a, _ = T.beam_slope(X)
    src_dist = float(np.linalg.norm(T.sys.surfaces[-1].origin - np.array([c["X_axis"], 0, 0])))
    return dict(kind=kind, f=f, mismatch_mrad=float(np.max(np.abs(a - th)) * 1e3),
                source_to_object_mm=src_dist, source_shift_mm=float(r.x),
                slit_needed_x_mm=float(2 * need[0].max()), slit_needed_z_mm=float(2 * need[1].max()),
                source_aperture_x_mm=float(2 * (need[0].max() + SLIT_DECENTRE_MM)),
                source_aperture_z_mm=float(2 * (need[1].max() + SLIT_DECENTRE_MM)))


def mc(c, cal_refs, n, tol="cheap_k9", seed0=0):
    A = dict(mcb.ASSUMPTIONS)
    A["cal_refs"] = cal_refs
    mx, fok = [], []
    for s in range(seed0, seed0 + n):
        pert = sample_perturbation(s, copy.deepcopy(TOLERANCE_SETS[tol]))
        S = dz.TracedReceiver(None, pert, cfg=c)
        field = mcb.build_field(S)
        rng = np.random.default_rng(10_000_000 + s)
        g, _ = mcb.calibrate(S, rng, field, A=A)
        # judged on the required field only (a wider build field is extrapolated at its ends)
        fe = (max(field[0], REQUIRED_FIELD[0]), min(field[1], REQUIRED_FIELD[1]))
        ev = mcb.evaluate(S, g, rng, fe, A=A)
        mx.append(float(np.max(np.abs(ev["eps_um"]))))
        fok.append(field[0] <= REQUIRED_FIELD[0] and field[1] >= REQUIRED_FIELD[1])
    mx = np.array(mx)
    dD = 2 * mx
    return dict(n=n, dD_max_p50_um=float(np.percentile(dD, 50)), dD_max_p95_um=float(np.percentile(dD, 95)),
                pass_1um=float(np.mean(dD <= 1.0)), pass_3um=float(np.mean(dD <= 3.0)),
                field_ok=float(np.mean(fok)), dD_max_um=dD.tolist())


def fig_layout(cfgs):
    """Unfolded optical trains to scale: transmitter source ... sensor."""
    fig, ax = plt.subplots(figsize=(9.0, 3.4))
    rows = [("TLS-1", cfgs["TLS-1 (baseline)"], -219.5, 150.0), ("TLS-2", cfgs[CHOSEN], None, 100.0)]
    for i, (name, c, ysrc, fcol) in enumerate(rows):
        y0 = -i * 120
        S = dz.TracedReceiver(None, cfg=c)
        surf = S.sys.surfaces
        if ysrc is None:
            ysrc = -c["_tx"]["source_to_object_mm"]
        ax.plot([ysrc, surf[-1].origin[1]], [y0, y0], color="#bbb", lw=0.8, zorder=0)
        # beam envelope of the field edges (chief rays) and the part
        for s in surf:
            yy = s.origin[1]
            nm = s.name
            if nm.startswith("L"):
                h = 36 if nm.startswith("L1") else 20
                ax.plot([yy, yy], [y0 - h, y0 + h], color=C["blue"], lw=2)
            elif nm == "stop":
                ax.plot([yy, yy], [y0 - 6, y0 + 6], color=C["red"], lw=2)
            elif nm == "sensor":
                ax.plot([yy, yy], [y0 - 15, y0 + 15], color=C["green"], lw=3)
                ax.text(yy + 6, y0, f"sensor\nY {yy:.0f}", va="center", fontsize=7)
        ax.plot([-70, -70], [y0 - 36, y0 + 36], color=C["orange"], lw=2)
        ax.plot([ysrc, ysrc], [y0 - 3, y0 + 3], color=C["orange"], lw=3)
        ax.text(ysrc, y0 + 8, f"source\nY {ysrc:.0f}", ha="center", fontsize=7)
        circ = plt.Circle((0, y0), 50, fill=False, color=C["grey"], ls="--", lw=0.8)
        ax.add_patch(circ)
        tot = surf[-1].origin[1] - ysrc
        ax.text(-330, y0, f"{name}\nunfolded {tot:.0f} mm", va="center", fontsize=8, weight="bold")
    ax.set_aspect("equal")
    ax.set_xlim(-340, 470)
    ax.set_ylim(-170, 55)
    ax.set_xlabel("Y along the optical path (mm); dashed circle = D100 chuck")
    ax.set_yticks([])
    ax.set_title("Optical train to scale: collimator (orange), lenses (blue), stop (red), sensor (green)")
    return savefig(fig, "compact_layout.png")


def package_outline(c, y_src, y_fold_tx, wall=6.0):
    """Top view (Y across the bed, Z along the spindle) of a U-shaped head whose two arms are
    folded by 45 deg mirrors toward +Z (tailstock side).  Returns polygons and labels."""
    S = dz.TracedReceiver(None, cfg=c)
    names = {s.name: s.origin[1] for s in S.sys.surfaces}
    l1_end = max(v for k, v in names.items() if k.startswith("L1"))
    y_fold_rx = l1_end + 14.0
    y_sensor = names["sensor"]
    rx_arm = y_sensor - y_fold_rx          # path folded into +Z
    tx_arm = y_fold_tx - y_src             # y_src, y_fold_tx < 0
    half = 37.5 + wall                     # D75 lens cells
    boxes = [  # (y0, y1, z0, z1)
        (y_fold_tx - half, 64.0 + 2 + 0, -half, half),            # placeholder, replaced below
    ]
    boxes = [
        (-70.0 - 20.0, -62.0, -half, half),                       # collimator cell + window
        (62.0, y_fold_rx + half * 0.0, -half, half),              # window + L1 cell
        (y_fold_tx - half, y_fold_tx + half * 0.0 + 0.0, -half, -half + 2 * half),
        (y_fold_rx - half * 0.0, y_fold_rx + half, -half, half),
        (y_fold_tx - half, y_fold_tx + half, half, half + abs(tx_arm)),      # tx arm along Z
        (y_fold_rx - half * 0.6, y_fold_rx + half * 0.6 + 6, half, half + rx_arm),  # rx arm (L2 D40)
    ]
    return dict(boxes=boxes, y_fold_rx=y_fold_rx, rx_arm=rx_arm, tx_arm=abs(tx_arm),
                extent_y=(min(b[0] for b in boxes), max(b[1] for b in boxes)),
                extent_z=(min(b[2] for b in boxes), max(b[3] for b in boxes)))


def fig_package(cfgs, tx2):
    fig, axs = plt.subplots(1, 2, figsize=(9.0, 4.6), sharey=True)
    specs = [("TLS-1 (v0.2.0)", cfgs["TLS-1 (baseline)"], -219.5, -115.0, C["grey"]),
             ("TLS-2 (compact)", cfgs[CHOSEN], -tx2["source_to_object_mm"], -100.0, C["blue"])]
    out = {}
    for ax, (name, c, ysrc, yft, col) in zip(axs, specs):
        pk = package_outline(c, ysrc, yft)
        for (y0, y1, z0, z1) in pk["boxes"]:
            ax.add_patch(plt.Rectangle((y0, z0), y1 - y0, z1 - z0, fc=col, ec="k", lw=0.6, alpha=0.35))
        # chuck D100 (Z < -45, clear of the window frames) and a part D100 x 120 long
        ax.add_patch(plt.Rectangle((-50, -175), 100, 60, fc="#ddd", ec="k", lw=0.6))
        ax.text(0, -145, "chuck D100", ha="center", fontsize=7)
        ax.add_patch(plt.Rectangle((-50, -115), 100, 160, fc="none", ec="k", ls="--", lw=0.6))
        ax.text(0, 30, "part\nup to D100", ha="center", fontsize=7)
        ax.plot([ysrc, pk["y_fold_rx"]], [0, 0], color=C["green"], lw=1)
        ey, ez = pk["extent_y"], pk["extent_z"]
        ax.set_title(f"{name}\nhead {ey[1] - ey[0]:.0f} mm across x {ez[1] - ez[0]:.0f} mm along Z", fontsize=9)
        ax.set_aspect("equal")
        ax.set_xlim(-260, 260)
        ax.set_ylim(-180, 300)
        ax.set_xlabel("Y across the bed (mm)")
        out[name] = dict(across_mm=ey[1] - ey[0], along_z_mm=ez[1] - ez[0], rx_arm_mm=pk["rx_arm"], tx_arm_mm=pk["tx_arm"])
    axs[0].set_ylabel("Z along the spindle (mm), + toward the tailstock")
    fig.suptitle("Top view, folded heads to scale (beam plane Z = 0, both arms folded by 45 deg mirrors toward +Z)", fontsize=9)
    savefig(fig, "compact_package_top.png", note="layout sketch, not CAD")
    return out


def fig_mc(res):
    fig, ax = plt.subplots(figsize=(7.5, 3.2))
    names = list(res)
    data = [np.array(res[k]["dD_max_um"]) for k in names]
    ax.boxplot(data, vert=False, whis=(5, 95), showfliers=True)
    ax.set_yticks(range(1, len(names) + 1), [k.split(" (")[0] for k in names], fontsize=7)
    ax.axvline(1.0, color=C["red"], lw=1, ls="--")
    ax.text(1.02, 0.6, "1 um calibration budget", color=C["red"], fontsize=7)
    ax.set_xscale("log")
    ax.set_xlabel("worst diameter error over the field after calibration, 2 max|eps| (um), cheap K9 builds")
    ax.set_title("TLS-2 Monte Carlo: calibration reference sets (whiskers p5-p95)")
    fig.tight_layout()
    return savefig(fig, "compact_mc_calibration.png")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=60)
    a = ap.parse_args(argv)
    out = dict(required_field_mm=REQUIRED_FIELD, candidates={}, transmitter={}, calibration={})
    cfgs = {}
    for name, spec in CANDIDATES.items():
        c = make_cfg(spec)
        cfgs[name] = c
        out["candidates"][name] = nominal_metrics(c)
        print(name, out["candidates"][name], flush=True)
    c = cfgs[CHOSEN]
    # one-piece printed body: PETG structure and mounts
    out["chosen_petg_body"] = nominal_metrics(make_cfg(CANDIDATES[CHOSEN], struct="PETG", mount="PETG", mount_ref=30.0))
    print("PETG body", out["chosen_petg_body"], flush=True)
    for kind, f, tc in [("pcx", 150.0, 12.7), ("bcx_pair", 100.0, 8.5), ("pcx", 100.0, 14.0), ("biconvex", 100.0, 12.0)]:
        r = transmitter_metrics(c, kind, f, tc)
        out["transmitter"][f"{kind} f{f:.0f}"] = r
        print("tx", r, flush=True)
    c["_tx"] = out["transmitter"]["bcx_pair f100"]
    fig_layout(cfgs)
    out["package"] = fig_package(cfgs, c["_tx"])
    print("package", out["package"], flush=True)
    for cname, refs in CAL_SETS.items():
        out["calibration"][cname] = mc(c, refs, a.n)
        r = out["calibration"][cname]
        print(cname, {k: v for k, v in r.items() if k != "dD_max_um"}, flush=True)
    out["calibration_tls1_set_A_same_seeds"] = {k: v for k, v in mc(cfgs["TLS-1 (baseline)"], CAL_SETS[next(iter(CAL_SETS))], a.n).items() if k != "dD_max_um"}
    print("TLS-1 A", out["calibration_tls1_set_A_same_seeds"], flush=True)
    fig_mc(out["calibration"])
    save_json(out, "compact.json")
    return out


if __name__ == "__main__":
    main()
