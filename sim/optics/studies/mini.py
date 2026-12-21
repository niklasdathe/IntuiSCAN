"""TLS-mini optics studies (issue #18): lens choice, trace of the chosen design, thermal.

    INTUISCAN_PARAMS=params/tlsmini.yaml python3 -m sim.optics.studies.mini lens
    INTUISCAN_PARAMS=params/tlsmini.yaml python3 -m sim.optics.studies.mini trace

All numbers are predictions of the ray-trace model (sim/optics/designs.py) with
catalogue (sourced) or typical (assumed) lens data; nothing is measured.
Design: 1:1 bi-telecentric 4f, three identical singlets (collimator, L1, L2), L2 the
mirror image of L1 about the aperture stop.
"""
from __future__ import annotations

import copy
import sys

import numpy as np

from .common import plt, savefig, save_json, C
from ..receiver import load_params
from .. import designs as dz
from .. import materials as mat
from .. import raytrace as rt

# Candidate lenses, D 40 mm class.  "src" = Edmund catalogue page (TECHSPEC N-BK7,
# uncoated; read 2026-12-21): EFL at 587.6 nm, R, CT, CA.  "asm" = commodity K9 PCX from
# typical listings: R = f (n_d - 1), CT = sag at r = 20 + 2.5 mm edge (assumed).
LENSES = {
    "K9 PCX D40 f60 (asm)":  dict(kind="pcx", f=60.0, D=40.0, CA=38.0, tc=9.8, R=None),
    "K9 PCX D40 f75 (asm)":  dict(kind="pcx", f=75.0, D=40.0, CA=38.0, tc=8.0, R=None),
    "K9 PCX D40 f100 (asm)": dict(kind="pcx", f=100.0, D=40.0, CA=38.0, tc=6.5, R=None),
    "Edmund #45-167 DCX D40 f60 (src)":  dict(kind="biconvex", f=60.0, D=40.0, CA=39.0, tc=8.8, R=60.56),
    "Edmund #33-419 DCX D40 f80 (src)":  dict(kind="biconvex", f=80.0, D=40.0, CA=39.0, tc=8.0, R=81.3),
    "Edmund #33-406 DCX D40 f100 (src)": dict(kind="biconvex", f=100.0, D=40.0, CA=39.0, tc=8.0, R=101.98),
}


def mini_cfg(params, lens=None, orient="outward", NA=None, X_axis=None, L1mat=None, sensor="symmetric"):
    """Receiver cfg for one candidate lens: L1 convex side toward the object ('outward')
    or toward the stop ('inward'); L2 mirrored; object at the L1 front focal plane."""
    c = dz._cfg_from_params(params, "bitelecentric")
    if lens is not None:
        for el in ("L1", "L2"):
            c[el].update({k: v for k, v in lens.items() if k != "R"})
            c[el]["R"] = lens["R"]
            c[el].pop("pair_gap", None)
    if L1mat:
        c["L1"]["material"] = c["L2"]["material"] = L1mat
    if c["L1"]["kind"] == "pcx":
        c["L1"]["orient"] = "convex_object" if orient == "outward" else "flat_object"
        c["L2"]["orient"] = "flat_stop" if orient == "outward" else "convex_object"
    c["L2"]["placement"] = "symmetric"
    c["L2"]["shift"] = 0.0
    if NA:
        c["NA"] = NA
    c["stop_x"] = c["stop_z"] = 2 * c["NA"] * c["L1"]["f"]
    if X_axis is not None:
        c["X_axis"] = X_axis
    c["field_h"] = c["npx"] * c["pitch"] / 2
    s1 = dz.lens_surfaces(c["L1"], 20.0, None, "L1")
    c["L1"]["y"] = dz.ffl_of(s1, c["lam_um"])
    c["stop"]["shift"] = None
    c["sensor"]["shift"] = None
    st, sh = dz.compute_nominal(c)
    # sensor: 'symmetric' = at the axial image (mirror position; distortion ~0),
    # 'balanced' = focus balanced over the field (designs.compute_nominal)
    c["stop"]["shift"], c["sensor"]["shift"] = st, (sh if sensor == "balanced" else 0.0)
    return c


def metrics(c, n=41):
    S = dz.TracedReceiver(None, cfg=c)
    h = np.linspace(-c["field_h"], c["field_h"], n)
    X = c["X_axis"] + h
    o = S.map(X, 0 * X)
    op = S.map(X, 0 * X + 1.0, transmission=False)
    om = S.map(X, 0 * X - 1.0, transmission=False)
    u = o["u_mm"]
    # distortion: deviation from the paraxial (axis) magnification line, % of height
    m0 = np.abs(o["magnification"][n // 2])
    lin = m0 * h
    dist_pct = np.where(np.abs(h) > 1, (u - u[n // 2] - lin) / np.where(np.abs(lin) > 0, np.abs(lin), 1) * 100, 0)
    dX_per_mm = (op["u_mm"] - om["u_mm"]) / 2 / m0 * 1e3          # um of apparent X per mm of depth
    surf = S.sys.surfaces
    y_sensor = surf[S.i_img].origin[1]
    # ray heights at L1 / L2 (footprint) for the field ends incl. the stop edges
    res = dict(X=X, u_mm=u, mag_axis=float(-o["magnification"][n // 2]),
               mag_edge=float(-o["magnification"][-1]),
               field_lo=float(np.interp(-c["npx"] * c["pitch"] / 2, u, X)),
               field_hi=float(np.interp(c["npx"] * c["pitch"] / 2, u, X)),
               distortion_pct_max=float(np.max(np.abs(dist_pct))),
               distortion_um_max=float(np.max(np.abs(u - u[n // 2] - lin)) / m0 * 1e3),
               chief_mrad_max=float(np.max(np.abs(o["chief_angle_rad"])) * 1e3),
               chief_mrad=o["chief_angle_rad"] * 1e3,
               image_chief_mrad_max=float(np.max(np.abs(o["image_chief_angle_rad"])) * 1e3),
               dX_um_per_mm_max=float(np.max(np.abs(dX_per_mm))), dX_um_per_mm=dX_per_mm,
               W020_max=float(np.max(np.abs(np.r_[o["defocus_waves"], o["defocus_sag_waves"]]))),
               W020_t=o["defocus_waves"], W020_s=o["defocus_sag_waves"],
               fieldcurv_obj_mm=o["defocus_obj_mm"],
               fieldcurv_pv_mm=float(np.ptp(o["defocus_obj_mm"])),
               DOF_mm=float(0.5 * c["lam_um"] * 1e-3 / c["NA"] ** 2),
               transmission_min=float(np.min(o["transmission"])),
               coma_um_max=float(np.max(np.abs(o["u_centroid_mm"] - u)) / m0 * 1e3),
               length_obj_to_sensor_mm=float(y_sensor),
               L1_y=float(c["L1"]["y"]), stop_y=float(surf[S.i_stop].origin[1]),
               stop_shift=float(c["stop"]["shift"]), sensor_shift=float(c["sensor"]["shift"]),
               sensor_y=float(y_sensor), efl1=float(S.b["info"]["efl1"]), bfl1=float(S.b["info"]["bfl1"]))
    return S, res


def thermal(c, dT=1.0, grad=0.0):
    S0 = dz.TracedReceiver(None, cfg=c)
    S1 = S0.perturb_thermal(dT, grad)
    XS = c["X_axis"] + np.linspace(-c["field_h"] * 0.95, c["field_h"] * 0.95, 9)
    o0 = S0.map(XS, 0 * XS, transmission=False)
    o1 = S1.map(XS, 0 * XS, transmission=False)
    m = np.abs(o0["magnification"])
    dX = (o1["u_px"] - o0["u_px"]) * S0.pitch / m * 1e3
    scale = np.polyfit(XS, dX, 1)
    k = dT + grad
    return dict(scale_ppm_per_K=scale[0] * 1e3 / k, datum_X0_um_per_K=float(np.polyval(scale, 0.0)) / k,
                dX_um=dX / k, XS=XS)


def lens_study(params):
    rows = {}
    for name, L in LENSES.items():
        for orient in (("outward", "inward") if L["kind"] == "pcx" else ("outward",)):
            key = name if L["kind"] != "pcx" else f"{name}, convex {orient}"
            c = mini_cfg(params, L, orient)
            S, r = metrics(c)
            th = thermal(c)
            r.update(thermal_scale_ppm_per_K=th["scale_ppm_per_K"], thermal_datum_um_per_K=th["datum_X0_um_per_K"])
            rows[key] = r
            print(f"{key:45s} len {r['length_obj_to_sensor_mm']:6.1f}  field [{r['field_lo']:.2f},{r['field_hi']:.2f}] "
                  f"dist {r['distortion_um_max']:.2f} um  chief {r['chief_mrad_max']:.2f} mrad  "
                  f"img {r['image_chief_mrad_max']:.2f}  W {r['W020_max']:.3f}  curv {r['fieldcurv_pv_mm']:.1f}  "
                  f"T {r['transmission_min']:.2f}  coma {r['coma_um_max']:.2f}  th {th['scale_ppm_per_K']:+.2f} ppm/K "
                  f"{th['datum_X0_um_per_K']:+.2f} um/K", flush=True)
    save_json(rows, "mini_lens_study.json")
    # figure: chief angle and W020 across the field for each candidate
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.6))
    cols = list(C.values())
    for i, (k, r) in enumerate(rows.items()):
        h = r["X"] - r["X"][len(r["X"]) // 2]
        lab = k.replace(" (asm)", "").replace(" (src)", "")
        axs[0].plot(r["X"], r["chief_mrad"], color=cols[i % len(cols)], label=lab, lw=1.2)
        axs[1].plot(r["X"], np.maximum(np.abs(r["W020_t"]), np.abs(r["W020_s"])), color=cols[i % len(cols)], lw=1.2)
        axs[2].scatter(r["length_obj_to_sensor_mm"], r["chief_mrad_max"], color=cols[i % len(cols)], s=25)
        axs[2].annotate(lab.split(",")[0].replace("Edmund ", "")[:16] + ("" if "," not in lab else " " + lab.split("convex ")[-1]),
                        (r["length_obj_to_sensor_mm"], r["chief_mrad_max"]), fontsize=6)
    axs[0].set(xlabel="X (mm)", ylabel="object-space chief angle (mrad) = um X per mm depth",
               title="telecentricity")
    axs[0].legend(fontsize=6)
    axs[1].set(xlabel="X (mm)", ylabel="|W020| (waves, 527 nm)", title="defocus over the field (max of T/S)")
    axs[2].set(xlabel="object-to-sensor length, unfolded (mm)", ylabel="max chief angle (mrad)",
               title="length vs telecentricity")
    fig.suptitle("TLS-mini lens candidates, 1:1 symmetric 4f, NA 0.003 (prediction, ray trace)", fontsize=9)
    savefig(fig, "mini_lens_choice.png")
    return rows


# ------------------------------------------------------------------ chosen design


def chosen_cfg(params, NA=None, L1mat=None):
    r = lambda k: dz.pv(params, "receiver", k)
    L = dict(kind=r("L1_kind"), f=float(r("L1_focal_mm")), D=float(r("L1_diameter_mm") or 40.0),
             CA=float(r("L1_clear_aperture_mm")), tc=float(r("L1_tc_mm")), R=r("L1_R_mm"))
    orient = "outward" if r("L1_orient") in ("convex_object", None) else "inward"
    return mini_cfg(params, L, orient, NA=NA, L1mat=L1mat)


def na_study(params):
    """Edge width (geometric-diffraction estimate) and DOF vs NA, chosen lens."""
    from sim.e2e import imaging as im
    out = {}
    lam = 0.527e-3
    for NA in (0.002, 0.003, 0.004, 0.005, 0.006):
        c = chosen_cfg(params, NA=NA)
        S, r = metrics(c, n=21)
        out[f"{NA}"] = dict(DOF_mm=r["DOF_mm"], W020_max=r["W020_max"], chief=r["chief_mrad_max"],
                            stop_mm=c["stop_x"], light_rel=(NA / 0.003) ** 2 * 1.0)
    return out


def raypaths(params, c, S, fname="mini_raypaths.png"):
    from .options import _draw_system
    from ..transmitter import Transmitter, tx_cfg
    fig, ax = plt.subplots(1, 1, figsize=(11, 2.9))
    h = c["field_h"]
    Xs = [c["X_axis"] - h, c["X_axis"], c["X_axis"] + h]
    cols = [C["purple"], C["black"], C["blue"]]
    T = Transmitter(tx_cfg(params, "lens"), use="match")
    _draw_system(ax, T.sys, color="#444")
    for x, col in zip(Xs, cols):
        P0 = np.array([[x, 0.0, 0.0]])
        Dc = S.chief(P0)
        hx, hz = S.stop_half
        Dg, PP = S.rays_through_stop(P0, np.array([[0, 0], [hx, 0], [-hx, 0]]), Dc)
        r, hist = S.sys.trace(rt.Rays.make(PP, Dg.reshape(-1, 3)), history=True, clip=False)
        H = np.array(hist)
        for k, ls in zip(range(3), ["-", "--", "--"]):
            ax.plot(H[:, k, 1], H[:, k, 0], color=col, lw=0.8 if k == 0 else 0.5, ls=ls)
        sx, _ = T.beam_slope(np.array([x]))
        r2, hist2 = T.sys.trace(rt.Rays.make(P0, np.array([[-sx[0], -1.0, 0]])), history=True, clip=False)
        H2 = np.array(hist2)[:, 0, :]
        ax.plot(H2[:, 1], H2[:, 0], color=col, lw=0.5, alpha=0.6)
    _draw_system(ax, S.sys)
    yw = c["window"]["y"]
    for y in (-yw, yw):
        ax.axvline(y, color=C["sky"], lw=1, ls=":")
    ax.axhline(0, color="#999", lw=0.5)
    ax.annotate("spindle axis X=0", (3, 0.6), fontsize=7, color="#777")
    th = np.linspace(0, 2 * np.pi, 100)
    ax.plot(25 * np.sin(th), 25 * np.cos(th), color="#bbb", lw=0.7)
    ax.annotate("D50 part", (-10, 26), fontsize=7, color="#999")
    ax.set_xlabel("Y along the optical path (mm), unfolded")
    ax.set_ylabel("X radial (mm)")
    ax.set_aspect("equal")
    ax.set_ylim(-28, 36)
    ax.set_title(f"TLS-mini: chief rays (solid), marginal rays (dashed, stop edges) for X = "
                 f"{Xs[0]:.1f}, {Xs[1]:.1f}, {Xs[2]:.1f} mm; windows dotted; transmitter at Y<0", fontsize=8)
    savefig(fig, fname)


def trace_study(params):
    c = chosen_cfg(params)
    S, r = metrics(c, n=61)
    res = dict(design=r)
    print({k: v for k, v in r.items() if not isinstance(v, np.ndarray)})
    # thermal: uniform and gradient, K9 vs PMMA
    th = {}
    for lab, mt in (("K9", None), ("PMMA", "PMMA")):
        cc = chosen_cfg(params, L1mat=mt) if mt else c
        th[lab] = dict(uniform=thermal(cc, 1.0, 0.0), gradient=thermal(cc, 0.0, 1.0))
        print(lab, {k: (v["scale_ppm_per_K"], v["datum_X0_um_per_K"]) for k, v in th[lab].items()})
    res["thermal"] = th
    # transmitter: source shift (match receiver chief angles), sigma, pupil fill
    from .transmitter_study import opt_shift, pupil_fill
    from ..transmitter import Transmitter, tx_cfg
    tc = tx_cfg(params, "lens")
    X = c["X_axis"] + np.linspace(-c["field_h"], c["field_h"], 21)
    thR = S.map(X, 0 * X, transmission=False)["chief_angle_rad"]
    s_mat, a_mat = opt_shift(tc, lambda x: np.interp(x, X, thR), X)
    s_col, a_col = opt_shift(tc, lambda x: 0 * x, X)
    T = Transmitter(tc, source_shift=s_mat)
    am, _ = T.beam_slope(X)
    mism = np.max(np.abs(am - thR))
    lit, cx, cz, sig = pupil_fill(S, T, X)
    res["transmitter"] = dict(source_shift_match=s_mat, max_mismatch_mrad=mism * 1e3, source_shift_collimate=s_col,
                              collimation_mrad=a_col * 1e3, bfl=T.b["bfl"],
                              sigma_x=tc["source"]["ax"] / (2 * c["NA"] * tc["collimator"]["f"]),
                              sigma_needed_min=float(1 + mism / c["NA"]),
                              stop_lit_min=float(lit.min()), signal_rel_min=float(sig.min() / sig.max()))
    print(res["transmitter"])
    # NA trade
    res["NA"] = na_study(params)
    print(res["NA"])
    save_json(res, "mini_trace.json")
    raypaths(params, c, S)
    # field figure
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.4))
    axs[0].plot(r["X"], r["chief_mrad"], color=C["blue"])
    axs[0].set(xlabel="X (mm)", ylabel="chief angle (mrad) = um X / mm depth", title="object-space telecentricity")
    axs[1].plot(r["X"], r["fieldcurv_obj_mm"], color=C["orange"], label="tangential focus (object space)")
    axs[1].axhspan(-r["DOF_mm"], r["DOF_mm"], color=C["green"], alpha=0.12, label="DOF (|W020| <= 0.25 wave)")
    axs[1].set(xlabel="X (mm)", ylabel="mm", title="field curvature vs DOF")
    axs[1].legend(fontsize=7)
    u = r["u_mm"]
    h = r["X"] - c["X_axis"]
    axs[2].plot(r["X"], (u - u[len(u) // 2] - r["mag_axis"] * h) / r["mag_axis"] * 1e3, color=C["purple"])
    axs[2].set(xlabel="X (mm)", ylabel="um (object space)", title="distortion (vs axis magnification)")
    fig.suptitle("TLS-mini chosen design over the field (prediction, ray trace)", fontsize=9)
    savefig(fig, "mini_field.png")
    return res


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    params = load_params()
    what = argv[0] if argv else "all"
    if what in ("lens", "all"):
        lens_study(params)
    if what in ("trace", "all"):
        trace_study(params)


if __name__ == "__main__":
    main()
