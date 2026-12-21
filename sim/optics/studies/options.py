"""Task 2: compare the receiver options under the same clearance, field and wavelength.

python -m sim.optics.studies.options
"""
import numpy as np

from .common import plt, savefig, save_json, C, OPT_COL, HALF_FIELD
from ..receiver import load_params
from .. import designs as dz
from .. import raytrace as rt
from ..transmitter import ShadowReceiver, Transmitter, tx_cfg

OPTIONS = ["shadow", "nontelecentric", "objtelecentric", "bitelecentric"]
LABEL = {"shadow": "1 bare shadow (TCD1703C)", "nontelecentric": "2 non-telecentric f50 lens",
         "objtelecentric": "3b object-telecentric (stop at L2)",
         "bitelecentric": "3a bi-telecentric 4f (baseline)"}


def make(params, opt, pert=None):
    if opt == "shadow":
        return ShadowReceiver(params, pert)
    return dz.TracedReceiver(params, pert, option=opt)


def field_of(S, opt):
    if opt == "shadow":
        return S.Xc + np.linspace(-26.0, 26.0, 41)
    return S.Xa + np.linspace(-HALF_FIELD, HALF_FIELD, 41)


def metrics(params, opt):
    S = make(params, opt)
    X = field_of(S, opt)
    o0 = S.map(X, 0 * X)
    op = S.map(X, 0 * X + 0.5)
    om = S.map(X, 0 * X - 0.5)
    u0 = o0["u_mm"]
    i0 = len(X) // 2
    m_loc = np.gradient(u0, X)
    m0 = m_loc[i0]
    h = X - X[i0]
    dist = np.where(np.abs(h) > 1e-6, (u0 - u0[i0] - m0 * h) / (m0 * h + 1e-30) * 100, 0.0)
    dXdy = (op["u_mm"] - om["u_mm"]) / 1.0 / m_loc * 1e3       # um of X error per mm of Y
    # scale change with depth: fit u(+0.5) - u(-0.5) = a + b*h  -> b/m0 per mm
    b = np.polyfit(h, (op["u_mm"] - om["u_mm"]) / m0, 1)[0]
    res = dict(option=opt, X=X, u_mm=u0, m0=m0, distortion_pct=dist, chief_mrad=o0["chief_angle_rad"] * 1e3,
               dXdy_um_per_mm=dXdy, scale_ppm_per_mm=b * 1e6)
    # sensor coverage: X range that falls on the active pixels
    half = S.npx * S.pitch / 2
    from scipy.interpolate import interp1d
    XX = np.linspace(X[0] - 3, X[-1] + 3, 601)
    uu = S.map(XX, 0 * XX)["u_mm"] if opt != "shadow" else S.map(XX, 0 * XX)["u_mm"]
    inv = interp1d(uu, XX)
    try:
        res["field_on_sensor"] = [float(inv(-half)), float(inv(half))]
    except ValueError:
        res["field_on_sensor"] = [float(XX[np.argmin(np.abs(uu + half))]), float(XX[np.argmin(np.abs(uu - half))])]
    if opt != "shadow":
        res.update(defocus_obj_mm=o0["defocus_obj_mm"],
                   field_curv_obj_mm=float(np.ptp(o0["defocus_obj_mm"])),
                   dof_obj_pm_mm=0.5 * S.lam * 1e-3 / S.NA ** 2,
                   image_chief_mrad=o0["image_chief_angle_rad"] * 1e3, Wt=o0["defocus_waves"],
                   Ws=o0["defocus_sag_waves"], transmission=o0["transmission"])
        # sensor axial sensitivity: object X error per 0.1 mm sensor shift
        res["dX_per_sensor_0p1mm_um"] = o0["image_chief_angle_rad"] * 0.1 / np.abs(m_loc) * 1e3
        surf = S.sys.surfaces
        res["length_mm"] = float(surf[-1].origin[1])
        res["first_glass_y"] = float(surf[0].origin[1])
        res["stop_y"] = float(surf[S.i_stop].origin[1])
        res["info"] = S.b["info"]
        # clear-aperture use
        use = {}
        Pc = np.stack([X[[0, i0, -1]], 0 * X[[0, i0, -1]], 0 * X[[0, i0, -1]]], 1)
        hx, hz = S.stop_half
        tg = np.array([[0, 0], [hx, 0], [-hx, 0], [0, hz], [0, -hz]])
        Dg, PP = S.rays_through_stop(Pc, tg)
        r, hist = S.sys.trace(rt.Rays.make(PP, Dg.reshape(-1, 3)), history=True, clip=False)
        for k, s in enumerate(surf):
            q = (hist[k + 1] - s.origin) @ s.R
            use[s.name] = float(np.max(np.hypot(q[:, 0], q[:, 1])))
        res["max_ray_radius"] = use
    else:
        res.update(fresnel_scale_mm=o0["fresnel_scale_mm"], length_mm=S.y_sensor)
    return res, S


def footprints(S, X=(-4.4, 0.0, 10.0, 23.5, 40.0, 51.4), n=15):
    """Footprint (full width x and z, mm) of one object point's beam on each lens surface."""
    out = {}
    hx, hz = S.stop_half
    g = np.linspace(-1, 1, n)
    GX, GZ = np.meshgrid(g * hx, g * hz, indexing="ij")
    edge = (np.abs(GX) >= hx * 0.999) | (np.abs(GZ) >= hz * 0.999)
    tg = np.stack([GX[edge], GZ[edge]], 1)
    for x in X:
        P0 = np.array([[x, 0.0, 0.0]])
        Dg, PP = S.rays_through_stop(P0, tg)
        r, hist = S.sys.trace(rt.Rays.make(PP, Dg.reshape(-1, 3)), history=True, clip=False)
        d = {}
        for k, s in enumerate(S.sys.surfaces):
            if s.name.startswith(("L1", "L2")):
                q = (hist[k + 1] - s.origin) @ s.R
                d[s.name] = dict(wx=float(np.ptp(q[:, 0])), wz=float(np.ptp(q[:, 1])),
                                 cx=float(q[:, 0].mean()))
        out[float(x)] = d
    return out


# ------------------------------------------------------------------ ray diagrams


def _draw_system(ax, sysm, ymap=lambda y: y, xoff=0.0, flipY=False, color="k", stop_col=C["red"]):
    for s in sysm.surfaces:
        y0 = s.origin[1]
        if s.aperture is None and not s.is_image:
            continue
        if s.is_stop:
            hh = s.aperture[1]
            ax.plot([y0, y0], [s.origin[0] + hh, s.origin[0] + 6], color=stop_col, lw=2.5, solid_capstyle="butt")
            ax.plot([y0, y0], [s.origin[0] - hh, s.origin[0] - 6], color=stop_col, lw=2.5, solid_capstyle="butt")
            ax.annotate("source" if s.name == "source" else "stop", (y0, s.origin[0] + 6.5),
                        color=stop_col, ha="center", fontsize=7)
            continue
        if s.is_image:
            ax.plot([y0, y0], [s.origin[0] - 14.6, s.origin[0] + 14.6], color=C["green"], lw=3)
            ax.annotate("sensor", (y0, s.origin[0] + 16), color=C["green"], ha="center", fontsize=7)
            continue
        a = s.aperture
        r = a[1]
        t = np.linspace(-r, r, 50)
        z = s.sag(t, 0 * t)
        # local z is +Y for the receiver frame (R_BASE), -Y for the transmitter (R_REV)
        sgn = s.R[1, 2]
        ax.plot(y0 + sgn * z, s.origin[0] + t, color=color, lw=0.8)


def raypaths(params, opt, S, fname):
    fig, (ax, axz) = plt.subplots(1, 2, figsize=(11, 3.6), gridspec_kw=dict(width_ratios=[3, 1]))
    Xs = [round(S.Xa - HALF_FIELD, 1), S.Xa, round(S.Xa + HALF_FIELD, 1)] if opt != "shadow" else [S.Xc - 26.0, S.Xc, S.Xc + 26.0]
    cols = [C["purple"], C["black"], C["blue"]]
    # transmitter (reverse model, drawn on the -Y side)
    T = Transmitter(tx_cfg(params, "lens"), use="match" if opt != "shadow" else "collimate")
    _draw_system(ax, T.sys, color="#444")
    for x, col in zip(Xs, cols):
        P0 = np.array([[x, 0.0, 0.0]])
        if opt == "shadow":
            sx, _ = T.beam_slope(np.array([x]))
            # forward ray from the source centre
            r, hist = T.sys.trace(rt.Rays.make(P0, np.array([[-sx[0], -1.0, 0]])), history=True, clip=False)
            H = np.array(hist)[:, 0, :]
            ax.plot(H[:, 1], H[:, 0], color=col, lw=0.8)
            ys = S.y_sensor
            ax.plot([0, ys], [x, x + sx[0] * ys], color=col, lw=0.8)
            continue
        Dc = S.chief(P0)
        hx, hz = S.stop_half
        tg = np.array([[0, 0], [hx, 0], [-hx, 0]])
        Dg, PP = S.rays_through_stop(P0, tg, Dc)
        r, hist = S.sys.trace(rt.Rays.make(PP, Dg.reshape(-1, 3)), history=True, clip=False)
        H = np.array(hist)                    # (nsurf+1, 3, 3)
        for k, ls in zip(range(3), ["-", "--", "--"]):
            ax.plot(H[:, k, 1], H[:, k, 0], color=col, lw=0.8 if k == 0 else 0.5, ls=ls)
            axz.plot(H[:, k, 1], H[:, k, 0], color=col, lw=0.8 if k == 0 else 0.5, ls=ls)
        # illumination chief ray (source centre) on the transmitter side
        sx, _ = T.beam_slope(np.array([x]))
        r2, hist2 = T.sys.trace(rt.Rays.make(P0, np.array([[-sx[0], -1.0, 0]])), history=True, clip=False)
        H2 = np.array(hist2)[:, 0, :]
        ax.plot(H2[:, 1], H2[:, 0], color=col, lw=0.5, alpha=0.6)
    if opt == "shadow":
        ys = S.y_sensor
        ax.plot([ys, ys], [S.Xc - 26.25, S.Xc + 26.25], color=C["green"], lw=3)
        ax.annotate("TCD1703C", (ys, S.Xc + 28), color=C["green"], ha="center", fontsize=7)
    else:
        _draw_system(ax, S.sys)
        _draw_system(axz, S.sys)
        st = S.sys.surfaces[S.i_stop]
        axz.set_xlim(st.origin[1] - 25, st.origin[1] + 25)
        axz.set_ylim(st.origin[0] - 3, st.origin[0] + 3)
        axz.set_title("zoom: stop region", fontsize=8)
        axz.set_xlabel("Y (mm)")
    if opt == "shadow":
        axz.axis("off")
        axz.text(0.0, 0.5, "No receiver optics:\nshadow cast directly on the\nline sensor behind the window.\n"
                 "Edge blur ~ L x source angle\n+ Fresnel scale sqrt(lambda L).", transform=axz.transAxes, fontsize=8)
    for yw in (-62, 62):
        ax.axvline(yw, color=C["sky"], lw=1, ls=":")
    ax.axhline(0, color="#999", lw=0.5)
    ax.annotate("spindle axis X=0", (5, 0.8), fontsize=7, color="#777")
    ax.axvline(0, color="#bbb", lw=0.5)
    ax.annotate("object plane Y=0", (2, -9), fontsize=7, color="#777", rotation=90)
    ax.set_xlabel("Y along the optical path (mm), unfolded")
    ax.set_ylabel("X radial (mm)")
    fig.suptitle(f"Option {LABEL[opt]}: chief rays (solid) and marginal rays (dashed) "
                 f"for X = {Xs[0]}, {Xs[1]}, {Xs[2]} mm; windows dotted (prediction)", fontsize=9)
    ax.set_ylim(-45, 85)
    savefig(fig, fname)


def comparison_plot(all_res):
    fig, axs = plt.subplots(2, 2, figsize=(10, 6.5))
    for opt in OPTIONS:
        r = all_res[opt]
        X = np.asarray(r["X"])
        col = OPT_COL[opt]
        axs[0, 0].plot(X, r["chief_mrad"], color=col, label=LABEL[opt])
        axs[0, 1].plot(X, r["dXdy_um_per_mm"], color=col, label=LABEL[opt])
        axs[1, 0].plot(X, r["distortion_pct"], color=col, label=LABEL[opt])
        if "Wt" in r:
            axs[1, 1].plot(X, r["Wt"], color=col, label=LABEL[opt] + " tang.")
            axs[1, 1].plot(X, r["Ws"], color=col, ls="--", label="sag.")
    axs[0, 0].set_ylabel("object-space chief / beam angle (mrad)")
    axs[0, 1].set_ylabel("X error per mm of edge depth Y (um/mm)")
    axs[0, 1].set_yscale("symlog", linthresh=1)
    axs[1, 0].set_ylabel("distortion vs axis magnification (%)")
    axs[1, 1].set_ylabel("defocus W020 at Y=0 (waves, 525 nm)")
    for a in axs.ravel():
        a.set_xlabel("X (mm)")
    axs[0, 0].legend(fontsize=7)
    axs[1, 1].legend(fontsize=6, ncol=2)
    fig.suptitle("Receiver options under the same field, clearance (windows Y=+-62) and wavelength (525 nm)", fontsize=10)
    fig.tight_layout()
    savefig(fig, "options_comparison.png")


def main():
    params = load_params("tls1")
    all_res = {}
    for opt in OPTIONS:
        print("option", opt)
        r, S = metrics(params, opt)
        all_res[opt] = r
        raypaths(params, opt, S, f"raypaths_{opt}.png")
        if opt == "bitelecentric":
            all_res["footprints_bitelecentric"] = footprints(S)
        if opt == "objtelecentric":
            all_res["footprints_objtelecentric"] = footprints(S)
    comparison_plot(all_res)
    summ = {}
    for opt in OPTIONS:
        r = all_res[opt]
        s = dict(m0=r["m0"], field_on_sensor=r["field_on_sensor"],
                 max_chief_mrad=float(np.max(np.abs(r["chief_mrad"]))),
                 max_dXdy_um_per_mm=float(np.max(np.abs(r["dXdy_um_per_mm"]))),
                 scale_ppm_per_mm=r["scale_ppm_per_mm"],
                 max_distortion_pct=float(np.max(np.abs(r["distortion_pct"]))),
                 length_mm=r["length_mm"])
        if "Wt" in r:
            s.update(max_W_waves=float(max(np.max(np.abs(r["Wt"])), np.max(np.abs(r["Ws"])))),
                     max_image_chief_mrad=float(np.max(np.abs(r["image_chief_mrad"]))),
                     max_dX_per_sensor_0p1mm_um=float(np.max(np.abs(r["dX_per_sensor_0p1mm_um"]))),
                     min_transmission=float(np.min(r["transmission"])),
                     field_curv_obj_mm=r["field_curv_obj_mm"], dof_obj_pm_mm=r["dof_obj_pm_mm"],
                     working_distance_window_mm=62.0, first_lens_vertex_y=r["first_glass_y"],
                     stop_y=r["stop_y"], max_ray_radius=r["max_ray_radius"], info=r["info"])
        summ[opt] = s
    all_res["summary"] = summ
    save_json(all_res, "options.json")
    for k, v in summ.items():
        print(k, {kk: (np.round(vv, 4) if isinstance(vv, float) else vv) for kk, vv in v.items() if kk not in ("max_ray_radius", "info")})
    return all_res


if __name__ == "__main__":
    main()
