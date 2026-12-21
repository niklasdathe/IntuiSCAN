"""Task 3: transmitter (stencil source + collimator) vs the receiver.

python -m sim.optics.studies.transmitter_study
"""
import numpy as np
from scipy.optimize import minimize_scalar

from .common import plt, savefig, save_json, C, HALF_FIELD, axis_X
from ..receiver import load_params
from .. import designs as dz
from .. import transmitter as txm
from .. import raytrace as rt
from .. import materials as mat

H = HALF_FIELD


def opt_shift(cfg, target_fn, X):
    def f(s):
        T = txm.Transmitter(cfg, source_shift=s)
        a, _ = T.beam_slope(X)
        return np.max(np.abs(a - target_fn(X)))
    r = minimize_scalar(f, bounds=(-15, 15), method="bounded", options={"xatol": 1e-3})
    return float(r.x), float(r.fun)


def pupil_fill(S, T, X, nst=21, led=(0.0, 0.0)):
    """Illumination of the receiver stop by the source image, per object point:
    fraction of the stop lit, radiance-weighted centroid (in stop half-widths) and the
    relative signal (transmitter + receiver Fresnel losses, source radiance)."""
    hx, hz = S.stop_half
    g = (np.arange(nst) + 0.5) / nst * 2 - 1
    GX, GZ = np.meshgrid(g, g, indexing="ij")
    tg = np.stack([GX.ravel() * hx, GZ.ravel() * hz], 1)
    P0 = np.stack([X, 0 * X, 0 * X], 1)
    Dg, PP = S.rays_through_stop(P0, tg)
    Df = Dg.reshape(-1, 3)
    q, Ttx, alive = T.source_hit(PP, Df)
    w = alive * T.radiance(q, *led) * Ttx
    rr = S.sys.trace(rt.Rays.make(PP, Df), clip=True)
    w = w * rr.T * rr.alive
    w = w.reshape(len(X), -1)
    lit = (alive.reshape(len(X), -1)).mean(1)
    sig = w.sum(1) / w.shape[1]
    cx = (w * GX.ravel()[None]).sum(1) / np.maximum(w.sum(1), 1e-30)
    cz = (w * GZ.ravel()[None]).sum(1) / np.maximum(w.sum(1), 1e-30)
    return lit, cx, cz, sig


def main():
    params = load_params("tls1")
    S = dz.TracedReceiver(params)
    NA = S.NA
    XA = axis_X(params)
    X = XA + np.linspace(-H, H, 41)
    thR = S.map(X, 0 * X, transmission=False)["chief_angle_rad"]
    thR_fn = lambda x: np.interp(x, X, thR)
    res = {"X": X, "theta_R_mrad": thR * 1e3, "NA": NA}
    fig, axs = plt.subplots(2, 2, figsize=(10, 6.5))
    for kind, col in (("lens", C["blue"]), ("fresnel", C["orange"])):
        cfg = txm.tx_cfg(params, kind)
        s_col, a_col = opt_shift(cfg, lambda x: 0 * x, X)
        s_mat, a_mat = opt_shift(cfg, thR_fn, X)
        Tm = txm.Transmitter(cfg, source_shift=s_mat)
        Tc = txm.Transmitter(cfg, source_shift=s_col)
        am, _ = Tm.beam_slope(X)
        ac, _ = Tc.beam_slope(X)
        Xf = XA + np.linspace(-H, H, 801)
        acf, _ = Tc.beam_slope(Xf)
        mism = am - thR
        sig_req = 1 + np.abs(mism) / NA
        # thermal: beam angle change per K (collimate setting), bare-shadow lever 66 mm
        Tc1 = txm.Transmitter(cfg, source_shift=s_col, dT=1.0)
        ac1, _ = Tc1.beam_slope(X)
        dadT = ac1 - ac
        # pupil fill with the v0.1 stencil (sigma = 1.5) for contrast
        cfg15 = dict(cfg, source=dict(cfg["source"], ax=1.35, az=1.35))
        lit15, cx15, cz15, sig15 = pupil_fill(S, txm.Transmitter(cfg15, source_shift=s_mat), X)
        # chosen stencil from params (v0.2: 3.2 mm X x 2.7 mm Z)
        AX = float(params["source"]["aperture_x_mm"]["value"])
        AZ = float(params["source"]["aperture_z_mm"]["value"])
        cfg = dict(cfg, source=dict(cfg["source"], ax=AX, az=AZ))
        Tm = txm.Transmitter(cfg, source_shift=s_mat)
        lit, cx, cz, sig = pupil_fill(S, Tm, X)
        lit_d, cx_d, cz_d, sig_d = pupil_fill(S, Tm, X, led=(0.5, 0.0))
        # aperture decenter 0.1 mm in X and Z
        Tdx = txm.Transmitter(cfg, pert={"source": {"dx": 0.1, "dz": 0.1}}, source_shift=s_mat)
        lit_a, cx_a, cz_a, _ = pupil_fill(S, Tdx, X)
        ad, adz = Tdx.beam_slope(X)
        res[kind] = dict(sigma15_lit=lit15, sigma15_centroid_x=cx15, sigma15_signal=sig15 / sig15.max(),
                         shift_collimate=s_col, max_alpha_collimate_mrad=a_col * 1e3,
                         shift_match=s_mat, max_mismatch_mrad=a_mat * 1e3,
                         alpha_match_mrad=am * 1e3, alpha_collimate_mrad=ac * 1e3,
                         sigma_required=sig_req, sigma_required_max=float(sig_req.max()),
                         dalpha_dT_urad_per_K=dadT * 1e6,
                         shadow_dX_per_K_um_at_L66=dadT * 66.0 * 1e3,
                         pupil_lit=lit, centroid_x=cx, centroid_z=cz, signal_rel=sig / sig.max(),
                         led_decenter_0p5_centroid_x=cx_d, aperture_decenter_0p1_lit=lit_a,
                         aperture_decenter_0p1_centroid_x=cx_a,
                         aperture_decenter_0p1_beam_tilt_urad=(ad - am) * 1e6,
                         aperture_decenter_0p1_beam_tilt_z_urad=adz * 1e6,
                         uniformity_minmax=float(sig.min() / sig.max()))
        # fill margin: minimum lit fraction of the stop over the field vs width and decentre
        margin = []
        for ax_w in (2.7, 3.0, 3.2, 3.6):
            for ddx in (0.0, 0.2, 0.3, 0.45, 0.6):
                cfm = dict(cfg, source=dict(cfg["source"], ax=ax_w, az=AZ))
                Tq = txm.Transmitter(cfm, pert={"source": {"dx": ddx}}, source_shift=s_mat)
                litq, cxq, _, _ = pupil_fill(S, Tq, X, nst=15)
                margin.append(dict(ax=ax_w, sigma_x=ax_w / (2 * NA * 150.0), dx=ddx,
                                   min_lit=float(litq.min()),
                                   max_centroid_urad=float(np.max(np.abs(cxq)) * NA * 1e6)))
        res[kind]["fill_margin"] = margin
        # Z decentre of the chosen aperture
        Tz = txm.Transmitter(cfg, pert={"source": {"dz": 0.9}}, source_shift=s_mat)
        res[kind]["dz0p9_min_lit"] = float(pupil_fill(S, Tz, X, nst=15)[0].min())
        res[kind]["aperture_mm"] = [AX, AZ]
        res[kind]["source_plane_y_mm"] = float(Tm.sys.surfaces[-1].origin[1])
        lab = "K9 PCX f150" if kind == "lens" else "PMMA Fresnel f150, 0.5 mm pitch"
        axs[0, 0].plot(X, ac * 1e3, color=col, label=f"{lab}: collimate (shift {s_col:+.2f} mm)")
        axs[0, 0].plot(X, am * 1e3, color=col, ls="--", label=f"{lab}: match receiver (shift {s_mat:+.2f} mm)")
        if kind == "fresnel":
            axs[0, 0].plot(Xf, acf * 1e3, color=col, lw=0.3, alpha=0.5)
        axs[0, 1].plot(X, sig_req, color=col, label=lab)
        axs[1, 0].plot(X, sig / sig.max(), color=col, label=lab + f" ({AX}x{AZ} mm)")
        axs[1, 0].plot(X, sig15 / sig15.max(), color=col, ls=":", label=lab + " (sigma=1.5, v0.1)")
        axs[1, 1].plot(X, cx15 * NA * 1e6, color=col, ls=":", lw=0.8, label=lab + ": sigma=1.5 (v0.1)")
        axs[1, 1].plot(X, cx * NA * 1e6, color=col, lw=1.5, label=lab + f": {AX} mm nominal")
        axs[1, 1].plot(X, cx_d * NA * 1e6, color=col, ls="--", label=lab + ": LED decentred 0.5 mm")
        axs[1, 1].plot(X, cx_a * NA * 1e6, color=col, ls="-.", label=lab + ": stencil decentred 0.1 mm")
        print(kind, {k: (np.round(v, 4) if np.isscalar(v) else None) for k, v in res[kind].items()})
    axs[0, 0].plot(X, thR * 1e3, color=C["black"], lw=1, label="receiver chief angle theta_R")
    axs[0, 0].set_ylabel("beam angle alpha_T at Y=0 (mrad)")
    axs[0, 0].legend(fontsize=6)
    axs[0, 1].axhline(3.56, color=C["grey"], ls="--", lw=1)
    axs[0, 1].annotate("chosen sigma_x = 3.6 (stencil 3.2 mm)", (X[0], 3.45), fontsize=7)
    axs[0, 1].axhline(1.5, color=C["red"], ls=":", lw=1)
    axs[0, 1].annotate("v0.1 sigma = 1.5", (X[0], 1.42), fontsize=7, color=C["red"])
    axs[1, 1].set_yscale("symlog", linthresh=10)
    axs[0, 1].set_ylabel("sigma needed to fill the stop: 1 + |alpha_T - theta_R|/NA")
    axs[0, 1].legend(fontsize=7)
    axs[1, 0].set_ylabel("relative sensor signal (flat field)")
    axs[1, 0].legend(fontsize=7)
    axs[1, 1].set_ylabel("effective telecentricity shift (urad)\n= pupil-illumination centroid x NA")
    axs[1, 1].legend(fontsize=6)
    for a in axs.ravel():
        a.set_xlabel("X (mm)")
    fig.suptitle("Transmitter: collimation, match to the receiver, fill factor and uniformity (prediction)", fontsize=10)
    fig.tight_layout()
    savefig(fig, "transmitter.png")
    save_json(res, "transmitter.json")
    return res


if __name__ == "__main__":
    main()
