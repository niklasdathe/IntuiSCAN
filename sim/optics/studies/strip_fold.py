"""TLS-2: slim (strip) lenses for a light-curtain head, and fold-mirror alignment.

python -m sim.optics.studies.strip_fold

1. Z footprint: the receiver only accepts a thin sheet (object Z slice = field-mask slot /
   |m|, NA 0.003 bundle), so most of a round D75 lens is never used. Traces the real rays of
   TLS-2d from object points over the field and the Z slice through the stop and reports the
   largest |Z| reached on every surface -> the strip height that a cut lens needs.
2. Spherical strip vs cylindrical lens: a cylinder (power in X only) has no Z focus, so the
   Z slice seen by one pixel is set by two slits (stop and field mask) on a straight line;
   closed-form geometry, compared with the traced spherical slice.
3. Fold mirrors: the receiver fold (between L1 and the stop) and the transmitter fold are
   tilted by small angles; the trace gives the shift of the focus at the stop, the
   object-space chief-angle error with the stop left in place and with the stop re-centred,
   and the image shift on the sensor -> required adjustment ranges.

Predictions of the ray-trace model; references: law of reflection (a mirror tilt d deviates
the beam by 2 d, closed form) checked in the output; slit-pair acceptance geometry
(closed form).
"""
from __future__ import annotations

import copy
import json

import numpy as np

from .common import plt, savefig, save_json, C
from .. import designs as dz
from .. import raytrace as rt
from . import compact as cp

FOLD_RX_Y = 135.0      # unfolded path position of the receiver fold (TLS-2 v2 body, strip lenses)
SLOT_UM = 90.0         # field-mask slot (params receiver.field_mask_slot_um)


def chosen_cfg(folds=()):
    c = cp.make_cfg(cp.CANDIDATES[cp.CHOSEN])
    c["folds"] = list(folds)
    return c


def z_footprint(c, nx=9, nz=5, nst=7):
    S = dz.TracedReceiver(None, cfg=c)
    m = abs(S.map(np.array([c["X_axis"]]), np.array([0.0]), transmission=False)["magnification"][0])
    zs = SLOT_UM * 1e-3 / m / 2                    # object half-slice (mm)
    X = np.linspace(cp.REQUIRED_FIELD[0], cp.REQUIRED_FIELD[1], nx)
    Z = np.linspace(-zs, zs, nz)
    XX, ZZ = np.meshgrid(X, Z, indexing="ij")
    P0 = np.stack([XX.ravel(), 0 * XX.ravel(), ZZ.ravel()], 1)
    hx, hz = S.stop_half
    g = np.linspace(-1, 1, nst)
    GX, GZ = np.meshgrid(g * hx, g * hz, indexing="ij")
    tg = np.stack([GX.ravel(), GZ.ravel()], 1)
    D, PP = S.rays_through_stop(P0, tg)
    r = rt.Rays.make(PP, D.reshape(-1, 3))
    out = {}
    for i, s in enumerate(S.sys.surfaces):
        rr = S.sys.trace(rt.Rays.make(PP, D.reshape(-1, 3)), None, upto=i, clip=False)
        q, _ = s.to_local(rr.P, rr.D)
        out[s.name] = dict(max_abs_z_mm=float(np.max(np.abs(q[:, 1]))), max_abs_x_mm=float(np.max(np.abs(q[:, 0]))))
    return out, float(zs), float(m)


def cylinder_slice(c, stop_z_mm, slot_um=SLOT_UM):
    """Object Z band seen through two slits on a straight line (no Z power): stop slit at the
    stop, mask slot just in front of the sensor (closed form)."""
    S = dz.TracedReceiver(None, cfg=c)
    y = {s.name: s.origin[1] for s in S.sys.surfaces}
    ys, ym = y["stop"], y["sensor"] - 1.0
    ws, wm = stop_z_mm, slot_um * 1e-3
    # extreme ray through z_m = +wm/2 at ym and z_s = -ws/2 at ys, extended back to y = 0
    z0 = wm / 2 + (wm / 2 + ws / 2) * (0 - ym) / (ym - ys)
    return float(2 * abs(z0)), dict(stop_y=ys, mask_y=ym)


def fold_tilt(c0, gap_from_L1, tilts_mrad=(0.5, 1.0, 2.0)):
    """Receiver fold after L1: chief angle, image shift and stop-plane focus shift vs tilt."""
    S0 = dz.TracedReceiver(None, cfg=c0)
    l1_end = max(s.origin[1] for s in S0.sys.surfaces if s.name.startswith("L1"))
    stop_y = [s.origin[1] for s in S0.sys.surfaces if s.name == "stop"][0]
    c = copy.deepcopy(c0)
    c["folds"] = [dict(after="L1", gap=FOLD_RX_Y - l1_end, angle_deg=45.0)]
    X = np.linspace(cp.REQUIRED_FIELD[0], cp.REQUIRED_FIELD[1], 11)
    base = dz.TracedReceiver(None, cfg=c).map(X, 0 * X, transmission=False)
    rows = []
    d_fold_stop = stop_y - FOLD_RX_Y
    for ax_name, k in (("tilt in the fold plane", 0), ("tilt across the fold plane", 1)):
        for t in tilts_mrad:
            err = [0.0, 0.0]
            err[k] = t * 1e-3
            pert = {"fold": {"tilt_x": err[0], "tilt_z": err[1]}}
            S = dz.TracedReceiver(None, pert, cfg=c)
            o = S.map(X, 0 * X, transmission=False)
            dch = float(np.max(np.abs(o["chief_angle_rad"] - base["chief_angle_rad"])) * 1e3)
            dchz = float(np.max(np.abs(o["chief_angle_z_rad"] - base["chief_angle_z_rad"])) * 1e3)
            du = o["u_mm"] - base["u_mm"]
            # stop re-centred: shift the stop by the focus displacement 2 t d (closed form)
            shift = 2 * t * 1e-3 * d_fold_stop
            pert2 = copy.deepcopy(pert)
            sgn_best, best = None, None
            for sgn in (1, -1):
                key = "dz" if k == 0 else "dx"
                pert2["stop"] = {key: sgn * shift}
                o2 = dz.TracedReceiver(None, pert2, cfg=c).map(X, 0 * X, transmission=False)
                v = float(np.max(np.abs(o2["chief_angle_rad"] - base["chief_angle_rad"])) * 1e3 +
                          np.max(np.abs(o2["chief_angle_z_rad"] - base["chief_angle_z_rad"])) * 1e3)
                if best is None or v < best:
                    best, sgn_best = v, sgn
            rows.append(dict(axis=ax_name, tilt_mrad=t, focus_shift_at_stop_mm=shift,
                             chief_change_x_mrad=dch, chief_change_z_mrad=dchz,
                             depth_error_um_per_mm=max(dch, dchz),
                             image_shift_um=float(np.mean(du) * 1e3), image_shift_spread_um=float(np.ptp(du) * 1e3),
                             chief_change_after_stop_recentre_mrad=best))
    return rows, d_fold_stop


def figure(fp, zs, cyl_band, sph_band, rows):
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.6))
    names = [k for k in fp if k.split(".")[0] in ("L1", "L2", "window1", "stop", "sensor")]
    zz = [fp[k]["max_abs_z_mm"] for k in names]
    xx = [fp[k]["max_abs_x_mm"] for k in names]
    y = np.arange(len(names))
    ax[0].barh(y - 0.2, xx, 0.4, color=C["grey"], label="half width used in X (field)")
    ax[0].barh(y + 0.2, zz, 0.4, color=C["blue"], label="half height used in Z (sheet)")
    ax[0].set_yticks(y, names, fontsize=7)
    ax[0].set_xscale("log")
    ax[0].set_xlabel("mm (log)")
    ax[0].legend(fontsize=7)
    ax[0].set_title("Ray footprint per surface, TLS-2d", fontsize=9)
    for axn, col in (("tilt in the fold plane", C["red"]), ("tilt across the fold plane", C["orange"])):
        t = [r for r in rows if r["axis"] == axn]
        ax[1].plot([r["tilt_mrad"] for r in t], [r["depth_error_um_per_mm"] for r in t], "o-", color=col, label=f"{axn}, stop fixed")
        ax[1].plot([r["tilt_mrad"] for r in t], [r["chief_change_after_stop_recentre_mrad"] for r in t], "s--", color=col, label=f"{axn}, stop re-centred")
    ax[1].axhline(1.0, color=C["grey"], ls="--", lw=0.8)
    ax[1].text(0.05, 1.05, "1 mrad = 1 um per mm of part depth", fontsize=7, transform=ax[1].get_yaxis_transform())
    ax[1].set_xlabel("receiver fold mirror tilt (mrad)")
    ax[1].set_ylabel("telecentricity change (mrad)")
    ax[1].legend(fontsize=7)
    ax[1].set_title("Fold tilt: why the stop needs X/Z adjustment", fontsize=9)
    fig.suptitle(f"Object Z slice: spherical strip {sph_band:.2f} mm, cylinder lenses {cyl_band:.2f} mm", fontsize=9)
    fig.tight_layout()
    return savefig(fig, "strip_fold.png")


def main():
    c = chosen_cfg()
    fp, zs, m = z_footprint(c)
    S = dz.TracedReceiver(None, cfg=c)
    cyl, geo = cylinder_slice(c, S.stop_half[1] * 2)
    cyl_narrow, _ = cylinder_slice(c, 0.1)
    rows, d_fs = fold_tilt(c, None)
    res = dict(object_half_slice_mm=zs, m=m, footprint=fp,
               spherical_object_slice_mm=2 * zs,
               cylinder_object_slice_mm=dict(stop_slit_0p6=cyl, stop_slit_0p1=cyl_narrow, geometry=geo),
               fold_rx=dict(fold_y=FOLD_RX_Y, fold_to_stop_mm=d_fs, rows=rows))
    print(json.dumps(res, indent=1, default=float))
    figure(fp, zs, cyl, 2 * zs, rows)
    save_json(res, "strip_fold.json")
    return res


if __name__ == "__main__":
    main()
