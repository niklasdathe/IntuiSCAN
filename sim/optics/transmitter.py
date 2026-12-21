"""Transmitter (LED + diffuser + stencil source aperture + collimator) and the bare
shadow receiver (option 1).

The transmitter is modelled in REVERSE (from the object plane back to the source
plane, axis along -Y): by reciprocity the set of object-space directions that carry
light to an object point is the set of reversed rays that land inside the source
aperture.  The collimator therefore appears as "convex toward the object", exactly
like L1 of the receiver, and the source aperture sits at its back focal plane.

Reverse frame: local x = +X, local y = +Z, local z = -Y (right-handed).
"""
from __future__ import annotations

import copy
import numpy as np

from . import raytrace as rt
from . import materials as mat
from .receiver import pv, _p
from .designs import lens_surfaces, paraxial_of

R_REV = np.array([[1.0, 0, 0], [0, 0, -1.0], [0, 1.0, 0]])   # columns: X, Z, -Y

TX_DESIGN = {
    "lam_um": 0.525,
    "X_axis": 25.0,
    "window": {"y": 62.0, "t": 2.0, "material": "K9", "half": (38.0, 10.0)},
    "collimator": {"kind": "pcx", "f": 150.0, "D": 75.0, "CA": 72.0, "tc": 12.7,
                   "orient": "convex_object", "material": "K9", "y": 70.0},
    "fresnel": {"f": 150.0, "pitch": 0.5, "t": 2.0, "half": (40.0, 5.0), "cyl": False,
                "material": "PMMA", "y": 70.0},
    "type": "lens",                     # lens | fresnel
    "source": {"ax": 3.2, "az": 2.7, "shift": None,
               "led_gap_mm": 5.0, "diffuser_blur_mm": 2.0},
}

# Calculated source shifts (mm, + = further from the collimator) for the two uses:
# 'match' minimises max |alpha_T - theta_R| against the baseline receiver
# (by mirror symmetry of identical lenses alpha_T = -theta_R, so the mismatch stays 2 theta_R),
# 'collimate' minimises max |alpha_T| (bare shadow).  See studies/transmitter_study.py.
# v0.2 values (calculated by studies/transmitter_study.py: CT 12.7, 527 nm, axis X=23.5, L1 at its front focus)
TX_SHIFT_CACHE = {("lens", "match"): -3.9640, ("lens", "collimate"): -4.4526,
                  ("fresnel", "match"): 1.4632, ("fresnel", "collimate"): -0.0870}


def tx_cfg(params=None, kind="lens"):
    c = copy.deepcopy(TX_DESIGN)
    c["type"] = kind
    if params:
        c["lam_um"] = pv(params, "source", "wavelength_nm", 525) * 1e-3
        c["X_axis"] = float(pv(params, "receiver", "optical_axis_X_mm", 25.0))
        c["collimator"]["f"] = float(pv(params, "collimator", "focal_mm", 150.0))
        c["collimator"]["CA"] = float(pv(params, "collimator", "clear_aperture_mm", 72.0))
        c["collimator"]["tc"] = float(pv(params, "collimator", "center_thickness_mm", 12.7))
        c["collimator"]["y"] = -float(pv(params, "collimator", "y_mm", -70.0))
        c["source"]["ax"] = float(pv(params, "source", "aperture_x_mm", 3.2))
        c["source"]["az"] = float(pv(params, "source", "aperture_z_mm", 2.7))
        # TLS-mini additions (optional keys; absent in tls1.yaml)
        for k_yaml, k_cfg in (("kind", "kind"), ("orient", "orient")):
            if pv(params, "collimator", k_yaml) is not None:
                c["collimator"][k_cfg] = str(pv(params, "collimator", k_yaml))
        if pv(params, "collimator", "R_mm") is not None:
            c["collimator"]["R"] = float(pv(params, "collimator", "R_mm"))
        if pv(params, "source", "shift_mm") is not None:
            c["source"]["shift"] = float(pv(params, "source", "shift_mm"))
        if pv(params, "object", "clearance_window_y_mm") is not None:
            c["window"]["y"] = float(pv(params, "object", "clearance_window_y_mm"))
        if pv(params, "receiver", "window_half_mm") is not None:
            c["window"]["half"] = tuple(float(x) for x in pv(params, "receiver", "window_half_mm"))
    return c


def fresnel_normals(f_back, t, n_design, pitch, cyl, alpha=0.0, dT=0.0):
    """Facet normals of a flat-facet Fresnel collimator (grooves toward the collimated
    side).  Each facet's normal is the exact one for its centre radius rc: a collimated
    ray at rc refracts into the plate (Snell, vector form: normal || n d2 - d1),
    crosses the thickness t, refracts at the flat back and reaches the axis at f_back.
    Thermal expansion scales the facet pattern by (1 + alpha dT)."""
    def solve_theta2(r):
        # r - t tan(th2) - f_back tan(asin(n sin th2)) = 0, monotonic in th2
        lo = np.zeros_like(r)
        hi = np.full_like(r, np.arcsin(0.999 / n_design))
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            s3 = np.clip(n_design * np.sin(mid), -0.999999, 0.999999)
            g = r - t * np.tan(mid) - f_back * np.tan(np.arcsin(s3))
            lo = np.where(g > 0, mid, lo)
            hi = np.where(g > 0, hi, mid)
        return 0.5 * (lo + hi)

    def fn(q):
        sc = 1 + alpha * dT
        x, y = q[:, 0] / sc, q[:, 1] / sc
        if cyl:
            r = np.abs(x)
            ex, ey = np.sign(x), np.zeros_like(x)
        else:
            r = np.hypot(x, y)
            rr = np.where(r > 0, r, 1.0)
            ex, ey = x / rr, y / rr
        rc = (np.floor(r / pitch) + 0.5) * pitch
        th2 = solve_theta2(rc)
        d2 = np.stack([-np.sin(th2) * ex, -np.sin(th2) * ey, np.cos(th2)], 1)
        d1 = np.array([0.0, 0.0, 1.0])
        nv = n_design * d2 - d1[None]
        return nv / np.linalg.norm(nv, axis=1, keepdims=True)
    return fn


def build_transmitter(cfg, pert=None, dT=0.0, source_shift=None, use="match"):
    """Reverse-traced transmitter: object plane -> window -> collimator -> source plane."""
    pert = pert or {}
    lam = cfg["lam_um"]
    T = 20.0 + dT
    a_s = mat.MOUNTS["aluminium_6060"]
    Xa = cfg["X_axis"]
    lay = rt.Layout([Xa, 0.0, 0.0], R_REV)
    w = cfg["window"]
    sc = lambda g: g * (1 + a_s * dT)
    lay.add(sc(w["y"]), "twindow1", material=mat.get(w["material"]), T_C=T, aperture=("rect",) + tuple(w["half"]))
    lay.add(w["t"], "twindow2", material=mat.AIR)
    if cfg["type"] == "lens":
        col = cfg["collimator"]
        surfs = lens_surfaces(col, T, pert, "CL")
        lay.advance(sc(col["y"] - w["y"] - w["t"]) + _p(pert, "CL", "dy"))
        o0 = lay.o.copy()
        z = 0.0
        dx, dz = _p(pert, "CL", "dx"), _p(pert, "CL", "dz")
        for k, (g, kw) in enumerate(surfs):
            z += g
            lay.surfaces.append(rt.Surface(name=f"CL.{k + 1}", origin=o0 + lay.R @ np.array([dx, dz, z]),
                                           R=lay.R.copy(), **kw))
        lay.o = o0 + lay.R[:, 2] * z
        _, bfl = paraxial_of(lens_surfaces(col, 20.0, None, "CL"), lam)
    else:
        fr = cfg["fresnel"]
        m = mat.get(fr["material"])
        n_d = float(m.n(lam, 20.0))
        lay.advance(sc(fr["y"] - w["y"] - w["t"]))
        t = fr["t"] * (1 + m.alpha_per_K * dT)
        fb = fr["f"] - fr["t"] / n_d
        lay.surfaces.append(rt.Surface(name="FR.facets", origin=lay.o.copy(), R=lay.R.copy(),
                                       material=m, T_C=T, aperture=("rect",) + tuple(fr["half"]),
                                       normal_fn=fresnel_normals(fb, fr["t"], n_d, fr["pitch"], fr["cyl"],
                                                                 m.alpha_per_K, dT)))
        lay.add(t, "FR.back", material=mat.AIR)
        bfl = fb
    if source_shift is None:
        source_shift = cfg["source"]["shift"]
        if source_shift is None:
            source_shift = TX_SHIFT_CACHE.get((cfg["type"], use), 0.0)
    src = cfg["source"]
    lay.add(sc(bfl + source_shift) + _p(pert, "source", "dy"), "source",
            decenter=(_p(pert, "source", "dx"), _p(pert, "source", "dz"), 0.0),
            aperture=("rect", src["ax"] / 2, src["az"] / 2), is_stop=True)
    return dict(system=rt.OpticalSystem(lay.surfaces, lam, name="tx-" + cfg["type"]),
                bfl=bfl, source_shift=source_shift)


class Transmitter:
    def __init__(self, cfg, pert=None, dT=0.0, source_shift=None, use="match"):
        self.cfg = cfg
        self.pert = pert or {}
        b = build_transmitter(cfg, pert, dT, source_shift, use)
        self.sys = b["system"]
        self.i_src = len(self.sys.surfaces) - 1
        self.b = b

    def beam_slope(self, x, y=0.0, z=0.0):
        """Forward (+Y) slope dX/dY and dZ/dY of the ray from the source-aperture centre
        through object point (x, y, z)."""
        x, y, z = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float), np.asarray(z, float))
        P0 = np.stack([x.ravel(), y.ravel(), z.ravel()], 1)
        D = self.sys.aim(P0, np.zeros((len(P0), 2)), self.i_src)
        Df = -D
        return (Df[:, 0] / Df[:, 1]).reshape(x.shape), (Df[:, 2] / Df[:, 1]).reshape(x.shape)

    def source_hit(self, P0, Df):
        """Where reversed rays (object point P0, forward direction Df) land on the source
        plane (local x ~ X, local y ~ Z), Fresnel transmittance, alive (clipped)."""
        r = self.sys.trace(rt.Rays.make(P0, -Df), clip=True)
        q, _ = self.sys.surfaces[self.i_src].to_local(r.P, r.D)
        return q[:, :2], r.T, r.alive

    def radiance(self, q, led_dx=0.0, led_dz=0.0):
        """Relative radiance of the diffuser behind the stencil at source-plane points q.
        Model [assumed]: Lambertian LED die at led_gap behind a thin diffuser,
        irradiance (1 + r^2/d^2)^-2 (inverse square x cos^... of a Lambertian point
        emitter, e.g. Ryer, Light Measurement Handbook), blurred by the diffuser:
        d_eff^2 = d^2 + blur^2."""
        s = self.cfg["source"]
        d2 = s["led_gap_mm"] ** 2 + s["diffuser_blur_mm"] ** 2
        r2 = (q[:, 0] - led_dx) ** 2 + (q[:, 1] - led_dz) ** 2
        return (1 + r2 / d2) ** -2

    def irradiance(self, x, h=1e-4):
        """Relative object-plane irradiance E(X) at Y = 0 for uniform source radiance:
        E ~ T * Omega, Omega = A_src / |det d(q_src)/d(slopes)| (small-aperture limit)."""
        x = np.asarray(x, float)
        P0 = np.stack([x, 0 * x, 0 * x], 1)
        D = self.sys.aim(P0, np.zeros((len(P0), 2)), self.i_src)
        S0 = self.sys.surfaces[0]
        ax, e1, e2 = S0.R[:, 2], S0.R[:, 0], S0.R[:, 1]
        a = np.stack([D @ e1 / (D @ ax), D @ e2 / (D @ ax)], 1)

        def q_of(a):
            Dd = ax[None] + a[:, :1] * e1[None] + a[:, 1:2] * e2[None]
            Dd /= np.linalg.norm(Dd, axis=1, keepdims=True)
            r = self.sys.trace(rt.Rays.make(P0, Dd), clip=False)
            q, _ = self.sys.surfaces[self.i_src].to_local(r.P, r.D)
            return q[:, :2], r.T, Dd
        q0, T0, D0 = q_of(a)
        qx, _, _ = q_of(a + [h, 0])
        qz, _, _ = q_of(a + [0, h])
        J = np.stack([(qx - q0) / h, (qz - q0) / h], 2)
        detJ = np.abs(np.linalg.det(J))
        # solid angle per unit slope area: dOmega = cos^3(theta) da1 da2  (slopes)
        cos_t = np.abs(D0 @ ax)
        # Lambertian source radiance is uniform; projected source cos factor:
        # the ray leaves the source plane at angle phi -> cos(phi)
        r = self.sys.trace(rt.Rays.make(P0, D0), clip=False)
        Rs = self.sys.surfaces[self.i_src].R
        cos_src = np.abs(r.D @ Rs[:, 2])
        return T0 * cos_t ** 3 / detJ * cos_src


class ShadowReceiver:
    """Option 1: bare shadow on a line sensor directly behind the receiver window.

    The geometric shadow of an edge point (x, y, z) lies on the illumination ray from the
    source-aperture centre through it; the sensor plane is at Y = y_sensor.  The Fresnel
    knife-edge pattern scales with sqrt(lambda L), L = y_sensor - y (Born & Wolf,
    Principles of Optics, 7th ed., 8.7.3; the geometric edge sits at 1/4 of the
    unobstructed intensity)."""

    model = "trace"

    def __init__(self, params=None, perturbation=None, sensor="TCD1703C", y_sensor=66.0,
                 tx=None, X_center=None):
        self.cfg = tx_cfg(params, "lens") if tx is None else tx
        self.tx = Transmitter(self.cfg, perturbation, use="collimate")
        # sensors [sourced: Toshiba datasheets TCD1703C 7500 px x 7 um; TCD1304DG 3648 x 8 um]
        self.sensor = sensor
        self.pitch, self.npx = {"TCD1703C": (0.007, 7500), "TCD1304DG": (0.008, 3648)}[sensor]
        self.y_sensor = y_sensor
        self.Xc = self.cfg["X_axis"] if X_center is None else X_center
        self.lam = self.cfg["lam_um"]

    def map(self, x_obj_mm, y_obj_mm=0.0, z_obj_mm=0.0):
        x, y, z = np.broadcast_arrays(np.asarray(x_obj_mm, float), np.asarray(y_obj_mm, float),
                                      np.asarray(z_obj_mm, float))
        sx, sz = self.tx.beam_slope(x, y, z)
        L = self.y_sensor - y
        u = (x + sx * L) - self.Xc
        return dict(u_mm=u, u_px=u / self.pitch + (self.npx - 1) / 2, chief_angle_rad=sx,
                    chief_angle_z_rad=sz, fresnel_scale_mm=np.sqrt(self.lam * 1e-3 * L),
                    magnification=np.ones_like(u), valid=np.abs(u) <= self.npx * self.pitch / 2)
