"""Receiver options and transmitter of IntuiSCAN TLS-1, built for the ray tracer.

All prescriptions are catalogue-type parts (focal lengths are parameters; the sourcing
workstream confirms which exist).  Radii are derived from the catalogue focal length,
which vendors specify at the d-line (587.6 nm) for "K9"/N-BK7 [assumed convention,
as Thorlabs/Edmund do].  Centre thicknesses are typical values for the diameter/focal
length [assumed]; they enter the BFL and are varied in the tolerance analysis.

Frames: global X radial, Y along the optical path (object plane Y = 0), Z along the
spindle.  The unfolded receiver axis runs along +Y through X = X_axis (25 mm).  Local
surface frames: x = global X, y = -Z, z = +Y (right-handed).
"""
from __future__ import annotations

import copy
import numpy as np

from . import raytrace as rt
from . import materials as mat
from .receiver import pv, _p

LAM_D = 0.5875618
R_BASE = np.array([[1.0, 0, 0], [0, 0, 1.0], [0, -1.0, 0]])   # columns: X, -Z, +Y
ALPHA_SI = 2.6e-6     # silicon CTE at 300 K (Okada & Tokumaru, J. Appl. Phys. 56, 314 (1984)) [sourced]

# ------------------------------------------------------------------ default prescription

DESIGN = {
    "lam_um": 0.525,
    "X_axis": 25.0,
    "field_h": 29.184,              # half field: 3648 px * 8 um / 0.5 / 2 [calculated]
    "window": {"y": 62.0, "t": 2.0, "material": "K9", "half": (38.0, 10.0)},  # assumed float/BK7 plate
    # L1 / collimator: Edmund #45-369 N-BK7 D75 EFL150 (sourced, docs/bom/bom.md); CT 12.7 mm
    # from the same-prescription Thorlabs LA1002 (sourced via docs/bom, Edmund CT to confirm).
    "L1": {"kind": "pcx", "f": 150.0, "D": 75.0, "CA": 72.0, "tc": 12.7,
           "orient": "convex_object", "material": "K9", "y": 149.1,
           "pair_gap": 2.0, "conic": None},   # y: object at the L1 front focal plane (sec. 6)
    "stop": {"shift": None},         # None -> use the optimised value (see optimise_stop)
    # L2 = two K9 plano-convex D50 f150 with the convex sides facing (gap 1 mm),
    # effective f ~ 75 mm; chosen over a single PCX f75 (#45-245) or f80 (#33-382)
    # because a single singlet with the stop at its front focus has a tangential field
    # curvature of ~33 mm (f75) at the field edge vs ~7 mm for the pair, i.e. 0.73 vs
    # 0.14 waves of field-edge defocus (calculated, docs/optics/design.md section 3).
    # CT 5.0 mm assumed (Edmund D50 f150 CT not read).
    "L2": {"kind": "pcx_pair", "f": 75.0, "D": 50.0, "CA": 46.0, "tc": 5.0,
           "orient": "facing", "pair_gap": 1.0, "material": "K9", "shift": -6.0},
    # L2 shift -6: L2 moved 6 mm toward the stop, its front focal point 1.0 mm before the
    # stop -> image-space chief angle 3.6 mrad (21.8 at 0) [calculated, design.md sec. 3]
    "objtel": {"f2": 60.0, "gap": 1.0},
    "nontel": {"f": 50.0, "y_lens": 150.0},
    "folds": [],                     # list of dict(after="L1", gap=..., angle_deg=45)
    "sensor": {"shift": None},       # None -> cached focus-balance value (calculated)
    # struct: material of the axial spacings (rail); mount: material of the holders that
    # carry every element's centre at mount_ref_mm above the rail datum along X
    # (the radial direction is machine vertical, baseline.md sec. 2) [assumed 40 mm].
    "thermal": {"struct": "aluminium_6060", "mount": "PETG", "mount_ref_mm": 40.0},
    # Build-time alignment (compensators), docs/optics/design.md sec. 7:
    #  stop_to_focus: the stop is set at the ACTUAL back focus of the L1 that was bought
    #    (telecentricity nulling with a pin moved in Y), error = stop.dy;
    #  L2_to_stop: L2 is set at its actual front focal distance from the stop, error L2.dy;
    #  sensor: focused by edge slope (always compensated), error = sensor.dy.
    "align": {"stop_to_focus": True, "L2_to_stop": True},
}

# Stop shifts (mm, + = away from L1) that minimise the peak object-space chief-ray
# angle over the field for the K9 singlet / pair, calculated by optimise_stop() and
# cached here (regenerate with designs.compute_nominal(cfg)).
# key: (option, L1 kind, L1 orient, L1 material, L2 kind, L2 orient) -> (stop shift, sensor shift)
NOMINAL_CACHE = {
    # v0.2 prescription (L1 CT 12.7, L2 = 2 x D50 f150 facing, 527 nm)
    ("bitelecentric", "pcx", "convex_object", "K9", "pcx_pair", "facing", 0.003, 70.0, 0.0): (-4.9038, -3.7463),
    ("objtelecentric", "pcx", "convex_object", "K9", "pcx_pair", "facing", 0.003, 70.0, 0.0): (-4.9038, -4.7199),
    ("nontelecentric", "pcx", "convex_object", "K9", "pcx_pair", "facing", 0.003, 70.0, 0.0): (0.0, 0.0053),
    # v0.2 baseline layout: object at the L1 front focal plane (L1 vertex at Y = 149.1)
    ("bitelecentric", "pcx", "convex_object", "K9", "pcx_pair", "facing", 0.003, 149.1, 0.0): (-4.9754, -6.4070),
    ("bitelecentric", "pcx", "convex_object", "K9", "pcx_pair", "facing", 0.003, 149.1, -6.0): (-4.9754, -6.2900),
    ("objtelecentric", "pcx", "convex_object", "K9", "pcx_pair", "facing", 0.003, 149.1, -6.0): (-4.9754, -5.5148),
    ("nontelecentric", "pcx", "convex_object", "K9", "pcx_pair", "facing", 0.003, 149.1, -6.0): (0.0, 0.0053),
}


def _key(cfg):
    return (cfg["option"], cfg["L1"]["kind"], cfg["L1"]["orient"], cfg["L1"]["material"],
            cfg["L2"]["kind"], cfg["L2"]["orient"], round(cfg["NA"], 5), round(cfg["L1"]["y"], 1),
            round(cfg["L2"].get("shift", 0.0), 2))


def compute_nominal(cfg, n=21):
    """Calculate the stop shift (minimax object-space telecentricity) and the sensor
    shift (minimax |W020| over the field, tangential and sagittal) for cfg."""
    c = copy.deepcopy(cfg)
    if c["option"] in ("bitelecentric", "objtelecentric"):
        st, _ = optimise_stop(c, n=n)
    else:
        st = 0.0
    c["stop"]["shift"] = st
    c["sensor"]["shift"] = 0.0
    x = c["X_axis"] + np.linspace(-c["field_h"], c["field_h"], 9)
    shift = 0.0
    for _ in range(3):
        c["sensor"]["shift"] = shift
        S = TracedReceiver(None, cfg=c, stop_shift=st)
        o = S.map(x, 0 * x, transmission=False)
        W = np.concatenate([o["defocus_waves"], o["defocus_sag_waves"]])
        mid = 0.5 * (W.max() + W.min())
        # moving the sensor by +dz away from the lens adds -dz*NA_img^2/(2 lam) waves
        NAi = c["NA"] / abs(o["magnification"][4])
        shift += mid * 2 * c["lam_um"] * 1e-3 / NAi ** 2
    return float(st), float(shift)


def material(name):
    return mat.get(name)


def lens_surfaces(spec, T_C=20.0, pert=None, el="L1"):
    """Return a list of (gap_before, Surface kwargs) for a lens; first gap = 0.

    spec kinds: pcx (orient convex_object / flat_object / convex_stop / flat_stop),
    biconvex, pcx_pair, asphere (plano-convex, convex conic k = -n^2 toward the stop),
    ideal."""
    pert = pert or {}
    m = material(spec["material"])
    nd = float(m.n(LAM_D))
    a_l = m.alpha_per_K * (T_C - 20.0)
    f = spec["f"] * (1 + _p(pert, el, "f_rel"))
    tc = (spec["tc"] + _p(pert, el, "dt")) * (1 + a_l)
    dn = _p(pert, el, "dn")
    mm = _MatShift(m, dn) if dn else m
    ca = spec["CA"] / 2
    ap = ("circ", ca)
    form = pert.get(el, {}).get("form", {}) if pert else {}
    ripple = tuple(pert.get(el, {}).get("ripple", ())) if pert else ()
    kind = spec["kind"]
    out = []
    if kind == "pcx":
        R = f * (nd - 1) * (1 + a_l)
        convex_first = spec["orient"] in ("convex_object", "convex_source")
        if convex_first:
            out.append((0.0, dict(c=1 / R, material=mm, T_C=T_C, aperture=ap, form=form,
                                  form_rnorm=ca, k=spec.get("conic") or 0.0, ripple=ripple)))
            out.append((tc, dict(c=0.0, material=mat.AIR, aperture=ap)))
        else:
            out.append((0.0, dict(c=0.0, material=mm, T_C=T_C, aperture=ap, form=form, form_rnorm=ca)))
            out.append((tc, dict(c=-1 / R, material=mat.AIR, aperture=ap,
                                 k=spec.get("conic") or 0.0)))
    elif kind == "biconvex":
        R = 2 * f * (nd - 1) * (1 + a_l)        # thin-lens equiconvex
        out.append((0.0, dict(c=1 / R, material=mm, T_C=T_C, aperture=ap, form=form, form_rnorm=ca)))
        out.append((tc, dict(c=-1 / R, material=mat.AIR, aperture=ap)))
    elif kind == "pcx_pair":
        R = 2 * f * (nd - 1) * (1 + a_l)        # two PCX of focal 2f, convex toward object
        tc2 = tc
        g = spec.get("pair_gap", 2.0)
        # unequal pair: the second element has focal 2f * f_ratio_b and centre thickness
        # tc_b (docs/optics/short-path.md); the equal pair is f_ratio_b = 1
        rb = spec.get("f_ratio_b", 1.0)
        tcb = (spec.get("tc_b", spec["tc"]) + _p(pert, el, "dt")) * (1 + a_l)
        if spec.get("orient", "convex_object") in ("convex_object", "convex_first"):
            out.append((0.0, dict(c=1 / R, material=mm, T_C=T_C, aperture=ap, form=form, form_rnorm=ca)))
            out.append((tc2, dict(c=0.0, material=mat.AIR, aperture=ap)))
            out.append((g, dict(c=1 / (R * rb), material=mm, T_C=T_C, aperture=ap)))
            out.append((tcb, dict(c=0.0, material=mat.AIR, aperture=ap)))
        elif spec["orient"] == "facing":      # convex sides facing each other
            out.append((0.0, dict(c=0.0, material=mm, T_C=T_C, aperture=ap, form=form, form_rnorm=ca)))
            out.append((tc2, dict(c=-1 / R, material=mat.AIR, aperture=ap)))
            out.append((g, dict(c=1 / (R * rb), material=mm, T_C=T_C, aperture=ap)))
            out.append((tcb, dict(c=0.0, material=mat.AIR, aperture=ap)))
        else:                                  # flat first (flat toward the stop for L2)
            out.append((0.0, dict(c=0.0, material=mm, T_C=T_C, aperture=ap, form=form, form_rnorm=ca)))
            out.append((tc2, dict(c=-1 / R, material=mat.AIR, aperture=ap)))
            out.append((g, dict(c=0.0, material=mm, T_C=T_C, aperture=ap)))
            out.append((tcb, dict(c=-1 / (R * rb), material=mat.AIR, aperture=ap)))
    elif kind == "bcx_pair":
        # two thin-lens equiconvex singlets of focal 2f, air gap g (commodity "double
        # convex" magnifier lenses, docs/optics/compact.md); effective focal ~ f
        R = 4 * f * (nd - 1) * (1 + a_l)
        g = spec.get("pair_gap", 1.0)
        out.append((0.0, dict(c=1 / R, material=mm, T_C=T_C, aperture=ap, form=form, form_rnorm=ca)))
        out.append((tc, dict(c=-1 / R, material=mat.AIR, aperture=ap)))
        out.append((g, dict(c=1 / R, material=mm, T_C=T_C, aperture=ap)))
        out.append((tc, dict(c=-1 / R, material=mat.AIR, aperture=ap)))
    elif kind == "train":
        # any row of commodity singlets, object side first: elements = [(shape, f_mm, tc_mm)],
        # shape "bcx" (equiconvex), "cx" (plano-convex, convex to the object) or "px" (plano-
        # convex, flat to the object); gaps = air gaps between them (docs/optics/cheap-lenses.md)
        n0 = float(m.n(LAM_D))
        for i, (shape, fe, te) in enumerate(spec["elements"]):
            R = (2 if shape == "bcx" else 1) * fe * (1 + _p(pert, el, "f_rel")) * (n0 - 1) * (1 + a_l)
            c1, c2 = {"bcx": (1 / R, -1 / R), "cx": (1 / R, 0.0), "px": (0.0, -1 / R)}[shape]
            front = dict(c=c1, material=mm, T_C=T_C, aperture=ap)
            if i == 0:
                front.update(form=form, form_rnorm=ca)
            out.append((spec["gaps"][i - 1] if i else 0.0, front))
            out.append(((te + _p(pert, el, "dt")) * (1 + a_l), dict(c=c2, material=mat.AIR, aperture=ap)))
    elif kind == "asphere":
        n0 = float(m.n(LAM_D))
        R = f * (n0 - 1) * (1 + a_l)
        if spec.get("orient", "flat_first") in ("flat_first", "flat_object", "convex_stop"):
            out.append((0.0, dict(c=0.0, material=mm, T_C=T_C, aperture=ap, form=form, form_rnorm=ca)))
            out.append((tc, dict(c=-1 / R, k=-n0 ** 2, material=mat.AIR, aperture=ap)))
        else:   # conic first (L2: hyperbola toward the stop, flat toward the sensor)
            out.append((0.0, dict(c=1 / R, k=-n0 ** 2, material=mm, T_C=T_C, aperture=ap, form=form, form_rnorm=ca)))
            out.append((tc, dict(c=0.0, material=mat.AIR, aperture=ap)))
    elif kind == "ideal":
        out.append((0.0, dict(kind="ideal", f_ideal=f, c=0.0, material=mat.AIR, aperture=ap)))
    else:
        raise ValueError(kind)
    return out


class _MatShift(mat.Material):
    """Material with an index offset (index tolerance)."""

    def __init__(self, base, dn):
        object.__setattr__(self, "_base", base)
        object.__setattr__(self, "_dn", dn)
        for k in ("name", "kind", "coeffs", "alpha_per_K", "dndT_fn", "dndT_const", "source", "note"):
            object.__setattr__(self, k, getattr(base, k))

    def n(self, lam_um, T_C=20.0):
        return self._base.n(lam_um, T_C) + self._dn


def paraxial_of(surfs, lam):
    """EFL, BFL (from last vertex), FFL (from first vertex) of a list of lens surfaces
    by a real trace of paraxial-height rays."""
    lay = rt.Layout([0, 0, 0], np.eye(3))
    for gap, kw in surfs:
        lay.add(gap if lay.surfaces else 10.0, "s", **{k: v for k, v in kw.items() if k != "aperture"})
    sysm = rt.OpticalSystem(lay.surfaces, lam)
    z_last = lay.o[2]
    h = 1e-4
    r = sysm.trace(rt.Rays.make([[h, 0, 0]], [[0, 0, 1]]), lam)
    P, D = r.P[0], r.D[0]
    sl = D[0] / D[2]
    bfl = (P[2] - P[0] / sl) - z_last
    efl = -h / sl
    return efl, bfl


def ffl_of(surfs, lam):
    """Front focal distance (from the first vertex) by tracing the reversed lens."""
    rev = []
    n_s = len(surfs)
    gaps = [g for g, _ in surfs]
    for i in range(n_s):
        j = n_s - 1 - i
        kw = dict(surfs[j][1])
        kw.pop("aperture", None)
        kw["c"] = -kw.get("c", 0.0)
        kw["material"] = surfs[j - 1][1]["material"] if j > 0 else mat.AIR
        kw["T_C"] = surfs[j - 1][1].get("T_C", 20.0) if j > 0 else 20.0
        if "form" in kw:
            kw["form"] = {}
        gap = 0.0 if i == 0 else gaps[j + 1]
        rev.append((gap, kw))
    _, bfl = paraxial_of(rev, lam)
    return bfl


# ------------------------------------------------------------------ receiver builder


def _cfg_from_params(params, option):
    cfg = copy.deepcopy(DESIGN)
    if params:
        r = lambda k, d=None: pv(params, "receiver", k, d)
        cfg["lam_um"] = pv(params, "source", "wavelength_nm", 525) * 1e-3
        cfg["X_axis"] = float(r("optical_axis_X_mm", 25.0))
        cfg["L1"]["f"] = float(r("L1_focal_mm", 150.0))
        cfg["L1"]["CA"] = float(r("L1_clear_aperture_mm", 72.0))
        cfg["L1"]["y"] = float(r("L1_y_mm", 70.0))
        cfg["L2"]["f"] = float(r("L2_focal_mm", 75.0))
        cfg["L2"]["CA"] = float(r("L2_clear_aperture_mm", 38.0))
        cfg["NA"] = float(r("NA_object", 0.003))
        cfg["stop_x"] = float(r("stop_x_mm", 2 * cfg["NA"] * cfg["L1"]["f"]))
        cfg["stop_z"] = float(r("stop_z_mm", cfg["stop_x"]))
        if r("L2_shift_mm") is not None:
            cfg["L2"]["shift"] = float(r("L2_shift_mm"))
        for key in ("L1_kind", "L1_tc_mm", "L2_tc_mm", "stop_shift_mm", "L1_orient", "L2_orient"):
            v = r(key)
            if v is not None:
                if key == "L1_kind":
                    cfg["L1"]["kind"] = v
                elif key == "L1_tc_mm":
                    cfg["L1"]["tc"] = float(v)
                elif key == "L2_tc_mm":
                    cfg["L2"]["tc"] = float(v)
                elif key == "stop_shift_mm":
                    cfg["stop"]["shift"] = float(v)
                elif key == "L1_orient":
                    cfg["L1"]["orient"] = v
                elif key == "L2_orient":
                    cfg["L2"]["orient"] = v
        # TLS-2 keys (params/tls2.yaml): pair layout, unequal L1 pair, sensor focus
        for key, el, field, conv in (
                ("L2_kind", "L2", "kind", str), ("L1_pair_gap_mm", "L1", "pair_gap", float),
                ("L2_pair_gap_mm", "L2", "pair_gap", float), ("L1_f_ratio_b", "L1", "f_ratio_b", float),
                ("L2_f_ratio_b", "L2", "f_ratio_b", float), ("L1_tc_b_mm", "L1", "tc_b", float),
                ("L2_tc_b_mm", "L2", "tc_b", float), ("L1_D_mm", "L1", "D", float),
                ("L2_D_mm", "L2", "D", float)):
            v = r(key)
            if v is not None:
                cfg[el][field] = conv(v)
        # rows of commodity singlets (kind "train"): [[shape, focal, centre thickness], ...] from the
        # object side, shapes as in lens_surfaces; all air gaps of the row equal L?_pair_gap_mm
        for el in ("L1", "L2"):
            rows = r(el + "_elements")
            if rows:
                cfg[el].update(kind="train", elements=[(str(a), float(f), float(t)) for a, f, t in rows],
                               gaps=[cfg[el]["pair_gap"]] * (len(rows) - 1))
        if r("sensor_shift_mm") is not None:
            cfg["sensor"]["shift"] = float(r("sensor_shift_mm"))
        mat1 = r("L1_material")
        if mat1:
            cfg["L1"]["material"] = "PMMA" if "PMMA" in str(mat1).upper().split("(")[0] else \
                ("EPOXY" if "EPOX" in str(mat1).upper().split("(")[0] else "K9")
        cfg["pitch"] = pv(params, "sensor", "pitch_um", 8.0) * 1e-3
        cfg["npx"] = int(pv(params, "sensor", "pixels_active", 3648))
        arch = str(r("architecture", "bi-telecentric"))
    else:
        cfg.update(NA=0.003, stop_x=0.9, stop_z=0.9, pitch=0.008, npx=3648)
        arch = "bi-telecentric"
    if option is None:
        option = "bitelecentric" if "bi" in arch else "objtelecentric"
    cfg["option"] = option
    return cfg


def build_receiver(cfg, pert=None, dT=0.0, dTgrad=0.0, stop_shift=None, sensor_mode="axis"):
    """Build the receiver OpticalSystem for cfg['option'].

    Returns dict(system, i_stop, i_img, cfg, info)."""
    pert = pert or {}
    lam = cfg["lam_um"]
    opt = cfg["option"]
    th = cfg["thermal"]
    a_s = mat.MOUNTS[th["struct"]]
    a_m = mat.MOUNTS[th["mount"]]
    T1 = 20.0 + dT
    T2 = 20.0 + dT + dTgrad
    Xa = cfg["X_axis"]
    lay = rt.Layout([Xa, 0.0, 0.0], R_BASE)
    info = {}

    def Ty(y_frac):            # temperature along the arm (linear between L1 and L2)
        return T1 + (T2 - T1) * y_frac

    def scale_gap(g, frac):
        return g * (1 + a_s * (Ty(frac) - 20.0))

    def mount_shift(T):
        # holder expansion lifts the element centre along +X (radial)
        return th["mount_ref_mm"] * a_m * (T - 20.0)

    def wedge_R(name, k, kind, orient):
        """Extra rotation of a lens's flat surface = wedge (centration error)."""
        if kind == "train":       # centration error, on the rear surface of each element
            if k % 2 == 0:
                return np.eye(3)
            sfx = "" if k == 1 else "2"
            return rt.rot_x(_p(pert, name, "wedge%s_x" % sfx)) @ rt.rot_y(_p(pert, name, "wedge%s_z" % sfx))
        flat = {("pcx", True): [1], ("pcx", False): [0], ("pcx_pair", "facing"): [0, 3]}
        key = (kind, orient in ("convex_object", "convex_source")) if kind == "pcx" else (kind, orient)
        idx = flat.get(key, [])
        if k not in idx:
            return np.eye(3)
        sfx = "" if idx.index(k) == 0 else "2"
        wx, wz = _p(pert, name, "wedge%s_x" % sfx), _p(pert, name, "wedge%s_z" % sfx)
        return rt.rot_x(wx) @ rt.rot_y(wz)

    # window
    w = cfg["window"]
    lay.add(scale_gap(w["y"], 0.0), "window1", material=material(w["material"]), T_C=T1,
            aperture=("rect",) + tuple(w["half"]), tilt=(_p(pert, "window", "tilt_x"), _p(pert, "window", "tilt_z"), 0))
    lay.add(w["t"], "window2", material=mat.AIR,
            tilt=(_p(pert, "window", "tilt_x"), _p(pert, "window", "tilt_z"), 0))

    def place_lens(name, spec, gap, T, frac):
        surfs = lens_surfaces(spec, T, pert, name)
        dx = _p(pert, name, "dx") + mount_shift(T)
        dz = _p(pert, name, "dz")
        tilt = (_p(pert, name, "tilt_x"), _p(pert, name, "tilt_z"), 0.0)
        # the lens is a rigid body: decenter + tilt about its first vertex
        Rl = rt.rot_x(tilt[0]) @ rt.rot_y(tilt[1])
        lay.advance(scale_gap(gap, frac) + _p(pert, name, "dy"))
        o0 = lay.o.copy()
        zloc = 0.0
        for k, (g, kw) in enumerate(surfs):
            zloc += g
            pos_local = np.array([dx, -dz, 0.0]) + Rl @ np.array([0, 0, zloc])
            o = o0 + lay.R @ pos_local
            Rw = wedge_R(name, k, spec["kind"], spec.get("orient", ""))
            s = rt.Surface(name=f"{name}.{k + 1}", origin=o, R=lay.R @ Rl @ Rw, **kw)
            lay.surfaces.append(s)
        lay.o = o0 + lay.R[:, 2] * zloc
        return surfs

    def add_folds(after):
        for fd in cfg["folds"]:
            if fd["after"] == after:
                lay.fold(fd["gap"], f"fold_{after}", np.radians(fd["angle_deg"]),
                         err=(_p(pert, "fold", "tilt_x"), _p(pert, "fold", "tilt_z")),
                         aperture=("rect", 40.0, 40.0))

    def used_gap(after, gap):
        return gap - sum(fd["gap"] for fd in cfg["folds"] if fd["after"] == after)

    if opt in ("bitelecentric", "objtelecentric"):
        L1 = cfg["L1"]
        gap_w_L1 = L1["y"] - w["y"] - w["t"]
        s1 = place_lens("L1", L1, gap_w_L1, T1, 0.0)
        al = cfg.get("align", {})
        s1_nom = lens_surfaces(L1, 20.0, pert if al.get("stop_to_focus") else None, "L1")
        # alignment sees the mean focus: drop form error and ripple from this trace
        s1_nom = [(g, {k: v for k, v in kw.items() if k not in ("form", "ripple")}) for g, kw in s1_nom]
        efl1, bfl1 = paraxial_of(s1_nom, lam)
        if stop_shift is None:
            stop_shift = cfg["stop"]["shift"]
            if stop_shift is None:
                stop_shift = NOMINAL_CACHE.get(_key(cfg), (0.0, 0.0))[0]
        info.update(efl1=efl1, bfl1=bfl1, stop_shift=stop_shift)
        g_stop = bfl1 + stop_shift
        add_folds("L1")
        lay.add(scale_gap(used_gap("L1", g_stop), 0.5) + _p(pert, "stop", "dy"), "stop",
                decenter=(_p(pert, "stop", "dx") + mount_shift(Ty(0.5)), -_p(pert, "stop", "dz"), 0.0),
                aperture=("rect", cfg["stop_x"] / 2 + _p(pert, "stop", "width_um") * 5e-4,
                          cfg["stop_z"] / 2 + _p(pert, "stop", "width_um") * 5e-4),
                is_stop=True)
        # undo the per-surface decenter for the following frame (decenter-and-return)
        lay.advance(-_p(pert, "stop", "dy"))
        if opt == "bitelecentric":
            L2 = cfg["L2"]
            s2_nom = lens_surfaces(L2, 20.0, pert if al.get("L2_to_stop") else None, "L2")
            s2_nom = [(g, {k: v for k, v in kw.items() if k not in ("form", "ripple")}) for g, kw in s2_nom]
            ffl2 = ffl_of(s2_nom, lam)
            efl2, bfl2 = paraxial_of(s2_nom, lam)
            g2 = ffl2 - stop_shift + L2.get("shift", 0.0)
        else:
            L2 = dict(cfg["L2"])
            L2.update(kind="pcx", orient="flat_stop", f=cfg["objtel"]["f2"], tc=6.0)
            s2_nom = lens_surfaces(L2, 20.0, None, "L2")
            efl2, bfl2 = paraxial_of(s2_nom, lam)
            g2 = cfg["objtel"]["gap"]
        info.update(efl2=efl2, bfl2=bfl2)
        place_lens("L2", L2, g2, T2, 1.0)
        add_folds("L2")
    elif opt == "nontelecentric":
        nt = cfg["nontel"]
        lay.add(scale_gap(nt["y_lens"] - w["y"] - w["t"], 0.5) + _p(pert, "L1", "dy"), "lens",
                kind="ideal", f_ideal=nt["f"] * (1 + _p(pert, "L1", "f_rel")),
                decenter=(_p(pert, "L1", "dx"), -_p(pert, "L1", "dz"), 0))
        lay.add(0.0, "stop", is_stop=True, aperture=("rect", cfg["NA"] * nt["y_lens"],
                                                      cfg["NA"] * nt["y_lens"]),
                decenter=(_p(pert, "stop", "dx"), -_p(pert, "stop", "dz"), 0))
        info.update(efl1=nt["f"])
    else:
        raise ValueError(opt)

    # sensor: place at the best axial image of the object point on axis at Y=0
    if dT != 0.0 or dTgrad != 0.0:
        # the sensor was focused at the 20 C build; a temperature change only moves it
        # with the structure (scale_gap below), it is NOT refocused
        img_gap = build_receiver(cfg, pert, 0.0, 0.0, stop_shift=stop_shift,
                                 sensor_mode=sensor_mode)["info"]["img_gap_nominal"]
    else:
        sysm_tmp = rt.OpticalSystem(lay.surfaces, lam)
        img_gap = _image_distance(sysm_tmp, lay, cfg, Xa)
    info["img_gap_nominal"] = img_gap
    info["sensor_mode"] = sensor_mode
    sshift = cfg["sensor"]["shift"]
    if sshift is None:
        sshift = NOMINAL_CACHE.get(_key(cfg), (0.0, 0.0))[1]
    info["sensor_shift"] = sshift
    lay.add(scale_gap(img_gap + sshift, 1.0) + _p(pert, "sensor", "dy"), "sensor",
            decenter=(-_p(pert, "sensor", "dx") + mount_shift(T2), 0.0, 0.0),
            tilt=(_p(pert, "sensor", "tilt_x"), _p(pert, "sensor", "tilt_y"), _p(pert, "sensor", "rot")),
            is_image=True)
    sysm = rt.OpticalSystem(lay.surfaces, lam, name=opt)
    i_stop = sysm.stop_index()
    return dict(system=sysm, i_stop=i_stop, i_img=len(sysm.surfaces) - 1, cfg=cfg, info=info,
                T=(T1, T2))


def _image_distance(sysm, lay, cfg, Xa):
    """Distance from the last surface placed to the paraxial image of the axial
    object point (X_axis, 0, 0), by tracing two small-angle rays through the stop."""
    i_stop = sysm.stop_index()
    P0 = np.array([[Xa, 0.0, 0.0], [Xa, 0.0, 0.0]])
    hx = cfg["stop_x"] / 2 * 0.35     # 35 % of the stop: robust to local surface ripple
    D = sysm.aim(P0, np.array([[hx, 0.0], [-hx, 0.0]]), i_stop)
    r = sysm.trace(rt.Rays.make(P0, D), clip=False)
    # crossing of the two rays, in the current frame
    p = (r.P - lay.o) @ lay.R
    d = r.D @ lay.R
    s0 = d[:, 0] / d[:, 2]
    x0 = p[:, 0] - s0 * p[:, 2]
    z = -(x0[0] - x0[1]) / (s0[0] - s0[1])
    return float(z)


# ------------------------------------------------------------------ traced receiver System


class TracedReceiver:
    """Real-ray-trace receiver model implementing the receiver.py System API."""

    model = "trace"

    def __init__(self, params, perturbation=None, option=None, dT=0.0, dTgrad=0.0, cfg=None,
                 stop_shift=None):
        self.params = params
        self.pert = _expand_form(perturbation or {}, cfg or _cfg_from_params(params, option))
        self.cfg = cfg or _cfg_from_params(params, option)
        self.dT, self.dTgrad = dT, dTgrad
        self._stop_shift = stop_shift
        b = build_receiver(self.cfg, self.pert, dT, dTgrad, stop_shift=stop_shift)
        self.b = b
        self.sys = b["system"]
        self.i_stop, self.i_img = b["i_stop"], b["i_img"]
        self.lam = self.cfg["lam_um"]
        self.NA = self.cfg["NA"]
        self.Xa = self.cfg["X_axis"]
        self.pitch = self.cfg["pitch"] * (1 + ALPHA_SI * (dT + dTgrad))
        self.npx = self.cfg["npx"]
        st = self.sys.surfaces[self.i_stop]
        self.stop_half = (st.aperture[1], st.aperture[2])

    # -------------------------------------------------- helpers
    def _obj(self, x, y, z):
        x, y, z = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float), np.asarray(z, float))
        shape = x.shape
        P0 = np.stack([x.ravel(), y.ravel(), z.ravel()], 1)
        return P0, shape

    def chief(self, P0, lam=None):
        D = self.sys.aim(P0, np.zeros((len(P0), 2)), self.i_stop, lam_um=lam)
        return D

    def _jac(self, P0, D, lam=None):
        """d(stop xy)/d(direction slopes) at the chief ray (N,2,2) and the frame."""
        S0 = self.sys.surfaces[0]
        axis, e1, e2 = S0.R[:, 2], S0.R[:, 0], S0.R[:, 1]
        a = np.stack([D @ e1 / (D @ axis), D @ e2 / (D @ axis)], 1)

        def hit(a):
            Dd = axis[None] + a[:, :1] * e1[None] + a[:, 1:2] * e2[None]
            Dd /= np.linalg.norm(Dd, axis=1, keepdims=True)
            r = self.sys.trace(rt.Rays.make(P0, Dd), lam, upto=self.i_stop, clip=False)
            q, _ = self.sys.surfaces[self.i_stop].to_local(r.P, r.D)
            return q[:, :2]
        h = 1e-6
        q = hit(a)
        J = np.stack([(hit(a + [h, 0]) - q) / h, (hit(a + [0, h]) - q) / h], axis=2)
        return a, J, hit, (axis, e1, e2)

    def rays_through_stop(self, P0, targets, D_chief=None, lam=None, newton=2):
        """Directions from each object point (N) to stop targets (M,2) -> (N,M,3)."""
        N, M = len(P0), len(targets)
        if D_chief is None:
            D_chief = self.chief(P0, lam)
        a, J, hit, (axis, e1, e2) = self._jac(P0, D_chief, lam)
        Jinv = np.linalg.inv(J)                                   # (N,2,2)
        A = a[:, None, :] + np.einsum("nij,mj->nmi", Jinv, targets)   # (N,M,2)
        PP = np.repeat(P0, M, axis=0)
        AA = A.reshape(-1, 2)
        JJ = np.repeat(Jinv, M, axis=0)
        TT = np.tile(targets, (N, 1))
        for _ in range(newton):
            q = hit_flat(self, PP, AA, axis, e1, e2, lam)
            AA = AA - np.einsum("nij,nj->ni", JJ, q - TT)
        Dd = axis[None] + AA[:, :1] * e1[None] + AA[:, 1:2] * e2[None]
        Dd /= np.linalg.norm(Dd, axis=1, keepdims=True)
        return Dd.reshape(N, M, 3), PP

    def _to_sensor(self, P, D, lam=None, clip=False):
        r = self.sys.trace(rt.Rays.make(P, D), lam, clip=clip)
        q, d = self.sys.surfaces[self.i_img].to_local(r.P, r.D)
        return q, d, r

    # -------------------------------------------------- public API
    def map(self, x_obj_mm, y_obj_mm=0.0, z_obj_mm=0.0, lam_um=None, transmission=True):
        P0, shape = self._obj(x_obj_mm, y_obj_mm, z_obj_mm)
        lam = lam_um
        Dc = self.chief(P0, lam)
        q, d, _ = self._to_sensor(P0, Dc, lam)
        u = -q[:, 0]
        S0 = self.sys.surfaces[0]
        ax = S0.R[:, 2]
        chief_x = (Dc @ S0.R[:, 0]) / (Dc @ ax)
        chief_z = -(Dc @ S0.R[:, 1]) / (Dc @ ax)
        img_ang = -d[:, 0] / d[:, 2]
        # tangential / sagittal focus with rays at 0.7 of the stop
        hx, hz = self.stop_half
        tg = np.array([[0.7 * hx, 0], [-0.7 * hx, 0], [0, 0.7 * hz], [0, -0.7 * hz]])
        Dm, PP = self.rays_through_stop(P0, tg, Dc, lam)
        qm, dm, rm = self._to_sensor(PP, Dm.reshape(-1, 3), lam)
        qm = qm.reshape(-1, 4, 3)
        dm = dm.reshape(-1, 4, 3)
        sx = dm[..., 0] / dm[..., 2]
        sy = dm[..., 1] / dm[..., 2]
        zt = -(qm[:, 0, 0] - qm[:, 1, 0]) / (sx[:, 0] - sx[:, 1])
        zs = -(qm[:, 2, 1] - qm[:, 3, 1]) / (sy[:, 2] - sy[:, 3])
        NAt = np.abs(sx[:, 0] - sx[:, 1]) / 2 / 0.7
        NAs = np.abs(sy[:, 2] - sy[:, 3]) / 2 / 0.7
        lam_mm = (lam or self.lam) * 1e-3
        Wt = zt * NAt ** 2 / 2 / lam_mm
        Ws = zs * NAs ** 2 / 2 / lam_mm
        # local magnification by finite difference along X
        dX = 0.01
        Dc2 = self.chief(P0 + [dX, 0, 0], lam)
        q2, _, _ = self._to_sensor(P0 + [dX, 0, 0], Dc2, lam)
        mag = -(q2[:, 0] - q[:, 0]) / dX
        out = dict(u_mm=u, u_px=u / self.pitch + (self.npx - 1) / 2,
                   chief_angle_rad=chief_x, chief_angle_z_rad=chief_z,
                   image_chief_angle_rad=img_ang,
                   defocus_waves=Wt, astig_waves=Wt - Ws, defocus_sag_waves=Ws,
                   defocus_obj_mm=zt / np.maximum(mag, 1e-9) ** 2 * np.sign(mag),
                   magnification=-mag)
        # centroid and transmission over a 7x7 stop grid
        if transmission:
            g = (np.arange(7) + 0.5) / 7 * 2 - 1
            GX, GZ = np.meshgrid(g * hx, g * hz, indexing="ij")
            tgt = np.stack([GX.ravel(), GZ.ravel()], 1)
            Dg, PPg = self.rays_through_stop(P0, tgt, Dc, lam, newton=1)
            qg, _, rg = self._to_sensor(PPg, Dg.reshape(-1, 3), lam, clip=True)
            alive = rg.alive.reshape(len(P0), -1)
            ug = -qg[:, 0].reshape(len(P0), -1)
            out["transmission"] = alive.mean(1)
            with np.errstate(invalid="ignore"):
                out["u_centroid_mm"] = np.where(alive.any(1), (ug * alive).sum(1) / np.maximum(alive.sum(1), 1), np.nan)
        else:
            out["transmission"] = np.ones_like(u)
            out["u_centroid_mm"] = u.copy()
        out["valid"] = (np.abs(u) <= self.npx * self.pitch / 2) & (out["transmission"] > 0.5)
        return {k: v.reshape(shape) for k, v in out.items()}

    def pupil_phase(self, x_obj_mm, y_obj_mm=0.0, n=64, z_obj_mm=0.0, lam_um=None):
        P0, shape = self._obj(x_obj_mm, y_obj_mm, z_obj_mm)
        hx, hz = self.stop_half
        p = (np.arange(n) + 0.5) / n * 2 - 1
        PX, PZ = np.meshgrid(p, p, indexing="ij")
        tgt = np.stack([PX.ravel() * hx, PZ.ravel() * hz], 1)
        Dc = self.chief(P0, lam_um)
        Dg, PP = self.rays_through_stop(P0, tgt, Dc, lam_um, newton=2)
        lam = lam_um or self.lam
        # reference point = chief ray on the sensor; path via the last surface before the image
        rc = self.sys.trace(rt.Rays.make(P0, Dc), lam_um, clip=False)
        Pc = rc.P
        i_last = self.i_img - 1
        r = self.sys.trace(rt.Rays.make(PP, Dg.reshape(-1, 3)), lam_um, upto=i_last, clip=True)
        rc2 = self.sys.trace(rt.Rays.make(P0, Dc), lam_um, upto=i_last, clip=False)
        Pc_rep = np.repeat(Pc, len(tgt), axis=0)
        L = r.opl + np.linalg.norm(Pc_rep - r.P, axis=1)
        Lc = rc2.opl + np.linalg.norm(Pc - rc2.P, axis=1)
        W = (L - np.repeat(Lc, len(tgt))) / (lam * 1e-3)
        W = W.reshape(len(P0), n, n)
        amp = r.alive.reshape(len(P0), n, n).astype(float)
        W = np.where(amp > 0, W, 0.0)
        return dict(px=PX, pz=PZ, W_waves=W.reshape(shape + (n, n)), amplitude=amp.reshape(shape + (n, n)),
                    stop_half_mm=(hx, hz), NA_x=self.NA,
                    note="W referenced to the chief-ray point on the actual sensor plane")

    def perturb_thermal(self, dT_uniform=0.0, dT_gradient=0.0):
        return TracedReceiver(self.params, self.pert, self.cfg["option"], self.dT + dT_uniform,
                              self.dTgrad + dT_gradient, cfg=self.cfg, stop_shift=self._stop_shift)

    def describe(self):
        return dict(model=self.model, option=self.cfg["option"], info=self.b["info"],
                    surfaces=[(s.name, s.origin.round(3).tolist(), s.c, s.k) for s in self.sys.surfaces])


def hit_flat(self, PP, AA, axis, e1, e2, lam):
    Dd = axis[None] + AA[:, :1] * e1[None] + AA[:, 1:2] * e2[None]
    Dd /= np.linalg.norm(Dd, axis=1, keepdims=True)
    r = self.sys.trace(rt.Rays.make(PP, Dd), lam, upto=self.i_stop, clip=False)
    q, _ = self.sys.surfaces[self.i_stop].to_local(r.P, r.D)
    return q[:, :2]


def _expand_form(pert, cfg):
    """Turn a scalar L1 'form_waves' (rms, in fringes of 546 nm? -> waves at 633 per
    ISO 10110-5 convention is fringes = lambda/2 at 546.07 nm) into Zernike sag terms
    with a fixed seed derived from the other perturbation values."""
    pert = copy.deepcopy(pert)
    if "L1" in pert and "form_waves" in pert["L1"] and "form" not in pert["L1"]:
        fw = pert["L1"]["form_waves"]
        # ISO 10110-5: one fringe = lambda/2 of 546.07 nm in surface height (sag)
        amp = abs(fw) * 0.54607e-3 / 2
        seed = int(abs(hash(round(fw, 12))) % (2 ** 31))
        rng = np.random.default_rng(seed)
        names = ["astig0", "astig45", "coma_x", "coma_y", "trefoil_x", "trefoil_y", "sph"]
        c = rng.normal(0, 1, len(names))
        c = c / np.sqrt(np.sum(c ** 2)) * amp * np.sqrt(2)   # peak-ish scaling, see design.md
        pert["L1"]["form"] = dict(zip(names, c.tolist()))
    return pert


# ------------------------------------------------------------------ stop optimisation


def chief_angles(cfg, h, stop_shift, pert=None, dT=0.0, dTgrad=0.0):
    b = build_receiver(cfg, pert, dT, dTgrad, stop_shift=stop_shift)
    s = b["system"]
    P0 = np.stack([cfg["X_axis"] + h, 0 * h, 0 * h], 1)
    D = s.aim(P0, np.zeros((len(h), 2)), b["i_stop"])
    S0 = s.surfaces[0]
    return (D @ S0.R[:, 0]) / (D @ S0.R[:, 2])


def optimise_stop(cfg, n=41):
    """Stop shift (mm) minimising the peak |chief angle| over the field (minimax)."""
    from scipy.optimize import minimize_scalar
    h = np.linspace(-cfg["field_h"], cfg["field_h"], n)
    f = lambda s: np.max(np.abs(chief_angles(cfg, h, s)))
    r = minimize_scalar(f, bounds=(-15, 15), method="bounded", options={"xatol": 1e-3})
    return float(r.x), float(r.fun)
