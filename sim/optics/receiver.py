"""Importable receiver model for the IntuiSCAN end-to-end simulation.

    from sim.optics.receiver import build_system
    sysm = build_system(params)                      # nominal build, params = yaml dict
    sysm = build_system(params, seed=17)             # Monte Carlo build no. 17
    out  = sysm.map(x_obj_mm, y_obj_mm, z_obj_mm=0)  # vectorised
    pp   = sysm.pupil_phase(x_obj_mm, y_obj_mm, n=64)
    hot  = sysm.perturb_thermal(dT_uniform=2.0, dT_gradient=0.1)

Two back ends with the same API:
  model="trace"    (default) real sequential ray trace (sim/optics/raytrace.py)
  model="paraxial" thin-lens ABCD model (fast; no aberrations, only defocus in the pupil)

Coordinates (docs/spec/baseline.md section 2): X radial (mm, from spindle axis),
Y along the optical path (object plane Y = 0), Z along the spindle.

Sensor coordinate: u_mm is measured along the pixel row from the centre of the active
array, oriented so that u grows with X (the physical image is inverted, m < 0; the
readout direction is a mounting choice, see README).  u_px = u_mm/pitch + (N-1)/2,
0 = centre of the first active pixel (docs/formats/edges-v1.md).

See sim/optics/README.md for every output field.
"""
from __future__ import annotations

import copy
import numpy as np

from . import materials

# ------------------------------------------------------------------ params helpers


def pv(params, section, key, default=None):
    """Value of params[section][key] (handles {value: ...} entries)."""
    try:
        e = params[section][key]
    except (KeyError, TypeError):
        return default
    if isinstance(e, dict) and "value" in e:
        return e["value"]
    return e


def load_params(path=None):
    import os
    import yaml
    if path is None:     # the build design (owner adopted TLS-2 on 2026-12-21)
        path = os.path.join(os.path.dirname(__file__), "..", "..", "params", "tls2.yaml")
    elif path == "tls1":  # the TLS-1 record, for the TLS-1 design studies
        path = os.path.join(os.path.dirname(__file__), "..", "..", "params", "tls1.yaml")
    with open(path) as fh:
        return yaml.safe_load(fh)


# ------------------------------------------------------------------ tolerances (Monte Carlo)

# Build-to-build perturbations, one entry per element and parameter:
#   (dist, scale)  dist 'n' = normal with sigma = scale; 'u' = uniform in [-scale, scale];
#                  'r' = magnitude uniform in [0, scale] with a uniform random azimuth
#                        (vector pairs such as wedge_x/wedge_z, decentre directions);
#                  'f' = surface form error, P-V in fringes (ISO 10110-5: 1 fringe =
#                        half a wavelength of 546.07 nm in surface height), magnitude
#                        uniform in [lo, hi], random low-order Zernike mix.
# Units: mm, rad, relative (f_rel), index units (dn), um (width_um).
# Justification of every entry: docs/optics/design.md section 7 "Tolerances".
_MOUNT = {"dx": ("n", 0.10), "dz": ("n", 0.10), "dy": ("n", 0.20),
          "tilt_x": ("n", 2e-3), "tilt_z": ("n", 2e-3)}       # printed PETG holders [assumed]


def _lens(f_rel, dn, dt, wedge, form):
    d = dict(_MOUNT)
    d.update({"f_rel": ("u", f_rel), "dn": ("u", dn), "dt": ("n", dt),
              "wedge": ("r", wedge), "form": ("f", form)})
    return d


# deviation (centering) delta in arcmin -> wedge of a PCX w = delta / (n - 1)
_ARCMIN = np.pi / 180 / 60
_N1 = 0.5168

TOLERANCE_SETS = {
    # Catalogue N-BK7 singlets (Edmund TECHSPEC-class): EFL +-1 %, centering 3 arcmin,
    # irregularity lambda/4 (0.5 fringe), CT +-0.1 mm [sourced: Edmund / Newport family
    # specifications quoted in docs/bom/bom.md; values per part to confirm].
    "edmund": {
        "L1": _lens(0.01, 5e-4, 0.05, 3 * _ARCMIN / _N1, (0.0, 0.5)),
        "L2": dict(_lens(0.01, 5e-4, 0.05, 3 * _ARCMIN / _N1, (0.0, 0.5)),
                   wedge2=("r", 3 * _ARCMIN / _N1)),
        "stop": {"dx": ("n", 0.05), "dz": ("n", 0.05), "dy": ("n", 0.10), "width_um": ("n", 10.0)},
        "sensor": {"dx": ("n", 0.10), "dy": ("n", 0.50), "tilt_y": ("n", 5e-3),
                   "tilt_x": ("n", 5e-3), "rot": ("n", 3e-3)},
    },
    # Commodity "K9" singlets (owner's figures): EFL +-2..5 % (use +-5 %), centration
    # 3-5 arcmin (use 5), surface lambda/1..lambda/2 (1-2 fringes P-V irregularity),
    # index of unknown melt +-2e-3, CT +-0.2 mm [assumed, owner + typical listings].
    "cheap_k9": {
        "L1": _lens(0.05, 2e-3, 0.10, 5 * _ARCMIN / _N1, (1.0, 2.0)),
        "L2": dict(_lens(0.05, 2e-3, 0.10, 5 * _ARCMIN / _N1, (1.0, 2.0)),
                   wedge2=("r", 5 * _ARCMIN / _N1)),
        "stop": {"dx": ("n", 0.05), "dz": ("n", 0.05), "dy": ("n", 0.10), "width_um": ("n", 10.0)},
        "sensor": {"dx": ("n", 0.10), "dy": ("n", 0.50), "tilt_y": ("n", 5e-3),
                   "tilt_x": ("n", 5e-3), "rot": ("n", 3e-3)},
    },
}
DEFAULT_TOLERANCE_SET = "cheap_k9"
TOLERANCES = TOLERANCE_SETS[DEFAULT_TOLERANCE_SET]     # backwards-compatible name

_FORM_TERMS = ["astig0", "astig45", "coma_x", "coma_y", "trefoil_x", "trefoil_y", "sph"]


def _form_coeffs(rng, pv_fringes):
    """Random low-order Zernike sag with the requested P-V over the unit disc (mm)."""
    from .raytrace import zernike_sag
    c = rng.normal(0, 1, len(_FORM_TERMS))
    t = np.linspace(-1, 1, 41)
    U, V = np.meshgrid(t, t)
    m = U * U + V * V <= 1
    z = zernike_sag(dict(zip(_FORM_TERMS, c)), U[m], V[m], 1.0)
    target = pv_fringes * 0.54607e-3 / 2
    c = c * (target / max(np.ptp(z), 1e-30))
    return dict(zip(_FORM_TERMS, c.tolist()))


def sample_perturbation(seed, tolerances=None):
    """Draw one build. tolerances: a dict like TOLERANCE_SETS[...] or a set name."""
    rng = np.random.default_rng(seed)
    if tolerances is None:
        tol = TOLERANCES
    elif isinstance(tolerances, str):
        tol = TOLERANCE_SETS[tolerances]
    else:
        tol = tolerances
    out = {}
    for el, d in tol.items():
        out[el] = {}
        for k, (dist, s) in d.items():
            if dist == "n":
                out[el][k] = float(rng.normal(0, s))
            elif dist == "u":
                out[el][k] = float(rng.uniform(-s, s))
            elif dist == "r":
                a, phi = rng.uniform(0, s), rng.uniform(0, 2 * np.pi)
                out[el][k + "_x"], out[el][k + "_z"] = float(a * np.cos(phi)), float(a * np.sin(phi))
            elif dist == "f":
                pvf = float(rng.uniform(*s))
                out[el]["form_pv_fringes"] = pvf
                out[el]["form"] = _form_coeffs(rng, pvf)
            else:
                raise ValueError(dist)
    return out


def _p(pert, el, key):
    if not pert:
        return 0.0
    return float(pert.get(el, {}).get(key, 0.0))


# ------------------------------------------------------------------ paraxial back end


class ParaxialSystem:
    """Thin-lens two-lens receiver: L1 -> stop -> L2 -> sensor along Y.

    Reference for the matrices: paraxial ray-transfer (ABCD) method, e.g. Hecht,
    Optics, 5th ed., section 6.2; Smith, Modern Optical Engineering, 4th ed., ch. 4.
    """

    model = "paraxial"

    def __init__(self, params, perturbation=None, dT=0.0, dTgrad=0.0):
        self.params = params
        self.pert = perturbation or {}
        self.dT, self.dTgrad = float(dT), float(dTgrad)
        r = lambda k, d=None: pv(params, "receiver", k, d)
        self.lam_mm = pv(params, "source", "wavelength_nm", 525) * 1e-6
        self.f1 = float(r("L1_focal_mm", 150.0))
        self.f2 = float(r("L2_focal_mm", 75.0))
        self.y1 = float(r("L1_y_mm", 70.0))
        self.Xa = float(r("optical_axis_X_mm", 25.0))
        self.NA = float(r("NA_object", 0.003))
        self.stop_w = float(r("stop_x_mm", 2 * self.NA * self.f1))
        self.stop_h = float(r("stop_z_mm", self.stop_w))
        self.pitch = pv(params, "sensor", "pitch_um", 8.0) * 1e-3
        self.npx = int(pv(params, "sensor", "pixels_active", 3648))
        # thermal: thin-lens focal coefficient + mount expansion of spacings
        mat1 = materials.get(str(r("L1_material", "K9")))
        k1 = mat1.focal_ppm_per_K() * 1e-6
        k2 = materials.H_K9L.focal_ppm_per_K() * 1e-6
        a_m = materials.MOUNTS["aluminium_6060"]
        T1 = self.dT
        T2 = self.dT + self.dTgrad
        f1 = self.f1 * (1 + _p(self.pert, "L1", "f_rel")) * (1 + k1 * T1)
        f2 = self.f2 * (1 + _p(self.pert, "L2", "f_rel")) * (1 + k2 * T2)
        scale = 1 + a_m * 0.5 * (T1 + T2)
        # positions along Y (nominal 4f: stop at f1 behind L1, L2 at f2 behind stop)
        y1 = (self.y1 + _p(self.pert, "L1", "dy")) * scale
        ys = (self.y1 + self.f1 + _p(self.pert, "stop", "dy")) * scale
        y2 = (self.y1 + self.f1 + self.f2 + _p(self.pert, "L2", "dy")) * scale
        # nominal sensor plane: paraxial image of Y=0 through the nominal design
        m_long = (self.f2 / self.f1) ** 2
        ysen_nom = self.y1 + self.f1 + self.f2 + self.f2 + m_long * (self.f1 - self.y1)
        ysen = (ysen_nom + _p(self.pert, "sensor", "dy")) * scale
        self.f1e, self.f2e, self.y1e, self.yse, self.y2e, self.ysen = f1, f2, y1, ys, y2, ysen
        self.dx1 = _p(self.pert, "L1", "dx")
        self.dx2 = _p(self.pert, "L2", "dx")
        self.dxs = _p(self.pert, "stop", "dx")
        self.dxsen = _p(self.pert, "sensor", "dx")
        self.sen_tilt = _p(self.pert, "sensor", "tilt_x")
        self.m = -self.f2 / self.f1

    # elementary propagation of rays (h, u) with lens decenters (prism effect)
    def _to_stop(self, h0, u0, y0):
        h = h0 + u0 * (self.y1e - y0)
        u = u0 - (h - self.dx1) / self.f1e
        h_s = h + u * (self.yse - self.y1e)
        return h, u, h_s

    def _to_sensor(self, h_s, u_s):
        h = h_s + u_s * (self.y2e - self.yse)
        u = u_s - (h - self.dx2) / self.f2e
        # tilted sensor: intersect line h = h2 + u*(y - y2) with plane through ysen
        # rotated by sen_tilt about the axis point (small angle)
        t = self.sen_tilt
        d = self.ysen - self.y2e
        y_hit = d + (h + u * d) * t / (1 - u * t)
        hh = h + u * y_hit
        return hh, u, y_hit - d

    def _image_height(self, x, y):
        x = np.asarray(x, float)
        y = np.asarray(y, float)
        h0 = x - self.Xa
        # chief ray: solve u0 so that stop height = dxs (linear in u0)
        _, _, hs0 = self._to_stop(h0, 0.0 * h0, y)
        _, _, hs1 = self._to_stop(h0, 0.0 * h0 + 1.0, y)
        u0 = (self.dxs - hs0) / (hs1 - hs0)
        _, us_, hs = self._to_stop(h0, u0, y)
        hh, uimg, _ = self._to_sensor(hs, us_)
        return hh, u0, uimg

    def _focus_shift(self, y):
        """Object-space distance of the object from the plane conjugate to the sensor."""
        # paraxial: image of axial object at y -> location of crossing
        y = np.asarray(y, float)

        def img(yo):
            # marginal ray from axis point at yo with slope 1e-3
            h1 = 1e-3 * (self.y1e - yo)
            u1 = 1e-3 - h1 / self.f1e
            h2 = h1 + u1 * (self.y2e - self.y1e)
            u2 = u1 - h2 / self.f2e
            return self.y2e - h2 / u2           # axial crossing after L2
        # conjugate object plane by secant on img(yo) - ysen
        a, b = -5.0, 5.0
        fa, fb = img(a) - self.ysen, img(b) - self.ysen
        yfoc = a - fa * (b - a) / (fb - fa)
        return y - yfoc

    def map(self, x_obj_mm, y_obj_mm=0.0, z_obj_mm=0.0):
        x, y, z = np.broadcast_arrays(np.asarray(x_obj_mm, float), np.asarray(y_obj_mm, float),
                                      np.asarray(z_obj_mm, float))
        hh, u0, uimg = self._image_height(x, y)
        u_mm = -hh - self.dxsen          # orientation: u grows with X
        dy = self._focus_shift(y)
        W020 = dy * self.NA ** 2 / 2 / self.lam_mm          # waves at stop edge (x)
        return dict(u_mm=u_mm, u_px=u_mm / self.pitch + (self.npx - 1) / 2,
                    u_centroid_mm=u_mm, chief_angle_rad=u0, chief_angle_z_rad=0 * u0,
                    image_chief_angle_rad=uimg,
                    defocus_waves=W020, astig_waves=0 * W020, defocus_obj_mm=dy,
                    transmission=np.ones_like(u_mm), magnification=np.full_like(u_mm, self.m),
                    valid=np.abs(u_mm) <= self.npx * self.pitch / 2)

    def pupil_phase(self, x_obj_mm, y_obj_mm=0.0, n=64, z_obj_mm=0.0):
        p = (np.arange(n) + 0.5) / n * 2 - 1
        PX, PZ = np.meshgrid(p, p, indexing="ij")
        W020 = np.atleast_1d(self.map(x_obj_mm, y_obj_mm, z_obj_mm)["defocus_waves"])
        W = W020[:, None, None] * (PX ** 2 + PZ ** 2)[None]
        return dict(px=PX, pz=PZ, W_waves=W, amplitude=np.ones_like(W),
                    stop_half_mm=(self.stop_w / 2, self.stop_h / 2),
                    NA_x=self.NA, note="paraxial: defocus only")

    def perturb_thermal(self, dT_uniform=0.0, dT_gradient=0.0):
        return ParaxialSystem(self.params, self.pert, self.dT + dT_uniform,
                              self.dTgrad + dT_gradient)

    def describe(self):
        return dict(model=self.model, f1=self.f1e, f2=self.f2e, m=self.m, NA=self.NA,
                    sensor_y=self.ysen)


# ------------------------------------------------------------------ public entry point


def build_system(params: dict, perturbation: dict | None = None, seed: int | None = None,
                 model: str = "trace", option: str | None = None, tolerances=None):
    """Build a receiver model.

    params        the parameter dict (load_params(); tls2.yaml by default).
    perturbation  dict of element perturbations (keys as TOLERANCES), or None.
    seed          if given and perturbation is None: draw a Monte Carlo build from
                  TOLERANCES with numpy default_rng(seed).
    model         "trace" (real ray trace) or "paraxial".
    option        receiver option for the trace model: "bitelecentric" (baseline),
                  "objtelecentric", "nontelecentric". Default from params.
    tolerances    tolerance set for seeded builds: a TOLERANCE_SETS name ("cheap_k9",
                  default; "edmund") or a dict of the same form.
    """
    if perturbation is None and seed is not None:
        perturbation = sample_perturbation(seed, tolerances)
    if model == "paraxial":
        return ParaxialSystem(params, perturbation)
    from .designs import TracedReceiver
    return TracedReceiver(params, perturbation, option=option)
