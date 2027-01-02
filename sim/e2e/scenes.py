"""Scene generator: part geometry + machine kinematics + optics + sensor -> raw-v1.

Head coordinates: X is the radial distance from the NOMINAL spindle axis position in the
head (X = 0); the real axis sits at X_c(z, t) (straightness, headstock thermal drift,
spindle error motion, vibration).  The head reads the TOP silhouette (support function
of the section in the 'up' direction) and, when the lower silhouette lies inside the
field (X > -4.2 mm), the lower one too.

Ground truth goes ONLY to truth.json; the estimator never reads it.
"""
from __future__ import annotations

import dataclasses
import functools
import json
import os
from pathlib import Path
from typing import Callable

import numpy as np

from . import imaging as im
from . import params as P
from .optics_model import Receiver
from .sensor import TCD1304, Photometry, integrate_pixels

# ---------------------------------------------------------------------------
# Edge spread tables (thin screen, partially coherent, polychromatic)
# ---------------------------------------------------------------------------


@dataclasses.dataclass(frozen=True)
class OpticsSettings:
    NA: float = 0.003
    sigma: float = 1.5
    lam0: float = 525.0
    fwhm: float = 30.0
    n_lam: int = 5
    n_src: int = 200
    dx: float = 0.001
    window: float = 16.384

    @classmethod
    def from_params(cls, p, **kw):
        s = P.sim(p)
        base = dict(NA=P.v(p, "receiver.NA_object"), sigma=round(P.sigma_ill(p), 4),
                    lam0=P.v(p, "source.wavelength_nm"), fwhm=P.v(p, "source.spectral_fwhm_nm"),
                    n_lam=s["n_wavelengths"], n_src=s["n_source_points"])
        base.update(kw)
        return cls(**base)


@functools.lru_cache(maxsize=256)
def knife_table(o: OpticsSettings, defocus_mm: float = 0.0):
    """Normalised ESF of a straight edge: E(s), s = distance into the bright side (mm)."""
    x, I = im.knife_esf(o.NA, o.sigma, o.lam0, o.fwhm, o.n_lam, o.n_src, round(defocus_mm, 2),
                        o.dx, o.window)
    bright = I[(x > 1.5) & (x < 3.5)].mean()
    return x, I / bright


@functools.lru_cache(maxsize=512)
def strip_table(o: OpticsSettings, D_um: int, defocus_mm: float = 0.0):
    """Normalised image of an opaque strip of width D (both edges), centred at 0."""
    imgr = im.Imager(NA=o.NA, sigma=o.sigma, lam0_nm=o.lam0, fwhm_nm=o.fwhm, n_lam=o.n_lam,
                     n_src=o.n_src, defocus_mm=round(defocus_mm, 2))
    x, d = im.grid(o.window, o.dx)
    R = D_um * 5e-4
    x, I = imgr.image(im.pin_transmission(x, -R, R), d)
    lam, wl, th, ws = imgr.samples()
    bright = float(np.sum(ws[np.abs(th) < o.NA]))
    return x, I / bright


def edge_profile(o, X, edges, defocus_mm=0.0):
    """Intensity (bright = 1) at positions X for a list of features:
    ('top', x_e) dark below, bright above; ('strip', x_lo, x_hi) opaque in between."""
    I = np.ones_like(X)
    for f in edges:
        if f[0] == "top":
            s, E = knife_table(o, defocus_mm)
            I = I * np.interp(X - f[1], s, E, left=0.0, right=1.0)
        elif f[0] == "bottom":   # bright below, dark above
            s, E = knife_table(o, defocus_mm)
            I = I * np.interp(f[1] - X, s, E, left=0.0, right=1.0)
        elif f[0] == "strip":
            lo, hi = f[1], f[2]
            if hi - lo > 9.0:       # wider than the strip table's window: two lone edges
                s, E = knife_table(o, defocus_mm)
                I = I * (np.interp(X - hi, s, E, left=0.0, right=1.0)
                         + np.interp(lo - X, s, E, left=0.0, right=1.0))
                continue
            D_um = int(round((hi - lo) * 1e3))
            x, S = strip_table(o, D_um, defocus_mm)
            c = 0.5 * (lo + hi)
            # residual sub-µm width difference: stretch by shifting each half
            frac = (hi - lo) * 1e3 - D_um
            sh = 0.5 * frac * 1e-3 * np.sign(X - c)
            I = I * np.interp(X - c - sh, x, S, left=1.0, right=1.0)
        elif f[0] == "table2d":   # precomputed slot-averaged profile (x rel. axis)
            x, S = f[2]
            I = I * np.interp(X - f[1], x, S, left=0.0, right=1.0)
    return I


# ---------------------------------------------------------------------------
# 2-D (x, z) scenes: shoulders, grooves, feed marks
# ---------------------------------------------------------------------------


@dataclasses.dataclass
class Table2D:
    x: np.ndarray       # rel. to axis (mm)
    z: np.ndarray       # part z (mm)
    I: np.ndarray       # [z, x] normalised intensity

    def slot(self, z_c, slot_mm):
        sel = np.abs(self.z - z_c) <= slot_mm / 2
        if not sel.any():
            k = np.argmin(np.abs(self.z - z_c))
            return self.x, self.I[k]
        return self.x, self.I[sel].mean(axis=0)


def table_sep(r_of_z: Callable, z_range, o: OpticsSettings, dx=0.001, dz=0.004, x_margin=1.0,
              pad_z=0.5, defocus_mm=0.0):
    """Silhouette image for Z-structured parts, X-coherent / Z-incoherent approximation:
    I(x, z) = sum_z' w(z - z') E(x - r(z')), with E the converged 1-D partially coherent
    knife-edge ESF (knife_table, same as the pin scenes and the calibration) and w the
    incoherent line-spread function of the rect pupil in Z, sinc^2(k NA z) (Goodman §6.3).
    Used instead of table_2d because the 2-D Abbe sum cannot afford the 300 source points
    the ESF needs to converge (with 8 per axis its 50 % point is off by ~4 µm).
    Corner diffraction of shoulders is therefore approximated (bounded in report §2)."""
    z0, z1 = z_range[0] - pad_z, z_range[1] + pad_z
    z = np.arange(z0, z1 + dz / 2, dz)
    r = r_of_z(z)
    x = np.arange(r.min() - x_margin, r.max() + x_margin, dx)
    s, E = knife_table(o, float(np.round(defocus_mm * 2) / 2))
    I = np.interp(x[None, :] - r[:, None], s, E, left=0.0, right=1.0)
    k = 2 * np.pi / (o.lam0 * 1e-6)
    zz = np.arange(-0.4, 0.4 + dz / 2, dz)
    w = np.sinc(k * o.NA * zz / np.pi) ** 2
    w /= w.sum()
    from scipy.ndimage import convolve1d
    I = convolve1d(I, w, axis=0, mode="nearest")
    keep = (z >= z_range[0]) & (z <= z_range[1])
    return Table2D(x, z[keep], I[keep])


def table_2d(r_of_z: Callable, z_range, o: OpticsSettings, dx=0.002, dz=0.004,
             x_margin=1.0, n_src=8, n_lam=3, dark_depth=2.5, pad_z=1.5):
    """2-D thin-screen image of the silhouette x < r(z) (dark) for z in z_range."""
    z0, z1 = z_range[0] - pad_z, z_range[1] + pad_z
    Nz = int(2 ** np.ceil(np.log2((z1 - z0) / dz)))
    z = z0 + np.arange(Nz) * dz
    r = r_of_z(z)
    xlo, xhi = r.min() - x_margin - dark_depth, r.max() + x_margin
    Nx = int(2 ** np.ceil(np.log2((xhi - xlo) / dx)))
    x = xlo + np.arange(Nx) * dx
    # transmission: dark for r - dark_depth < x < r (strip keeps the grid periodic)
    lo = np.clip(x[None, :] - dx / 2, (r - dark_depth)[:, None], r[:, None])
    hi = np.clip(x[None, :] + dx / 2, (r - dark_depth)[:, None], r[:, None])
    t = 1.0 - (hi - lo) / dx
    lam, wl = im.spectrum_samples(o.lam0, o.fwhm, n_lam)
    I = im.image_2d(t.astype(complex), dx, dz, o.NA, o.NA, o.sigma, lam, wl, n_src=n_src)
    thx, wx = im.source_samples(o.NA, o.sigma, n_src)
    bright = float(np.sum(wx[np.abs(thx) < o.NA])) ** 2
    I = I / bright
    keep = (z >= z_range[0]) & (z <= z_range[1])
    xs = x > r.min() - x_margin - 0.2 * dark_depth
    return Table2D(x[xs], z[keep], I[keep][:, xs])


# ---------------------------------------------------------------------------
# Part geometry (support function of the cross-section in the 'up' direction)
# ---------------------------------------------------------------------------


@dataclasses.dataclass
class Part:
    kind: str
    D: float = 10.0                    # nominal diameter (mm)
    ecc_mm: float = 0.0                # eccentric clamping (centre offset)
    ecc_phase: float = 0.0
    ecc_slope: float = 0.0             # tilted clamping: eccentricity change per mm of z
    lobes: int = 0                     # non-round: r = R + a cos(n psi)
    lobe_amp_mm: float = 0.0
    taper_half_rad: float = 0.0        # D(z) = D + 2 z tan(a) (z<0 toward chuck)
    steps: tuple = ()                  # ((z_from, z_to, D), ...)
    groove: tuple = ()                 # (z_centre, width, depth)
    surface: str = "polished"          # polished | turned | matte
    feed_mm: float = 0.0
    nose_r_mm: float = 0.4
    material: str = "steel"
    id: str = ""

    def D_at(self, z):
        z = np.asarray(z, float)
        D = np.full(z.shape, self.D)
        for (za, zb, Ds) in self.steps:
            D = np.where((z >= min(za, zb)) & (z < max(za, zb)), Ds, D)
        if self.groove:
            zc, w, depth = self.groove
            D = np.where(np.abs(z - zc) < w / 2, D - 2 * depth, D)
        if self.taper_half_rad:
            D = D + 2 * z * np.tan(self.taper_half_rad)
        return D

    def support(self, theta, z, direction=+1):
        """Distance of the silhouette from the PART axis, top (direction +1) or bottom
        (-1), at spindle angle theta (rad)."""
        R = 0.5 * self.D_at(z)
        if self.lobes:
            psi = np.linspace(0, 2 * np.pi, 2048, endpoint=False)
            rr = np.asarray(R)[..., None] + self.lobe_amp_mm * np.cos(self.lobes * psi)
            ang = np.asarray(theta)[..., None] + psi
            y = rr * np.sin(ang) * direction
            h = y.max(axis=-1)
        else:
            h = R
        return h

    def centre_offset(self, theta, z=0.0):
        """Vertical offset of the part centre from the spindle axis (eccentric clamping)."""
        return (self.ecc_mm - self.ecc_slope * z) * np.sin(theta + self.ecc_phase)

    def has_z_structure(self):
        return bool(self.steps or self.groove or (self.surface == "turned" and self.feed_mm))

    def r_profile(self, z):
        """Radius vs z incl. turned feed marks (peak envelope = D/2)."""
        R = 0.5 * self.D_at(z)
        if self.surface == "turned" and self.feed_mm:
            R = feed_mark_profile(z, R, self.feed_mm, self.nose_r_mm)
        return R


def feed_mark_profile(z, R, feed_mm, nose_r_mm):
    """Turned surface: the round tool nose leaves concave valleys (deepest at the middle of
    each feed) that meet in sharp peaks at the envelope radius R, peak to valley
    r - sqrt(r^2 - f^2/4) ~ f^2/(8 r).  Up to issue #93 the model was upside down (round
    peaks, sharp valleys)."""
    f, r = feed_mm, nose_r_mm
    u = np.mod(z, f) - f / 2
    return R - (np.sqrt(r ** 2 - u ** 2) - np.sqrt(r ** 2 - f ** 2 / 4))


def turned_Ra_um(feed_mm, nose_r_mm):
    """Kinematic roughness of a turned surface, Ra = f^2/(32 r) (ISO 21920-2 Ra;
    textbook kinematic formula, e.g. Shaw, Metal Cutting Principles 2nd ed. §20)."""
    return feed_mm ** 2 / (32 * nose_r_mm) * 1e3


def feed_for_Ra(Ra_um, nose_r_mm=0.4):
    return np.sqrt(Ra_um * 1e-3 * 32 * nose_r_mm)


# ---------------------------------------------------------------------------
# Machine (lathe) model
# ---------------------------------------------------------------------------


@dataclasses.dataclass
class Machine:
    seed: int = 0
    straight_um_per_300: float = 10.0     # params.machine.carriage_straightness
    headstock_drift_um: float = 10.0      # warm-up rise of the axis
    headstock_tau_s: float = 1800.0       # assumed thermal time constant
    t_since_start_s: float = 3600.0       # machine running time at capture start
    vib_um: float = 0.02                  # relative head-spindle vibration amplitude
    vib_hz: float = 47.0
    runout_sync_um: float = 1.0           # spindle synchronous radial error motion (1x)
    runout_async_um: float = 0.05         # asynchronous (rms per sample)
    enc_cpr: int = 2400
    z_um_per_count: float = 1.0
    jitter_us: float = 2.0
    rpm: float = 0.0
    vz: float = 0.0                       # mm/s

    def __post_init__(self):
        r = np.random.default_rng(1000 + self.seed)
        # straightness: random smooth curve (sum of 3 sines over 300 mm) scaled to the
        # stated peak-to-valley per 300 mm
        k = np.arange(1, 4)
        a = r.normal(0, 1, 3) / k
        ph = r.uniform(0, 2 * np.pi, 3)
        zz = np.linspace(-300, 0, 601)
        s = (a[:, None] * np.sin(2 * np.pi * k[:, None] * zz / 600 + ph[:, None])).sum(0)
        s = (s - s.mean()) / max(np.ptp(s), 1e-12) * self.straight_um_per_300 * 1e-3
        self._sz, self._s = zz, s
        self.runout_phase = r.uniform(0, 2 * np.pi)
        self.vib_phase = r.uniform(0, 2 * np.pi)

    def straightness(self, z):
        return np.interp(z, self._sz, self._s)

    def headstock(self, t):
        T = self.t_since_start_s + np.asarray(t)
        return self.headstock_drift_um * 1e-3 * (1 - np.exp(-T / self.headstock_tau_s))

    def Xc(self, z, t, theta, rng=None):
        x = -self.straightness(z) + self.headstock(t)
        x = x + self.vib_um * 1e-3 * np.sin(2 * np.pi * self.vib_hz * np.asarray(t) + self.vib_phase)
        x = x + self.runout_sync_um * 1e-3 * np.sin(theta + self.runout_phase)
        if rng is not None and self.runout_async_um:
            x = x + self.runout_async_um * 1e-3 * rng.standard_normal(np.shape(t))
        return x


# ---------------------------------------------------------------------------
# One physical build of the head
# ---------------------------------------------------------------------------


@dataclasses.dataclass
class Build:
    params: dict
    seed: int | None = None
    optics_model: str = "paraxial"
    adc_bits: int | None = None
    exposure_us: float | None = None
    cg_uV_per_e: float | None = None
    l1_bias: Callable | None = None           # X (mm) -> apparent shift (mm)
    thick_bias: Callable | None = None        # (R mm, surface, material) -> outward shift (mm)
    veil: float = 0.002                       # stray light fraction of bright level
    veil_grad_per_mm: float = 0.0
    flat_a2: float = 0.15                     # illumination falloff at the field ends
    bracket_um_per_K: float = 1.4             # head bracket: 60 mm Al 6060 * 23e-6/K
    sensor_lat_um_per_K: float = 0.5          # image-space lateral sensor-mount drift
    led_tc_per_K: float = -0.003              # green InGaN flux tempco (assumed)
    window_shift_mm: float = 0.0
    sigma_ill: float | None = None            # None -> params (source aperture)
    NA: float | None = None
    rx: Receiver | None = None
    sensor_kw: dict | None = None             # overrides of TCD1304 fields (ADC chain etc.)
    specks: list | None = None                # window specks: (X_mm, depth_frac, sigma_mm)
    specks_in_flat: bool = True               # were the specks there when the flat was taken
    ref_edge_X: float | None = None           # proposed fixed reference blade on the head
                                              # (dark for X > ref_edge_X), moves with the optics
    led_flux_W: float | None = None

    def __post_init__(self):
        p = self.params
        s = P.sim(p)
        j = self.seed is not None
        r = np.random.default_rng(self.seed if j else 12345)
        self.rx = self.rx or Receiver.build(p, seed=self.seed, model=self.optics_model)
        NA = self.NA or P.v(p, "receiver.NA_object")
        if j and self.NA is None:   # stop width tolerance (stencil ±10 µm on 0.9 mm)
            NA *= 1 + r.normal(0, 10e-3 / P.v(p, "receiver.stop_x_mm"))
        if self.sigma_ill is None:
            self.sigma_ill = round(P.sigma_ill(p), 4)
        self.optics = OpticsSettings(NA=round(NA, 6), sigma=self.sigma_ill,
                                     lam0=P.v(p, "source.wavelength_nm"),
                                     fwhm=P.v(p, "source.spectral_fwhm_nm"),
                                     n_lam=s["n_wavelengths"], n_src=s["n_source_points"])
        cg = self.cg_uV_per_e or s["sensor"]["conversion_uV_per_e"]
        if j and self.cg_uV_per_e is None:
            lo, hi = s["sensor"]["conversion_range_uV_per_e"]
            cg = float(np.exp(r.uniform(np.log(lo), np.log(hi))))
        kw = dict(self.sensor_kw or {})
        if self.adc_bits:
            kw["adc_bits"] = self.adc_bits
        self.sensor = TCD1304.from_params(p, cg_uV_per_e=cg, seed=(self.seed or 0) + 77, **kw)
        self.phot = Photometry.from_params(p, **({"led_flux_W": self.led_flux_W} if self.led_flux_W else {}))
        self.rate_e_per_s = self.phot.electrons_per_s(self.sensor.qe)
        if j:
            self.rate_e_per_s *= float(np.exp(r.normal(0, 0.2)))     # LED/opal/assembly spread
            self.flat_a2 = 0.15 * float(np.exp(r.normal(0, 0.3)))
            self.veil = 0.002 * float(np.exp(r.normal(0, 0.5)))
        if self.exposure_us is None:
            # auto-exposure: brightest pixel at ~75 % of full well
            self.exposure_us = float(np.clip(0.75 * self.sensor.full_well_e / self.rate_e_per_s * 1e6,
                                             20, 7000))
        self.frame_rate = s["timing"]["frame_rate_hz"]
        self.Xa = P.v(p, "receiver.optical_axis_X_mm")

    # -------------------------------------------------------------- rendering
    def flat(self, X):
        h = (X - self.Xa) / 29.2
        return 1 - self.flat_a2 * h ** 2

    def apparent(self, x_true, R=None, surface="polished", material="steel", outward=+1):
        x = np.asarray(x_true, float)
        if self.thick_bias is not None and R is not None:
            x = x + outward * self.thick_bias(R, surface, material)
        if self.l1_bias is not None:
            x = x + self.l1_bias(x)
        return x + self.window_shift_mm

    def render(self, features, rng, Y=0.0, dT=0.0, led_scale=1.0, exposure_us=None,
               before=None):
        """One frame (uint16[3694]).  features: list of feature tuples in head X (mm),
        or a list of such lists (sub-exposure positions for motion blur).  before: electrons
        of the frame before (self.last_e), for the lag of the shutter; None = same light."""
        exp_s = (exposure_us or self.exposure_us) * 1e-6
        rx = self.rx if not dT else self.rx.thermal(dT)
        Xu = rx.X_of_u(Y)
        # thermal lateral sensor drift (image space) -> shift in u
        du = self.sensor_lat_um_per_K * dT / self.sensor.pitch_um
        n = self.sensor.active_count
        sub = features if (features and isinstance(features[0], list)) else [features]
        # field-dependent defocus (field curvature of the traced receiver) evaluated at the
        # main edge of the frame, rounded to 0.5 mm for the ESF cache
        def _edge_X(fl):
            for ft in fl:
                if ft[0] in ("top", "bottom", "table2d"):
                    return ft[1] + (0.0 if ft[0] != "table2d" else 0.0)
                if ft[0] == "strip":
                    return ft[2]
            return self.Xa
        Xe = _edge_X(sub[0]) if sub and sub[0] else self.Xa
        if sub and sub[0] and sub[0][0][0] == "table2d":
            Xe = self.table_edge_X if getattr(self, "table_edge_X", None) is not None else self.Xa
        info = rx.info(np.array([Xe]), Y)
        defocus = float(np.asarray(info["defocus_obj_mm"]).ravel()[0])
        defocus = float(np.round(defocus * 2) / 2)

        def I_of_X(X):
            acc = 0.0
            for f in sub:
                # the flat is rendered without the blade (runtime would have to mask the
                # pixels that are dark in the flat; see docs/sim/report.md, gaps)
                ff = list(f) + ([("bottom", self.ref_edge_X)] if (self.ref_edge_X is not None and features) else [])
                acc = acc + edge_profile(self.optics, X, ff, defocus)
            acc = acc / len(sub)
            fl = self.flat(X)
            if self.specks and (features or self.specks_in_flat):
                for (xs, dep, sg) in self.specks:
                    fl = fl * (1 - dep * np.exp(-0.5 * ((X - xs) / sg) ** 2))
            return fl * acc + self.veil * fl.mean() + self.veil_grad_per_mm * (X - self.Xa)

        I = integrate_pixels(I_of_X, lambda u: Xu(u - du), n)
        e = I * self.rate_e_per_s * exp_s * led_scale * (1 + self.led_tc_per_K * dT)
        self.last_e = e
        return self.sensor.expose(e, exp_s, rng, before_e_active=before)

    def render_dark(self, rng, exposure_us=None):
        exp_s = (exposure_us or self.exposure_us) * 1e-6
        return self.sensor.expose(np.zeros(self.sensor.active_count), exp_s, rng)

    def render_flat(self, rng, Y=0.0, dT=0.0, exposure_us=None):
        return self.render([], rng, Y=Y, dT=dT, exposure_us=exposure_us)


# ---------------------------------------------------------------------------
# raw-v1 writer
# ---------------------------------------------------------------------------


def meta_dict(build: Build, kind="measure", **extra):
    s = build.sensor
    m = {
        "format": "intuiscan-raw-v1", "sensor": "TCD1304DG", "pixels": s.elements,
        "active_first": s.active_first, "active_count": s.active_count,
        "pitch_um": s.pitch_um, "adc_bits": s.adc_bits, "polarity": s.polarity,
        "dark_ref_pixels": list(s.dark_ref), "frame_rate_hz": build.frame_rate,
        "params_version": P.version(build.params), "source": "sim", "kind": kind,
        "notes": "synthetic capture, sim/e2e/scenes.py",
    }
    m.update(extra)
    return m


def write_capture(path, frames, aux_rows, meta, truth=None):
    path = Path(path)
    path.mkdir(parents=True, exist_ok=True)
    frames = np.asarray(frames, dtype="<u2")
    assert frames.ndim == 2 and frames.shape[1] == meta["pixels"]
    (path / "frames.u16").write_bytes(frames.tobytes())
    with open(path / "meta.json", "w") as f:
        json.dump(meta, f, indent=1)
    cols = ["frame", "t_us", "z_counts", "theta_counts", "exposure_us", "led_mA",
            "temp_head_C", "temp_lens_C", "flags"]
    with open(path / "aux.csv", "w") as f:
        f.write(",".join(cols) + "\n")
        for r in aux_rows:
            f.write(f"{r['frame']},{r['t_us']},{r['z_counts']},{r['theta_counts']},"
                    f"{r['exposure_us']:.0f},{r['led_mA']:.1f},{r['temp_head_C']:.2f},"
                    f"{r['temp_lens_C']:.2f},{r['flags']}\n")
    if truth is not None:
        with open(path / "truth.json", "w") as f:
            json.dump(truth, f, indent=0, default=float)


def read_capture(path):
    path = Path(path)
    meta = json.loads((path / "meta.json").read_text())
    fr = np.frombuffer((path / "frames.u16").read_bytes(), dtype="<u2").reshape(-1, meta["pixels"])
    import csv
    with open(path / "aux.csv") as f:
        aux = list(csv.DictReader(f))
    return meta, fr, aux


def write_dark_flat(build: Build, root, rng, n=64, Y=0.0, dT=0.0):
    root = Path(root)
    T = 20.0 + dT
    aux = lambda k: dict(frame=k, t_us=int(k * 1e6 / build.frame_rate), z_counts=0,
                         theta_counts=0, exposure_us=build.exposure_us, led_mA=350.0,
                         temp_head_C=T, temp_lens_C=T, flags=0)
    d = [build.render_dark(rng) for _ in range(n)]
    write_capture(root / "dark", d, [aux(k) for k in range(n)], meta_dict(build, "dark"))
    f = [build.render_flat(rng, Y=Y, dT=dT) for _ in range(n)]
    write_capture(root / "flat", f, [aux(k) for k in range(n)], meta_dict(build, "flat"))


# ---------------------------------------------------------------------------
# Capture of a scene
# ---------------------------------------------------------------------------

FIELD_LO = -4.2


@dataclasses.dataclass
class Shot:
    """Acquisition settings of one capture."""
    n: int = 50
    z0: float = -10.0                 # part z of the slice at t=0
    theta0: float = 0.0
    t0_s: float = 0.0                 # capture start time on the machine clock
    Y: float = 0.0                    # depth of the part axis (mm)
    dT: float = 0.0                   # head temperature offset from calibration (K)
    led_scale: float = 1.0
    sub_exposures: int = 3
    flat_ref: str = "../flat"
    dark_ref: str = "../dark"
    artifact_id: str | None = None


def capture(build: Build, machine: Machine, part: Part, shot: Shot, path, rng,
            table: Table2D | None = None, write=True):
    """Render a capture; returns (frames, aux, truth)."""
    fr = build.frame_rate
    exp_s = build.exposure_us * 1e-6
    w = 2 * np.pi * machine.rpm / 60.0
    slot = P.v(build.params, "receiver.field_mask_slot_um") * 1e-3 / abs(P.v(build.params, "receiver.magnification"))
    frames, aux, tr = [], [], []
    build.last_e = None
    for k in range(shot.n):
        t_mid = shot.t0_s + k / fr
        subs = []
        ts = t_mid + exp_s * (np.arange(shot.sub_exposures) + 0.5 - shot.sub_exposures / 2) / shot.sub_exposures
        tops, bots, xcs = [], [], []
        for t in ts:
            th = shot.theta0 + w * (t - shot.t0_s)
            z = shot.z0 + machine.vz * (t - shot.t0_s)
            xc = float(machine.Xc(z, t, th, rng)) - build.bracket_um_per_K * 1e-3 * shot.dT
            c = xc + float(part.centre_offset(th, z))
            if table is not None:
                x2, S2 = table.slot(z, slot)
                xtop = c + float(part.support(th, z, +1))  # nominal (envelope)
                Rz = 0.5 * float(part.D_at(z))
                shift = float(build.apparent(xtop, Rz, part.surface, part.material, +1)) - xtop
                f = [("table2d", c + shift, (x2, S2))]
                bot = None
            else:
                ht = float(part.support(th, z, +1))
                hb = float(part.support(th, z, -1))
                R = 0.5 * float(part.D_at(z))
                xtop = c + ht
                bot = c - hb
                at = float(build.apparent(xtop, R, part.surface, part.material, +1))
                if bot > FIELD_LO + 0.3:
                    ab = float(build.apparent(bot, R, part.surface, part.material, -1))
                    f = [("strip", ab, at)]
                else:
                    f = [("top", at)]
                    bot = None
            subs.append(f)
            tops.append(xtop)
            bots.append(bot)
            xcs.append(xc)
        frame = build.render(subs, rng, Y=shot.Y, dT=shot.dT, led_scale=shot.led_scale, before=build.last_e)
        # latched counters at the exposure midpoint, with latch jitter
        tl = t_mid + machine.jitter_us * 1e-6 * rng.standard_normal()
        th_l = shot.theta0 + w * (tl - shot.t0_s)
        z_l = shot.z0 + machine.vz * (tl - shot.t0_s)
        cpr = machine.enc_cpr
        aux.append(dict(frame=k, t_us=int(round((t_mid - shot.t0_s) * 1e6)),
                        z_counts=int(np.floor(z_l * 1e3 / machine.z_um_per_count)),
                        theta_counts=int(np.floor(np.mod(th_l, 2 * np.pi) / (2 * np.pi) * cpr)) % cpr,
                        exposure_us=build.exposure_us, led_mA=350.0 * shot.led_scale,
                        temp_head_C=20.0 + shot.dT, temp_lens_C=20.0 + shot.dT,
                        flags=int(np.any(frame == build.sensor.full_scale))))
        th_mid = shot.theta0 + w * (t_mid - shot.t0_s)
        z_mid = shot.z0 + machine.vz * (t_mid - shot.t0_s)
        bm = [b for b in bots if b is not None]
        tr.append(dict(frame=k, t_s=t_mid, z_mm=z_mid, theta_rad=float(np.mod(th_mid, 2 * np.pi)),
                       x_top_mm=float(np.mean(tops)), x_bottom_mm=(float(np.mean(bm)) if bm else None),
                       x_c_mm=float(np.mean(xcs)),
                       D_true_mm=float(part.D_at(z_mid)),
                       D_proj_mm=(float(np.mean(tops) - np.mean(bm)) if bm else None)))
        frames.append(frame)
    meta = meta_dict(build, "measure", z_um_per_count=machine.z_um_per_count,
                     theta_counts_per_rev=float(machine.enc_cpr), dark_capture=shot.dark_ref,
                     flat_capture=shot.flat_ref, **({"artifact_id": shot.artifact_id} if shot.artifact_id else {}))
    truth = dict(part=dataclasses.asdict(part), shot=dataclasses.asdict(shot), frames=tr,
                 note="SIMULATION GROUND TRUTH - the estimator must never read this file")
    if write:
        write_capture(path, frames, aux, meta, truth)
    return np.array(frames), aux, truth
