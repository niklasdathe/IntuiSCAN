"""Toshiba TCD1304DG line-CCD model: pixel integration, exposure, motion blur, photon
budget, shot/read/dark noise, PRNU/DSNU, saturation, inverted video output, ADC.

Datasheet numbers (Toshiba TCD1304DG datasheet, typical values; transcription from the
2019 edition, UNVERIFIED — check against the datasheet in hand):
  3694 output elements: D0..D31 (32 dummy, of which 13 light-shielded, D16..D28 used as
  optical black here), S1..S3648 active, D32..D45 (14 dummy); pitch 8 µm, height 200 µm;
  sensitivity R = 160 V/(lx s) (2856 K source), saturation output voltage 600 mV,
  saturation exposure 0.004 lx s, dark signal 2 mV (25 C, t_INT = 10 ms), PRNU ≤ 10 %,
  output DC level ~2.5 V; output voltage FALLS with light (signal subtracts from OS DC).
The conversion gain (µV/e) is not in the datasheet.  It is estimated below from the
sensitivity and an illuminant-A photon count and carried as a range.
"""
from __future__ import annotations

import dataclasses

import numpy as np

H_PLANCK = 6.62607015e-34
C_LIGHT = 2.99792458e8


def conversion_gain_estimate(qe_eff=(0.25, 0.6), sens_V_per_lxs=160.0, pixel_area_m2=8e-6 * 200e-6):
    """Estimate conversion gain from datasheet sensitivity.  Illuminant A (2856 K):
    a Planck spectrum normalised to 1 lx, integrated over 400-1000 nm (silicon response
    window, IR-cut not stated), gives photons/(m^2 s lx).  Reference: CIE 15:2004
    (illuminant A, V(lambda) normalisation 683 lm/W); Planck's law.  Returns
    (photons_per_lxs_per_pixel, [cg_lo, cg_hi] µV/e, [fw_lo, fw_hi] e)."""
    lam = np.linspace(380e-9, 1000e-9, 2000)
    T = 2856.0
    B = 1 / lam ** 5 / (np.exp(H_PLANCK * C_LIGHT / (lam * 1.380649e-23 * T)) - 1)
    # CIE photopic V(lambda): Gaussian approximation peak 555 nm (sufficient for an
    # order-of-magnitude range; tagged calculated/approx)
    V = 1.019 * np.exp(-285.4 * (lam * 1e6 - 0.559) ** 2)
    lm_per_W = 683 * np.trapezoid(B * V, lam) / np.trapezoid(B, lam)
    # 1 lx -> W/m^2 (over 380-1000 nm) -> photons
    W = 1.0 / lm_per_W
    ph_per_J = np.trapezoid(B * lam / (H_PLANCK * C_LIGHT), lam) / np.trapezoid(B, lam)
    photons = W * ph_per_J * pixel_area_m2               # per lx s per pixel
    e_lo, e_hi = photons * qe_eff[0], photons * qe_eff[1]
    cg = sorted([sens_V_per_lxs / e_hi * 1e6, sens_V_per_lxs / e_lo * 1e6])
    fw = [0.6 / (cg[1] * 1e-6), 0.6 / (cg[0] * 1e-6)]
    return photons, cg, fw


@dataclasses.dataclass
class TCD1304:
    elements: int = 3694
    active_first: int = 32
    active_count: int = 3648
    pitch_um: float = 8.0
    height_um: float = 200.0
    mask_slot_um: float = 50.0
    vsat_mV: float = 600.0
    cg_uV_per_e: float = 12.0
    qe: float = 0.55
    read_noise_mV: float = 1.0
    dark_mV_per_10ms: float = 2.0
    dark_doubling_K: float = 7.0
    prnu_rms: float = 0.03
    dsnu_mV: float = 0.5
    adc_bits: int = 12
    adc_vref_mV: float = 3300.0
    analog_gain: float = 4.0
    dark_level_counts: int = 3600
    dark_ref: tuple = (16, 28)
    temp_C: float = 25.0
    seed: int = 0

    @classmethod
    def from_params(cls, p, **kw):
        from . import params as P
        s = P.sim(p)["sensor"]
        base = dict(
            elements=s["elements"], active_first=s["active_first"],
            active_count=P.v(p, "sensor.pixels_active"), pitch_um=P.v(p, "sensor.pitch_um"),
            height_um=P.v(p, "sensor.pixel_height_um"),
            mask_slot_um=P.v(p, "receiver.field_mask_slot_um"),
            vsat_mV=P.v(p, "sensor.saturation_mV"), cg_uV_per_e=s["conversion_uV_per_e"],
            qe=s["qe_525nm"], read_noise_mV=P.v(p, "sensor.dark_noise_mV_rms"),
            prnu_rms=P.v(p, "sensor.prnu_pct") / 100.0, dsnu_mV=s["dsnu_mV_rms"],
            adc_bits=P.v(p, "sensor.adc_bits"), adc_vref_mV=s["adc_vref_mV"],
            analog_gain=s["analog_gain"], dark_level_counts=s["dark_level_counts"],
            dark_ref=tuple(s["dark_ref_pixels"]),
        )
        base.update(kw)
        return cls(**base)

    def __post_init__(self):
        r = np.random.default_rng(self.seed)
        self.prnu = 1 + self.prnu_rms * r.standard_normal(self.elements)
        self.dsnu_e = np.abs(self.dsnu_mV * 1e3 / self.cg_uV_per_e * r.standard_normal(self.elements))
        self.lsb_mV = self.adc_vref_mV / 2 ** self.adc_bits
        # scale analog gain so that saturation still fits the ADC (leave 2 % headroom)
        if self.adc_bits != 12:
            self.dark_level_counts = int(round(self.dark_level_counts * 2 ** (self.adc_bits - 12)))

    @property
    def full_well_e(self):
        return self.vsat_mV * 1e3 / self.cg_uV_per_e

    @property
    def active(self):
        return slice(self.active_first, self.active_first + self.active_count)

    def dark_e_per_s(self):
        base = self.dark_mV_per_10ms * 1e3 / self.cg_uV_per_e / 0.010
        return base * 2 ** ((self.temp_C - 25.0) / self.dark_doubling_K)

    def expose(self, mean_e_active, exposure_s, rng, mean_e_dummy=None):
        """Electrons -> counts for one frame.  mean_e_active: expected photo-electrons
        per active pixel (already integrated over pixel area and exposure)."""
        e = np.zeros(self.elements)
        e[self.active] = np.clip(mean_e_active, 0, None) * self.prnu[self.active]
        if mean_e_dummy is not None:
            e[self.active_first + self.active_count:] = mean_e_dummy
        dark = (self.dark_e_per_s() * exposure_s + self.dsnu_e)
        sig = rng.poisson(e + dark).astype(float)
        sig = np.minimum(sig, self.full_well_e)
        v_mV = sig * self.cg_uV_per_e * 1e-3 + self.read_noise_mV * rng.standard_normal(self.elements)
        counts = self.dark_level_counts - v_mV * self.analog_gain / self.lsb_mV
        counts = np.clip(np.round(counts), 0, 2 ** self.adc_bits - 1)
        return counts.astype(np.uint16)

    def counts_to_e(self, counts):
        return (self.dark_level_counts - counts.astype(float)) * self.lsb_mV / self.analog_gain \
            / (self.cg_uV_per_e * 1e-3)


def integrate_pixels(I_of_X, u_to_X, n_active, oversample=8):
    """Average an object-space intensity function over each pixel's aperture.
    u_to_X maps active-pixel coordinate (0 = centre of first active pixel) to X (mm)."""
    sub = (np.arange(oversample) + 0.5) / oversample - 0.5
    u = (np.arange(n_active)[:, None] + sub[None, :]).ravel()
    return I_of_X(u_to_X(u)).reshape(n_active, oversample).mean(axis=1)


@dataclasses.dataclass
class Photometry:
    """LED radiance through stencil source aperture, collimator, object field, stop,
    field mask onto one pixel.  Etendue bookkeeping (Lambertian opal secondary source):
    E_obj_accepted = L * T * Omega_stop, Omega_stop = (stop_x/f1)(stop_z/f1) when the
    source overfills the stop (sigma >= 1).  Reference: Boyd, Radiometry and the
    Detection of Optical Radiation (1983) ch. 5 (conservation of radiance / etendue)."""

    led_flux_W: float = 0.18
    diffuser_T: float = 0.40
    spot_diam_mm: float = 4.0
    optics_T: float = 0.80
    window_T: float = 0.92
    lam_nm: float = 525.0
    NA_x: float = 0.003
    NA_z: float = 0.003
    sigma: float = 1.5
    obj_pixel_um: float = 16.0
    obj_slice_um: float = 100.0

    def radiance(self):
        A = np.pi * (self.spot_diam_mm * 1e-3 / 2) ** 2
        return self.diffuser_T * self.led_flux_W / (np.pi * A)   # W / (m^2 sr)

    def pixel_power_W(self):
        f = min(1.0, self.sigma)  # fraction of the stop filled in each axis
        omega = (2 * self.NA_x * f) * (2 * self.NA_z * f)
        A_obj = self.obj_pixel_um * 1e-6 * self.obj_slice_um * 1e-6
        return self.radiance() * omega * A_obj * self.optics_T * self.window_T

    def electrons_per_s(self, qe):
        ph = self.pixel_power_W() / (H_PLANCK * C_LIGHT / (self.lam_nm * 1e-9))
        return ph * qe

    @classmethod
    def from_params(cls, p, **kw):
        from . import params as P
        s = P.sim(p)["photometry"]
        NA = P.v(p, "receiver.NA_object")
        m = abs(P.v(p, "receiver.magnification"))
        base = dict(led_flux_W=s["led_flux_W"], diffuser_T=s["diffuser_transmission"],
                    spot_diam_mm=s["diffuser_spot_diam_mm"], optics_T=s["optics_transmission"],
                    window_T=s["window_transmission"], lam_nm=P.v(p, "source.wavelength_nm"),
                    NA_x=NA, NA_z=NA, sigma=P.sigma_ill(p),
                    obj_pixel_um=P.v(p, "sensor.pitch_um") / m,
                    obj_slice_um=P.v(p, "receiver.field_mask_slot_um") / m)
        base.update(kw)
        return cls(**base)
