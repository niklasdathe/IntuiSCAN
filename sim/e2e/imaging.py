"""Physical optics of edge formation along X for the TLS-1 telecentric receiver.

Model (scalar, paraxial-or-better, 2-D cross-section x-y unless stated):

* Illumination: the opal diffuser makes the stencil source aperture a uniform,
  spatially incoherent source in the front focal plane of the collimator.  Each source
  point gives a plane wave of direction theta (rad, in X).  The source spans
  |theta| <= sigma*NA (fill factor sigma = NA_ill/NA_obj).  The Z extent of the source
  only decides how much light passes the Z extent of the stop (separable rect pupil and
  rect source, straight edge along Z), so for a straight edge the X image is computed
  with a 1-D source.  Spectrum: Gaussian of the LED FWHM sampled at Gauss-Hermite
  nodes; wavelengths add incoherently.
* Receiver: object-space telecentric 4f; the aperture stop sits in the back focal plane
  of L1 (Fourier plane), so the object-plane spectrum is filtered by the rect pupil
  |alpha| < NA (alpha = sine of the ray angle), with an optional pupil phase
  (defocus for an object Y offset, wavefront from the optics workstream).  Images are
  object-referred (sensor u = X * m / pitch handled by sensor/optics map).
* Objects: thin screens on an FFT grid (strips, pins, knife edges), or the exact
  2-D scattering solution of a circular cylinder (Mie series, PEC or Leontovich
  surface-impedance metal) for thick-object effects (silhouette + grazing
  reflection).  Phase/amplitude screens away from the object plane (L1 surface
  ripple, window specks, coolant film) are applied by propagating to the screen and
  back (exact for free space + ideal lenses, paraxial angular spectrum).

Units: mm for lengths unless the name says otherwise, rad for angles.
"""
from __future__ import annotations

import dataclasses
import functools
from typing import Callable, Sequence

import numpy as np
from scipy import special
from scipy.signal import czt

# ---------------------------------------------------------------------------
# Closed forms used as references (and as fast paths)
# ---------------------------------------------------------------------------


def fresnel_knife_edge(x, z, lam):
    """Intensity behind a straight opaque half-plane (opaque for x<0), plane wave I0=1,
    observation distance z.  Reference: Born & Wolf, Principles of Optics, 7th ed.,
    §8.7.3 (Fresnel diffraction at a straight edge); Hecht, Optics 5th ed., §10.3.
    I = 1/2 [ (C(w)+1/2)^2 + (S(w)+1/2)^2 ],  w = x sqrt(2/(lam z))."""
    w = np.asarray(x) * np.sqrt(2.0 / (lam * z))
    S, C = special.fresnel(w)
    return 0.5 * ((C + 0.5) ** 2 + (S + 0.5) ** 2)


def coherent_edge_analytic(x, NA, lam, theta=0.0):
    """Complex amplitude image of an ideal edge (transmission 1 for x>0) under a tilted
    plane wave theta, ideal 1-D rect pupil |alpha|<NA.  Reference: Goodman,
    Introduction to Fourier Optics 3rd ed., §6.5 (coherent edge response,
    1/2 + Si(.)/pi), generalised to oblique incidence: the edge spectrum
    1/2 delta(f) + 1/(i 2 pi f) is integrated over the shifted passband
    [a, b] = [-NA-theta, NA-theta]/lam, which adds a Ci term when |a| != b."""
    k = 2 * np.pi / lam
    x = np.asarray(x, float)
    a, b = -NA - theta, NA - theta
    si_b, _ = special.sici(k * b * x)
    si_a, _ = special.sici(k * a * x)
    ax = np.maximum(np.abs(x), 1e-300)
    _, ci_b = special.sici(k * abs(b) * ax)
    _, ci_a = special.sici(k * abs(a) * ax)
    direct = 0.5 if (a < 0 < b) else 0.0
    cos_term = np.where(np.abs(x) > 0, ci_b - ci_a, np.log(abs(b) / abs(a)) if a and b else 0.0)
    return np.exp(1j * k * theta * x) * (direct + (si_b - si_a) / (2 * np.pi)
                                         - 1j * cos_term / (2 * np.pi))


def incoherent_edge_analytic(x, NA, lam):
    """Incoherent edge-spread function of a 1-D rect pupil (triangle OTF, cutoff
    2NA/lam).  Reference: Goodman, Introduction to Fourier Optics 3rd ed., §6.3:
    PSF = (a/pi) sinc^2,  a = k NA;  ESF = 1/2 + [Si(2ax) - sin^2(ax)/(ax)]/pi."""
    a = 2 * np.pi / lam * NA
    x = np.asarray(x, float)
    ax = a * x
    si, _ = special.sici(2 * ax)
    with np.errstate(invalid="ignore", divide="ignore"):
        t = np.where(np.abs(ax) > 1e-12, np.sin(ax) ** 2 / ax, 0.0)
    return 0.5 + (si - t) / np.pi


# ---------------------------------------------------------------------------
# Sampling of spectrum and source
# ---------------------------------------------------------------------------


def spectrum_samples(lam0_nm: float, fwhm_nm: float, n: int):
    """Gaussian LED spectrum sampled at n Gauss-Hermite nodes -> (lam_mm, weights)."""
    if n <= 1 or fwhm_nm <= 0:
        return np.array([lam0_nm * 1e-6]), np.array([1.0])
    s = fwhm_nm / (2 * np.sqrt(2 * np.log(2)))
    xh, wh = np.polynomial.hermite_e.hermegauss(n)
    lam = (lam0_nm + s * xh) * 1e-6
    return lam, wh / wh.sum()


def source_samples(NA: float, sigma: float, n: int, center: float = 0.0, rule: str = "gl"):
    """Uniform 1-D source |theta - center| <= sigma*NA -> (theta, weights), sum w = 1.

    rule 'gl' (default): Gauss-Legendre on the segments split at the pupil edges
    theta = +-NA.  The coherent edge image of one plane wave has a logarithmic
    singularity when theta -> +-NA (Ci term of coherent_edge_analytic), so a
    rule that puts nodes near the pupil edge by chance converges erratically; splitting
    there makes the singularity an (integrable) end-point one.  n = total nodes
    (distributed over the segments in proportion to their width, >= 2 each).
    rule 'mid': midpoint rule (for comparison)."""
    if n <= 1 or sigma <= 0:
        return np.array([center]), np.array([1.0])
    a, b = -sigma * NA, sigma * NA
    if rule == "mid":
        edges = np.linspace(a, b, n + 1)
        th = 0.5 * (edges[1:] + edges[:-1]) + center
        return th, np.full(n, 1.0 / n)
    cuts = [a] + [c for c in (-NA - center, NA - center) if a < c < b] + [b]
    th, w = [], []
    width = b - a
    for lo, hi in zip(cuts[:-1], cuts[1:]):
        m = max(2, int(round(n * (hi - lo) / width)))
        xg, wg = np.polynomial.legendre.leggauss(m)
        th.append(0.5 * (hi - lo) * xg + 0.5 * (hi + lo))
        w.append(0.5 * (hi - lo) * wg / width)
    return np.concatenate(th) + center, np.concatenate(w)


# ---------------------------------------------------------------------------
# Free-space propagation
# ---------------------------------------------------------------------------


def transfer_function(f, lam, z):
    """Angular-spectrum transfer function (exact scalar, evanescent dropped), carrier
    removed: H = exp(i k z (sqrt(1-(lam f)^2) - 1)).  Reference: Goodman §3.10."""
    a2 = (lam * f) ** 2
    root = np.sqrt(np.clip(1 - a2, 0, None))
    H = np.exp(1j * 2 * np.pi / lam * z * (root - 1))
    return np.where(a2 < 1, H, 0)


def angular_spectrum_propagate(u, dx, lam, z):
    f = np.fft.fftfreq(len(u), dx)
    return np.fft.ifft(np.fft.fft(u) * transfer_function(f, lam, z))


# ---------------------------------------------------------------------------
# Screens away from the object plane
# ---------------------------------------------------------------------------


@dataclasses.dataclass
class Screen:
    """Complex screen s(x) located a distance d (mm, along +Y) behind the object plane.
    s may depend on wavelength (callable lam -> array on the grid)."""

    d_mm: float
    s: Callable[[float], np.ndarray] | np.ndarray

    def at(self, lam):
        return self.s(lam) if callable(self.s) else self.s


# ---------------------------------------------------------------------------
# 1-D partially coherent imager (thin screens on an FFT grid)
# ---------------------------------------------------------------------------


@dataclasses.dataclass
class Imager:
    NA: float = 0.003
    sigma: float = 1.5
    lam0_nm: float = 525.0
    fwhm_nm: float = 30.0
    n_lam: int = 5
    n_src: int = 200
    defocus_mm: float = 0.0          # object Y offset (+ towards receiver)
    pupil_phase: Callable | None = None  # f(alpha, lam) -> phase (rad)
    ill_center: float = 0.0          # illumination centroid tilt (rad), e.g. window wedge

    @classmethod
    def from_params(cls, p, **kw):
        from . import params as P
        s = P.sim(p)
        base = dict(
            NA=P.v(p, "receiver.NA_object"),
            sigma=P.sigma_ill(p),
            lam0_nm=P.v(p, "source.wavelength_nm"),
            fwhm_nm=P.v(p, "source.spectral_fwhm_nm"),
            n_lam=s["n_wavelengths"],
            n_src=s["n_source_points"],
        )
        base.update(kw)
        return cls(**base)

    def samples(self):
        lam, wl = spectrum_samples(self.lam0_nm, self.fwhm_nm, self.n_lam)
        th, ws = source_samples(self.NA, self.sigma, self.n_src, self.ill_center)
        return lam, wl, th, ws

    def pupil(self, alpha, lam, dalpha=0.0):
        """Rect pupil |alpha| < NA with an area-weighted (anti-aliased) edge of one
        frequency bin, times defocus and wavefront phase."""
        if dalpha > 0:
            P = np.clip((self.NA - np.abs(alpha)) / dalpha + 0.5, 0, 1).astype(complex)
        else:
            P = (np.abs(alpha) < self.NA).astype(complex)
        if self.defocus_mm:
            # object at Y = +dy: its field reaches the focal plane Y=0 after -dy
            P *= np.exp(1j * 2 * np.pi / lam * (-self.defocus_mm) *
                        (np.sqrt(np.clip(1 - alpha ** 2, 0, None)) - 1))
        if self.pupil_phase is not None:
            P *= np.exp(1j * self.pupil_phase(alpha, lam))
        return P

    def image(self, t, dx, screens: Sequence[Screen] = ()):
        """Object-referred image intensity of transmission t (periodic grid, step dx).

        Oblique illumination theta is handled in the frame co-moving with the tilted
        wave: |U|^2 is unchanged if, instead of multiplying the object by
        exp(i k theta x), every transfer function is evaluated at the shifted frequency
        f + theta/lam (exact for the angular spectrum; the lateral walk-off theta*d to
        a screen at distance d is contained in H(f + theta/lam; d)).  No snapping of
        tilts to the grid is needed.  Normalised so that an empty field with every
        source point inside the pupil gives 1."""
        t = np.asarray(t, complex)
        N = len(t)
        x = (np.arange(N) - N // 2) * dx
        f = np.fft.fftfreq(N, dx)
        df = 1.0 / (N * dx)
        lam_s, wl, th_s, ws = self.samples()
        I = np.zeros(N)
        T0 = np.fft.fft(t)
        for lam, w1 in zip(lam_s, wl):
            scr = [(sc.d_mm, sc.at(lam)) for sc in screens]
            for th, w2 in zip(th_s, ws):
                fs = f + th / lam
                P = self.pupil(lam * fs, lam, lam * df)
                if scr:
                    Tk = T0
                    for d, s in scr:
                        u = np.fft.ifft(Tk * transfer_function(fs, lam, d)) * s
                        Tk = np.fft.fft(u) * transfer_function(fs, lam, -d)
                    U = np.fft.ifft(Tk * P)
                else:
                    U = np.fft.ifft(T0 * P)
                I += w1 * w2 * np.abs(U) ** 2
        return x, I


# ---------------------------------------------------------------------------
# Objects on the grid
# ---------------------------------------------------------------------------


def grid(window_mm=16.384, dx_mm=0.001):
    N = int(round(window_mm / dx_mm))
    N += N % 2
    return (np.arange(N) - N // 2) * dx_mm, dx_mm


def pin_transmission(x, x_lo, x_hi, soft_um=0.0):
    """Opaque strip x_lo < x < x_hi (projected pin/wire), area-weighted sub-sample
    edges (exact grid-averaged transmission)."""
    dx = x[1] - x[0]
    # fraction of each cell inside (x_lo, x_hi)
    lo = np.clip(x - dx / 2, x_lo, x_hi)
    hi = np.clip(x + dx / 2, x_lo, x_hi)
    covered = (hi - lo) / dx
    return 1.0 - covered


# ---------------------------------------------------------------------------
# Edge location in a sampled intensity profile
# ---------------------------------------------------------------------------


def crossings(x, I, level):
    """All linear-interpolated crossings of I through level -> (positions, signs)."""
    s = I - level
    idx = np.nonzero(np.sign(s[:-1]) * np.sign(s[1:]) < 0)[0]
    xs = x[idx] - s[idx] * (x[idx + 1] - x[idx]) / (s[idx + 1] - s[idx])
    return xs, np.sign(s[idx + 1] - s[idx])


def edge_at(x, I, level, near, polarity=None):
    xs, sg = crossings(x, I, level)
    if polarity is not None:
        xs = xs[sg == polarity]
    if len(xs) == 0:
        return np.nan
    return xs[np.argmin(np.abs(xs - near))]


# ---------------------------------------------------------------------------
# Exact 2-D cylinder scattering (thick object: silhouette + grazing reflection)
# ---------------------------------------------------------------------------

# Complex refractive indices at ~525 nm (for the Leontovich impedance boundary).
# Fe: Johnson & Christy, Phys. Rev. B 9, 5056 (1974), ~2.4 eV, n~2.9, k~3.0 (UNVERIFIED
# transcription, steel approximated by iron).  Al: Rakic, Appl. Opt. 34, 4755 (1995),
# n~0.93, k~6.3 (UNVERIFIED transcription).
METALS = {"steel": 2.9 + 3.0j, "aluminium": 0.93 + 6.3j, "pec": None}


def mie_coefficients(kR: float, pol: str = "E", m: complex | None = None, nmax=None):
    """Scattering coefficients c_n (n = 0..N) of a circular cylinder, normal incidence,
    u_tot = sum_n i^n [J_n(kr) + c_n H_n(kr)] e^{in phi}, time factor e^{-i w t}.
    pol 'E': E along the axis (Dirichlet for PEC); 'H': H along the axis (Neumann).
    m: complex index for a Leontovich surface-impedance boundary (None = PEC).
    Reference: Bohren & Huffman, Absorption and Scattering of Light by Small
    Particles (1983) §8.4; Senior & Volakis, Approximate Boundary Conditions in
    Electromagnetics (1995) ch. 2 (impedance condition)."""
    if nmax is None:
        nmax = int(kR + 15 * kR ** (1 / 3) + 20)
    n = np.arange(nmax + 1)
    J = special.jv(n, kR)
    Y = special.yv(n, kR)
    Jp = special.jvp(n, kR)
    Yp = special.yvp(n, kR)
    with np.errstate(all="ignore"):
        if pol == "E":
            if m is None:
                c = -J / (J + 1j * Y)
            else:
                b = -1j / m          # u + (1/(i k m)) du/dr = 0
                c = -(J + b * Jp) / ((J + b * Jp) + 1j * (Y + b * Yp))
        else:
            if m is None:
                c = -Jp / (Jp + 1j * Yp)
            else:
                b = 1j / m           # du/dr + (i k / m) u = 0
                c = -(Jp + b * J) / ((Jp + b * J) + 1j * (Yp + b * Y))
    c = np.where(np.isfinite(c), c, 0)
    return c


def mie_T(c, phi):
    """Far-field amplitude T(phi) = c_0 + 2 sum c_n cos(n phi),
    u_s ~ sqrt(2/(pi k r)) exp(i(kr - pi/4)) T(phi)."""
    phi = np.atleast_1d(phi)
    n = np.arange(1, len(c))
    out = np.full(phi.shape, c[0], complex)
    for i0 in range(0, len(phi), 256):
        ph = phi[i0:i0 + 256]
        out[i0:i0 + 256] += 2 * (np.cos(np.outer(ph, n)) @ c[1:])
    return out


def mie_T_grid(c, phi0, dphi, n):
    """mie_T on the uniform grid phi0 + j*dphi (j < n) by the chirp-z transform:
    sum c_m e^{i m phi} + sum c_m e^{-i m phi} - c_0.  O(N log N) instead of O(N n), which
    makes kR = 6e5 (a 100 mm cylinder in green light) affordable.
    Reference: Rabiner, Schafer & Rader, The Chirp z-Transform Algorithm (1969)."""
    def half(s):
        return czt(c, m=n, w=np.exp(1j * s * dphi), a=np.exp(-1j * s * phi0))
    return half(1) + half(-1) - c[0]


def mie_image(R, x, NA, lam_s, wl, th_s, ws, pol="E", m=None, defocus_mm=0.0,
              n_alpha=None, pupil_phase=None):
    """Object-referred image intensity of a cylinder of radius R (axis at x=0, Y=0)
    through the rect pupil |alpha|<NA.  Plane-wave spectrum of the scattered field in
    the forward half space: A(alpha) = T(phi)/(pi cos phi), alpha = sin phi (stationary
    phase of the 2-D angular spectrum; Goodman §3.10, Bohren & Huffman §8.4).
    T is evaluated once per wavelength on a fine phi grid (step 1/(16 kR)) and
    interpolated for each illumination angle (rotational symmetry: T_theta(phi) =
    T(phi - theta))."""
    x = np.asarray(x, float)
    I = np.zeros(len(x))
    thmax = float(np.max(np.abs(th_s))) if len(th_s) else 0.0
    for lam, w1 in zip(lam_s, wl):
        k = 2 * np.pi / lam
        c = mie_coefficients(k * R, pol, m)
        na = n_alpha or int(max(400, 2 * NA * k * R * 8))
        al = np.linspace(-NA, NA, na + 1)
        al = 0.5 * (al[1:] + al[:-1])
        dal = al[1] - al[0]
        span = np.arcsin(NA) + thmax + 1e-4
        step = min(1 / (16 * k * R), dal)
        phig = np.arange(-span, span + step, step)
        Tg = mie_T_grid(c, phig[0], step, len(phig))
        P = np.ones_like(al, complex)
        if defocus_mm:
            P *= np.exp(1j * k * (-defocus_mm) * (np.sqrt(1 - al ** 2) - 1))
        if pupil_phase is not None:
            P *= np.exp(1j * pupil_phase(al, lam))
        E = np.exp(1j * k * np.outer(x, al))              # (Nx, Na)
        cosa = np.cos(np.arcsin(al))
        th_a, w_a = np.asarray(th_s, float), np.asarray(ws, float)
        for j0 in range(0, len(th_a), 50):               # illumination angles, 50 at a time
            th, w2 = th_a[j0:j0 + 50], w_a[j0:j0 + 50]
            phi = np.arcsin(al)[:, None] - th
            T = np.interp(phi, phig, Tg.real) + 1j * np.interp(phi, phig, Tg.imag)
            U = E @ (T / (np.pi * cosa[:, None]) * P[:, None]) * dal
            P0 = (np.abs(th) < NA).astype(complex)
            if defocus_mm:
                P0 *= np.exp(1j * k * (-defocus_mm) * (np.sqrt(1 - th ** 2) - 1))
            if pupil_phase is not None:
                P0 *= np.exp(1j * pupil_phase(th, lam))
            U += P0 * np.exp(1j * k * np.outer(x, th))
            I += w1 * (np.abs(U) ** 2 @ w2)
    return I


def kirchhoff_strip_image(R, x, NA, lam_s, wl, th_s, ws, defocus_mm=0.0, n_alpha=None):
    """Same as mie_image but with the thin-screen (Kirchhoff) opaque strip |x|<R,
    A(alpha) = -sin(k (alpha-theta) R)/(pi (alpha-theta)).  Reference: Goodman §4.4
    (Fraunhofer pattern of a slit) with Babinet's principle (Born & Wolf §8.3.3)."""
    I = np.zeros(len(x))
    for lam, w1 in zip(lam_s, wl):
        k = 2 * np.pi / lam
        na = n_alpha or int(max(400, 2 * NA * k * R * 8))
        al = np.linspace(-NA, NA, na + 1)
        al = 0.5 * (al[1:] + al[:-1])
        dal = al[1] - al[0]
        P = np.ones_like(al, complex)
        if defocus_mm:
            P *= np.exp(1j * k * (-defocus_mm) * (np.sqrt(1 - al ** 2) - 1))
        E = np.exp(1j * k * np.outer(x, al))
        for th, w2 in zip(th_s, ws):
            d = al - th
            A = -R * k / np.pi * np.sinc(k * d * R / np.pi)
            U = E @ (A * P) * dal
            if abs(th) < NA:
                U = U + np.exp(1j * k * th * x)
            I += w1 * w2 * np.abs(U) ** 2
    return I


# ---------------------------------------------------------------------------
# 2-D (x, z) thin-screen imager: grooves, shoulders, feed marks, field-mask slice
# ---------------------------------------------------------------------------


def image_2d(t, dx, dz, NA_x, NA_z, sigma, lam_s, wl, n_src=6, defocus_mm=0.0):
    """Partially coherent image of a 2-D thin screen t[z, x] with a separable rect pupil
    and a separable rect source (sigma in both axes); tilts by shifted pupils with
    anti-aliased edges (see Imager.image)."""
    Nz, Nx = t.shape
    fx = np.fft.fftfreq(Nx, dx)
    fz = np.fft.fftfreq(Nz, dz)
    T = np.fft.fft2(t)
    I = np.zeros(t.shape)
    for lam, w1 in zip(lam_s, wl):
        thx, wx = source_samples(NA_x, sigma, n_src)
        thz, wz = source_samples(NA_z, sigma, n_src)
        for tx, w2 in zip(thx, wx):
            ax = lam * (fx + tx / lam)
            Px = np.clip((NA_x - np.abs(ax)) / (lam * (fx[1] - fx[0])) + 0.5, 0, 1)
            if not Px.any():
                continue
            for tz, w3 in zip(thz, wz):
                az = lam * (fz + tz / lam)
                Pz = np.clip((NA_z - np.abs(az)) / (lam * (fz[1] - fz[0])) + 0.5, 0, 1)
                P = (Pz[:, None] * Px[None, :]).astype(complex)
                if defocus_mm:
                    P *= np.exp(1j * 2 * np.pi / lam * (-defocus_mm) *
                                (np.sqrt(np.clip(1 - ax[None, :] ** 2 - az[:, None] ** 2, 0, None)) - 1))
                U = np.fft.ifft2(T * P)
                I += w1 * w2 * w3 * np.abs(U) ** 2
    return I


# ---------------------------------------------------------------------------
# Disturbances: windows, contamination, coolant film, stray light
# ---------------------------------------------------------------------------


def window_tilt_shift_mm(thickness_mm, tilt_rad, n=1.52):
    """Lateral shift of rays by a tilted plane-parallel plate.  Reference: Smith,
    Modern Optical Engineering 4th ed., §4.2: D = t sin(I)(1 - cos I/(n cos I'))."""
    I = tilt_rad
    Ip = np.arcsin(np.sin(I) / n)
    return thickness_mm * np.sin(I) * (1 - np.cos(I) / (n * np.cos(Ip)))


def speck_screen(x, centers_mm, diam_um):
    """Opaque circular specks (projected 1-D: chord-weighted opacity over the Z extent of
    the pixel's footprint is approximated by full opacity over the diameter)."""
    s = np.ones_like(x, complex)
    for c, d in zip(np.atleast_1d(centers_mm), np.atleast_1d(diam_um)):
        s[np.abs(x - c) < d * 5e-4] = 0
    return s


def film_screen(x, thickness_um_fn, n_film=1.33):
    """Phase screen of a liquid film of thickness h(x) on a window (light passes once)."""
    h = thickness_um_fn(x) * 1e-3
    return lambda lam: np.exp(1j * 2 * np.pi / lam * (n_film - 1) * h)


def add_stray(x, I, bright, veil_frac=0.0, gradient_per_mm=0.0, ghost_frac=0.0,
              ghost_blur_mm=0.0, ghost_shift_mm=0.0):
    """Veiling glare (uniform), a linear gradient, and a defocused ghost copy of the
    image (double reflection between uncoated surfaces)."""
    out = I + bright * (veil_frac + gradient_per_mm * x)
    if ghost_frac:
        dx = x[1] - x[0]
        g = np.interp(x - ghost_shift_mm, x, I)
        if ghost_blur_mm > 0:
            n = int(3 * ghost_blur_mm / dx)
            kx = np.arange(-n, n + 1) * dx
            ker = np.exp(-0.5 * (kx / ghost_blur_mm) ** 2)
            g = np.convolve(g, ker / ker.sum(), mode="same")
        out = out + ghost_frac * g
    return out


@functools.lru_cache(maxsize=64)
def _cached_knife_esf(NA, sigma, lam0, fwhm, n_lam, n_src, defocus, dx, window):
    imgr = Imager(NA=NA, sigma=sigma, lam0_nm=lam0, fwhm_nm=fwhm, n_lam=n_lam,
                  n_src=n_src, defocus_mm=defocus)
    x, d = grid(window, dx)
    w = window / 4
    t = pin_transmission(x, -w, 0.0)      # strip [-w, 0]: edge of interest at 0
    x, I = imgr.image(t, d)
    return x, I


def knife_esf(NA=0.003, sigma=1.5, lam0=525.0, fwhm=30.0, n_lam=5, n_src=200,
              defocus=0.0, dx=0.001, window=16.384):
    """Edge-spread (dark x<0 -> bright x>0) of a thin knife edge at x=0; returns the
    profile restricted to x > -window/8 (away from the auxiliary far edge)."""
    x, I = _cached_knife_esf(NA, sigma, lam0, fwhm, n_lam, n_src, defocus, dx, window)
    sel = (x > -window / 8) & (x < window / 4)
    return x[sel], I[sel]
