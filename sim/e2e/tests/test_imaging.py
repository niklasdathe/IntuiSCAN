"""Validation of sim/e2e/imaging.py against closed-form results."""
import numpy as np
import pytest

from sim.e2e import imaging as im

LAM = 525e-6  # mm


def test_fresnel_knife_edge_angular_spectrum():
    # Reference: Born & Wolf, Principles of Optics 7th ed. §8.7.3; Hecht, Optics 5th ed.
    # §10.3.7 — Fresnel straight-edge diffraction, I = 1/2[(C+1/2)^2+(S+1/2)^2],
    # I(0) = I0/4 at the geometric shadow boundary.
    x, dx = im.grid(65.536, 0.002)
    t = im.pin_transmission(x, -30.0, 0.0)
    z = 100.0
    I = np.abs(im.angular_spectrum_propagate(t.astype(complex), dx, LAM, z)) ** 2
    ref = im.fresnel_knife_edge(x, z, LAM)
    sel = np.abs(x) < 0.6
    assert np.max(np.abs(I[sel] - ref[sel])) < 0.01
    assert abs(np.interp(0.0, x, I) - 0.25) < 0.005
    # closed form itself: exactly 1/4 at w = 0
    assert im.fresnel_knife_edge(0.0, z, LAM) == pytest.approx(0.25, abs=1e-12)


@pytest.mark.parametrize("theta_frac", [0.0, 0.5, 1.3])
def test_coherent_edge_rect_pupil(theta_frac):
    # Reference: Goodman, Introduction to Fourier Optics 3rd ed. §6.5 — coherent edge
    # response of a 1-D rect pupil, U = 1/2 + Si(k NA x)/pi; I(0) = 1/4.  Oblique
    # incidence: the object spectrum is shifted by theta (dark field for theta > NA).
    NA = 0.003
    th = theta_frac * NA
    x, dx = im.grid(65.536, 0.001)
    df = 1 / (len(x) * dx)
    th = np.round(th / LAM / df) * df * LAM          # on-grid tilt
    imgr = im.Imager(NA=NA, sigma=0, n_lam=1, n_src=1, ill_center=th)
    t = im.pin_transmission(x, -30.0, 0.0)
    _, I = imgr.image(t, dx)
    ref = np.abs(im.coherent_edge_analytic(x, NA, LAM, th)) ** 2
    sel = np.abs(x) < 1.0
    assert np.max(np.abs(I[sel] - ref[sel])) < 0.01
    if theta_frac == 0:
        assert abs(np.interp(0.0, x, I) - 0.25) < 0.003


def test_incoherent_limit_triangle_otf():
    # Reference: Goodman §6.3 — incoherent imaging, triangle OTF of a 1-D rect pupil,
    # ESF = 1/2 + [Si(2ax) - sin^2(ax)/(ax)]/pi, value 1/2 at the edge.  A uniform
    # source of width sigma must approach it as sigma grows (Hopkins TCC; the deficit
    # of the TCC lies beyond (sigma-1)NA/lam, so the error falls ~ 1/sigma).
    # Source sampling: even number of points (none on the pupil edge, where the edge
    # image of a single plane wave has a log singularity), spacing NA/100.
    NA = 0.003
    x, dx = im.grid(16.384, 0.001)
    t = im.pin_transmission(x, -4.0, 0.0)
    ref = im.incoherent_edge_analytic(x, NA, LAM)
    errs = []
    for sigma in (4.0, 16.0):
        imgr = im.Imager(NA=NA, sigma=sigma, n_lam=1, n_src=int(2 * sigma * 100))
        _, I = imgr.image(t, dx)
        I = I * sigma                   # passed fraction of the source = 1/sigma
        sel = np.abs(x) < 0.5
        errs.append(np.max(np.abs(I[sel] - ref[sel])))
    assert errs[1] < 0.01
    assert errs[0] / errs[1] > 3.0


def test_mie_energy_and_extinction_paradox():
    # Reference: Bohren & Huffman (1983) §8.4 (cylinder series; lossless => |c_n|^2 =
    # -Re c_n) and van de Hulst, Light Scattering by Small Particles §8.22 / §15.42
    # (extinction paradox: Q_ext -> 2, correction ~ (kR)^(-2/3)).
    for kR in (50.0, 500.0, 5000.0, 1e5):
        for pol in ("E", "H"):
            c = im.mie_coefficients(kR, pol)
            assert np.allclose(np.abs(c) ** 2, -c.real, atol=1e-10)
            q_ext = -(4 / 1.0) * np.real(c[0] + 2 * c[1:].sum()) / (2 * kR) / 2
            assert abs(q_ext - 1) < 2.0 * kR ** (-2 / 3)


def test_chirp_z_amplitude_equals_direct_sum():
    # Reference: the direct cosine series (Bohren & Huffman §8.4), which the chirp-z
    # transform evaluates on a uniform grid (Rabiner, Schafer & Rader 1969).
    kR, phi0, dphi, n = 5000.0, -0.011, 1.3e-5, 1700
    c = im.mie_coefficients(kR, "H", m=im.METALS["steel"])
    d = im.mie_T(c, phi0 + dphi * np.arange(n))
    assert np.max(np.abs(im.mie_T_grid(c, phi0, dphi, n) - d)) < 1e-9 * np.max(np.abs(d))


def test_mie_impedance_pec_limit():
    # Reference: Senior & Volakis (1995) ch. 2 — the Leontovich condition reduces to the
    # PEC conditions as |m| -> infinity.
    kR = 300.0
    for pol in ("E", "H"):
        c0 = im.mie_coefficients(kR, pol)
        c1 = im.mie_coefficients(kR, pol, m=1e7 + 1e7j)
        assert np.max(np.abs(c1 - c0)) < 1e-5


def test_mie_large_cylinder_approaches_kirchhoff_strip():
    # Reference: Born & Wolf §8.3 — Kirchhoff (thin screen) diffraction is the
    # short-wavelength limit of the exact solution away from grazing; the shadow is
    # dark and the bright side tends to the incident level.
    R, NA = 0.5, 0.003
    x = np.linspace(R - 0.3, R + 0.3, 301)
    Im = im.mie_image(R, x, NA, [LAM], [1], [0.0], [1], pol="E")
    Ik = im.kirchhoff_strip_image(R, x, NA, [LAM], [1], [0.0], [1])
    assert np.max(np.abs(Im - Ik)) < 0.03
    assert np.interp(R - 0.25, x, Im) < 0.01


def test_spectrum_samples_moments():
    # Reference: Abramowitz & Stegun §25.4.46 (Gauss–Hermite quadrature is exact for
    # polynomials of degree 2n-1): mean and variance of the Gaussian are reproduced.
    lam, w = im.spectrum_samples(525.0, 30.0, 5)
    s = 30.0 / (2 * np.sqrt(2 * np.log(2)))
    assert w.sum() == pytest.approx(1)
    assert (lam * w).sum() * 1e6 == pytest.approx(525.0)
    assert (((lam * 1e6 - 525) ** 2) * w).sum() == pytest.approx(s ** 2, rel=1e-9)


def test_window_plate_shift():
    # Reference: Smith, Modern Optical Engineering 4th ed. §4.2 — plane-parallel plate
    # lateral displacement D = t sin I (1 - cos I/(n cos I')); small angle t I (n-1)/n.
    t, I, n = 3.0, 0.01, 1.52
    assert im.window_tilt_shift_mm(t, I, n) == pytest.approx(t * I * (n - 1) / n, rel=1e-3)
