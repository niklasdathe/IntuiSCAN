"""Receiver/transmitter model tests, each anchored to an outside reference
(published catalogue data or a closed-form result)."""
import copy

import numpy as np
import pytest
from scipy.special import sici

from sim.optics import designs as dz
from sim.optics import materials as mat
from sim.optics import raytrace as rt
from sim.optics.receiver import ParaxialSystem, load_params, sample_perturbation, _form_coeffs

LAM_D = 0.5875618


def test_newport_kpx226_bfl():
    # Reference: Newport KPX226 catalogue data (D 76.2 mm N-BK7 plano-convex):
    # EFL 150 mm, CT 13.009 mm, BFL 141.42 mm (quoted in docs/bom/bom.md). R follows
    # from the published EFL (lensmaker, PCX: R = EFL (nd - 1)).
    R = 150.0 * (float(mat.N_BK7.n(LAM_D)) - 1)
    spec = dict(kind="pcx", f=150.0, CA=72.0, tc=13.009, orient="convex_object", material="N-BK7")
    efl, bfl = dz.paraxial_of(dz.lens_surfaces(spec), LAM_D)
    assert R == pytest.approx(77.52, abs=0.01)
    assert efl == pytest.approx(150.0, abs=0.01)
    assert bfl == pytest.approx(141.42, abs=0.03)


def _ideal_4f(option="bitelecentric"):
    c = dz._cfg_from_params(None, option)
    c["lam_um"] = 0.527
    for el, f in (("L1", 150.0), ("L2", 75.0)):
        c[el] = dict(kind="ideal", f=f, CA=72.0, tc=0.0, material="AIR", y=150.0, shift=0.0)
    c["stop"]["shift"] = 0.0
    c["sensor"]["shift"] = 0.0
    return dz.TracedReceiver(None, cfg=c, stop_shift=0.0)


def test_ideal_4f_is_bitelecentric_with_m_minus_f2_over_f1():
    # Reference: paraxial 4f relay (Goodman, Introduction to Fourier Optics, 3rd ed.,
    # sec. 5.2; Hecht 6.2): object at the front focus of L1, stop at the common focus,
    # image at the back focus of L2 -> m = -f2/f1, chief rays parallel on both sides.
    S = _ideal_4f()
    X = S.Xa + np.array([-25.0, -10.0, 0.0, 10.0, 25.0])
    o = S.map(X, 0 * X)
    assert np.allclose(o["u_mm"], 0.5 * (X - S.Xa), atol=1e-6)     # u grows with X, |m| = 0.5
    assert np.max(np.abs(o["chief_angle_rad"])) < 1e-9
    assert np.max(np.abs(o["image_chief_angle_rad"])) < 1e-9
    assert np.allclose(o["magnification"], -0.5, atol=1e-6)


def test_ideal_defocus_W020():
    # Reference: paraxial defocus coefficient W020 = dz NA^2 / 2 (Goodman 3rd ed. sec. 6.4.1,
    # Hopkins); in the ideal 4f system an object 5 mm off the focal plane has
    # dz_object = 5 mm and W020 = 5 * 0.003^2 / (2 * 0.527e-3) = 0.04269 waves.
    S = _ideal_4f()
    o = S.map(np.array([S.Xa]), np.array([5.0]), transmission=False)
    assert abs(o["defocus_obj_mm"][0]) == pytest.approx(5.0, rel=2e-3)
    assert abs(o["defocus_waves"][0]) == pytest.approx(5.0 * 0.003 ** 2 / (2 * 0.527e-3), rel=0.03)


def test_nontelecentric_perspective_closed_form():
    # Reference: pinhole perspective (chief ray through the stop centre) plus the lateral
    # ray displacement in a plane-parallel plate, Hecht 5th ed. sec. 5.2.3:
    # tan(theta) = h / (d - t + t tan(theta_g)/tan(theta)), sin(theta) = n sin(theta_g).
    c = dz._cfg_from_params(load_params("tls1"), "nontelecentric")
    S = dz.TracedReceiver(None, cfg=c)
    h = 20.0
    o = S.map(np.array([S.Xa + h]), np.array([0.0]), transmission=False)
    th = np.abs(o["chief_angle_rad"][0])           # dX/dY slope = tan(theta)
    n = float(mat.H_K9L.n(c["lam_um"]))
    d, t = c["nontel"]["y_lens"], c["window"]["t"]
    theta = np.arctan(th)
    tg = np.tan(np.arcsin(np.sin(theta) / n))
    assert th * (d - t) + tg * t == pytest.approx(h, abs=1e-6)


def test_transmitter_mirror_symmetry():
    # Reference: reversibility of light paths + mirror symmetry about the object plane
    # (Born & Wolf 7th ed. sec. 3.1, Fermat): an identical collimator at the mirrored
    # position with the source where the receiver stop is gives alpha_T(X) = -theta_R(X).
    from sim.optics import transmitter as txm
    params = load_params("tls1")
    S = dz.TracedReceiver(params)
    cfg = txm.tx_cfg(params, "lens")
    cfg["collimator"].update(y=S.cfg["L1"]["y"], tc=S.cfg["L1"]["tc"])
    st = S.b["info"]["stop_shift"]
    T = txm.Transmitter(cfg, source_shift=st)
    X = S.Xa + np.array([-25.0, -12.0, 8.0, 25.0])
    aT, _ = T.beam_slope(X)
    thR = S.map(X, 0 * X, transmission=False)["chief_angle_rad"]
    assert np.allclose(aT, -thR, atol=2e-7)


def test_pmma_4f_scale_drift_closed_form():
    # Reference: m = -f2/f1 for an afocal 4f relay with the object at the front focus
    # (Goodman sec. 5.2) and the thin-lens thermal coefficient df/(f dT) = alpha -
    # (dn/dT)/(n-1) (Jamieson, Opt. Eng. 20, 156 (1981)) -> dm/(m dT) = k_K9 - k_PMMA.
    params = load_params("tls1")
    p = copy.deepcopy(params)
    p["receiver"]["L1_material"]["value"] = "PMMA"
    p["receiver"]["L1_y_mm"]["value"] = 150.0
    S0 = ParaxialSystem(p)
    S1 = S0.perturb_thermal(1.0)
    X = np.array([S0.Xa - 20.0, S0.Xa + 20.0])
    s = (np.diff(S1.map(X)["u_mm"]) / np.diff(S0.map(X)["u_mm"]))[0] - 1
    k = mat.H_K9L.focal_ppm_per_K(0.527) - mat.PMMA.focal_ppm_per_K(0.527)
    assert s * 1e6 == pytest.approx(k, abs=3.0)


def test_traced_efl_thermal_matches_formula():
    # Reference: as above (Jamieson 1981); the trace scales R with alpha and n with dn/dT.
    for m in (mat.PMMA, mat.H_K9L, mat.EPOXY):
        spec = dict(kind="pcx", f=150.0, CA=72.0, tc=12.7, orient="convex_object", material=m.name if m is not mat.H_K9L else "K9")
        e0, _ = dz.paraxial_of(dz.lens_surfaces(spec, 20.0), 0.527)
        e1, _ = dz.paraxial_of(dz.lens_surfaces(spec, 21.0), 0.527)
        assert (e1 / e0 - 1) * 1e6 == pytest.approx(m.focal_ppm_per_K(0.527), abs=0.5)


def test_esf_incoherent_slit_closed_form():
    # Reference: incoherent 1-D imaging with a uniform slit pupil (Goodman 3rd ed. sec. 6.3):
    # LSF = sinc^2(v x), v = 2 NA / lambda, ESF(x) = 1/2 + [Si(2 pi v x) - sin^2(pi v x)/(pi v x)] / pi.
    from sim.optics.studies.na_study import esf_incoherent
    NA, lam = 0.003, 0.527e-3
    v = 2 * NA / lam
    x = np.array([-60e-3, -20e-3, 10e-3, 40e-3, 90e-3])
    ref = 0.5 + (sici(2 * np.pi * v * x)[0] - np.sin(np.pi * v * x) ** 2 / (np.pi * v * x)) / np.pi
    got, _, _ = esf_incoherent(x, NA, lam)
    # numerical ESF is normalised over a finite window (+-6 lambda/NA): sinc^2 tail ~ 1e-2
    assert np.allclose(got, ref, atol=0.012)


def test_form_error_pv_definition():
    # Reference: ISO 10110-5 fringe = half a wavelength of 546.07 nm in surface height.
    # (Check of our P-V scaling; no outside numerical oracle -> regression of the definition.)
    c = _form_coeffs(np.random.default_rng(3), 2.0)
    t = np.linspace(-1, 1, 201)
    U, V = np.meshgrid(t, t)
    m = U * U + V * V <= 1
    z = rt.zernike_sag(c, U[m], V[m], 1.0)
    assert np.ptp(z) == pytest.approx(2.0 * 0.54607e-3 / 2, rel=0.03)


def test_seeded_builds_reproducible():
    # No outside reference: regression test that a seed reproduces its build exactly
    # (the e2e workstream relies on it).
    a = sample_perturbation(17, "cheap_k9")
    b = sample_perturbation(17, "cheap_k9")
    assert a == b
    w = np.hypot(a["L1"]["wedge_x"], a["L1"]["wedge_z"])
    assert w <= 5 * np.pi / 180 / 60 / 0.5168 + 1e-12
