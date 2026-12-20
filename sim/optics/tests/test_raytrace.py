"""Ray-tracer tests, each anchored to an outside reference."""
import numpy as np
import pytest

from sim.optics import raytrace as rt
from sim.optics import materials as mat


def _pcx(R, tc, n_mat, convex_first=True, ap=12.7):
    lay = rt.Layout([0, 0, 0], np.eye(3))
    if convex_first:
        lay.add(10.0, "S1", c=1 / R, material=n_mat, aperture=("circ", ap))
        lay.add(tc, "S2", c=0.0, material=mat.AIR, aperture=("circ", ap))
    else:
        lay.add(10.0, "S1", c=0.0, material=n_mat, aperture=("circ", ap))
        lay.add(tc, "S2", c=-1 / R, material=mat.AIR, aperture=("circ", ap))
    return rt.OpticalSystem(lay.surfaces, lam_um=0.5875618), lay


def _axis_crossing(sysm, h, lam=0.5875618):
    r = sysm.trace(rt.Rays.make([[h, 0, 0]], [[0, 0, 1]]), lam)
    P, D = r.P[0], r.D[0]
    t = -P[0] / D[0]
    return P + t * D, D


def test_snell_single_surface():
    # Reference: Snell's law n1 sin(i) = n2 sin(r) (Hecht, Optics 5th ed., eq. 4.4);
    # 30 deg incidence air -> n = 1.5: r = asin(sin30/1.5) = 19.4712 deg.
    d = np.array([[np.sin(np.radians(30)), 0, np.cos(np.radians(30))]])
    nrm = np.array([[0, 0, 1.0]])
    dp, tir = rt.snell(d, nrm, np.array([1 / 1.5]))
    assert not tir[0]
    assert np.degrees(np.arcsin(dp[0, 0])) == pytest.approx(19.47122063, abs=1e-7)
    # total internal reflection beyond the critical angle asin(1/1.5) = 41.81 deg
    d2 = np.array([[np.sin(np.radians(45)), 0, np.cos(np.radians(45))]])
    _, tir2 = rt.snell(d2, nrm, np.array([1.5]))
    assert tir2[0]


def test_bk7_index_schott():
    # Reference: SCHOTT N-BK7 datasheet: nd (587.56 nm) = 1.51680, nF (486.13) = 1.52238,
    # nC (656.27) = 1.51432, vd = 64.17.
    n = mat.N_BK7.n
    assert n(0.5875618) == pytest.approx(1.51680, abs=2e-5)
    assert n(0.4861327) == pytest.approx(1.52238, abs=2e-5)
    assert n(0.6562725) == pytest.approx(1.51432, abs=2e-5)


def test_pmma_index_sultanova():
    # Reference: Sultanova et al., Acta Phys. Pol. A 116 (2009) 585: PMMA nd = 1.4905
    # (their measured n at 587.6 nm), Abbe ~ 57 (+-2).
    n = mat.PMMA.n
    assert n(0.5875618) == pytest.approx(1.4905, abs=1.5e-3)
    vd = (n(0.5875618) - 1) / (n(0.4861327) - n(0.6562725))
    assert 52 < vd < 62


def test_thorlabs_la1433_efl_bfl():
    # Reference: Thorlabs LA1433 (N-BK7 plano-convex, D 25.4 mm): R = 77.3 mm,
    # tc = 3.1 mm, EFL = 150.0 mm (catalogue rounds; R/(nd-1) = 149.57), BFL = 147.5 mm
    # at 587.6 nm (Thorlabs spec sheet, also 3doptix catalogue entry LA1433).
    sysm, _ = _pcx(77.3, 3.1, mat.N_BK7)
    efl_abcd, bfl_abcd, _ = rt.abcd_thick_lens(77.3, np.inf, 3.1, float(mat.N_BK7.n(0.5875618)))
    assert efl_abcd == pytest.approx(150.0, abs=0.6)
    assert bfl_abcd == pytest.approx(147.5, abs=0.1)
    # real ray trace with a paraxial-height ray
    P, D = _axis_crossing(sysm, 1e-3)
    bfl_trace = P[2] - (10.0 + 3.1)
    assert bfl_trace == pytest.approx(147.5, abs=0.1)
    # EFL from the trace: h / tan(u')
    efl_trace = 1e-3 / (-D[0] / D[2])
    assert efl_trace == pytest.approx(150.0, abs=0.6)


def test_seidel_spherical_plano_convex():
    # Reference: third-order thin-lens spherical aberration, object at infinity
    # (Smith, Modern Optical Engineering 4th ed., sec. 3.x "thin lens third order
    # aberrations"; Kingslake & Johnson, Lens Design Fundamentals 2nd ed., ch. 6):
    #   LA = y^2/(8 f) * [ (n+2)/(n(n-1)^2) q^2 + 4(n+1)/(n(n-1)) q p
    #                      + (3n+2)/n p^2 + n^2/(n-1)^2 ],   p = -1 (object at infinity)
    # For n = 1.5 this gives the textbook values 1.07 y^2/f (best form, q = 0.714)
    # and 1.17 y^2/f (plano-convex, convex side to the infinite conjugate).
    def la_coeff(n, q, p=-1.0):
        return ((n + 2) / (n * (n - 1) ** 2) * q * q + 4 * (n + 1) / (n * (n - 1)) * q * p
                + (3 * n + 2) / n * p * p + n * n / (n - 1) ** 2) / 8
    assert la_coeff(1.5, 1.0) == pytest.approx(1.167, abs=0.002)
    assert la_coeff(1.5, 2 * (1.25) / 3.5) == pytest.approx(1.071, abs=0.002)
    lam = 0.5875618
    n = float(mat.N_BK7.n(lam))
    f = 100.0
    R = f * (n - 1)
    for convex_first, q in ((True, 1.0), (False, -1.0)):
        sysm, _ = _pcx(R, 0.2, mat.N_BK7, convex_first, ap=20)
        P0, _ = _axis_crossing(sysm, 1e-3, lam)
        for y in (2.0, 4.0):
            P, _ = _axis_crossing(sysm, y, lam)
            la_trace = P0[2] - P[2]
            la_ref = la_coeff(n, q) * y * y / f
            # 5th-order + finite-thickness residue < 3 %
            assert la_trace == pytest.approx(la_ref, rel=0.03)


def test_plane_mirror_fold_preserves_path():
    # Reference: law of reflection (angle in = angle out); a 45 deg plane fold turns
    # the axis by 90 deg and leaves the axial path length unchanged.
    lay = rt.Layout([0, 0, 0], np.eye(3))
    lay.fold(50.0, "M", np.radians(45))
    lay.add(30.0, "IMG", is_image=True)
    sysm = rt.OpticalSystem(lay.surfaces)
    r = sysm.trace(rt.Rays.make([[0, 0, 0]], [[0, 0, 1]]))
    assert np.allclose(np.abs(r.D[0]), [0, 1, 0], atol=1e-12)
    assert r.opl[0] == pytest.approx(80.0, abs=1e-9)


def test_pmma_focal_shift_ppm():
    # Reference: thin-lens thermo-optic coefficient df/(f dT) = alpha - (dn/dT)/(n-1)
    # (e.g. Jamieson, Opt. Eng. 20 (1981) 156, "Thermal effects in optical systems").
    # With alpha = 70e-6/K (Evonik PLEXIGLAS data) and dn/dT = -1.1e-4/K, n = 1.494:
    # 70 + 110/0.494 = 292.7 ppm/K -- the owner's "~ +290 ppm/K" claim.
    assert mat.PMMA.focal_ppm_per_K(0.525) == pytest.approx(70 + 110 / 0.4942, rel=2e-3)
    assert 280 < mat.PMMA.focal_ppm_per_K(0.525) < 300
    # N-BK7: alpha 7.1e-6, dn/dT_rel ~ +3.0e-6 (SCHOTT) -> ~ +1.4 ppm/K
    assert abs(mat.N_BK7.focal_ppm_per_K(0.525)) < 3.0
