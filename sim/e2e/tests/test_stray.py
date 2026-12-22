"""Ghost and waviness model of study_stray.py against closed-form optics."""
import numpy as np
import pytest

from sim.e2e import params as P
from sim.e2e import study_l1, study_stray as G


@pytest.fixture(scope="module")
def rx():
    return P.load(), *G.receiver_surfaces(P.load())


def test_direct_path_has_the_traced_magnification(rx):
    # Reference: the independent real ray trace of sim/optics (params receiver.magnification,
    # -0.4962 on the axis); the paraxial matrix must agree within 0.5 %.
    p, surfs, stop, chip = rx
    M, _ = G.path(surfs, stop, chip)
    assert M[0, 0] == pytest.approx(P.v(p, "receiver.magnification"), rel=5e-3)
    # Lagrange invariant: det of a ray matrix from air to air is 1 (Hecht, 6.2.1)
    assert np.linalg.det(M) == pytest.approx(1.0, abs=1e-9)


def test_window_ghost_is_a_plane_plate_round_trip(rx):
    # Reference: a double reflection inside a plane-parallel plate adds the reduced path
    # 2 t / n before the rest of the system (Hecht, Optics 5th ed., 9.6.1 and 6.2.1).
    p, surfs, stop, chip = rx
    M0, _ = G.path(surfs, stop, chip)
    M, _ = G.path(surfs, stop, chip, 0, 1)
    t, n = surfs[1][1] - surfs[0][1], surfs[0][4]
    assert np.allclose(M, M0 @ G.shift(2 * t / n), atol=1e-9)


def test_ghost_level_of_a_plate_is_the_fresnel_product():
    # Reference: Fresnel at normal incidence, R = ((n-1)/(n+1))^2 per face; a plate in front
    # of the optics leaves the arrival angles unchanged, so the level is R^2.
    g = G.Ghosts(P.load())
    n = g.surfs[0][4]
    R = ((n - 1) / (n + 1)) ** 2
    lv = g.one(0, 1, np.array([0.0]), lambda x: np.ones_like(x))[0]
    assert lv == pytest.approx(R * R, rel=0.02)


def test_wavy_window_shifts_the_edge_like_a_prism():
    # Reference: thin prism, deflection (n-1) h', seen from d as a shift d (n-1) h'
    # (Hecht 5.5.1), against the wave-optical imager with a phase screen at the window.
    p, _, _, imgr, x, dx = study_l1._setup(True)
    d, a, per, n = P.v(p, "object.clearance_window_y_mm"), 20e-6, len(x) * dx / 2, 1.52
    h = lambda q: a * np.sin(2 * np.pi * q / per)
    b, _, _ = study_l1.edge_bias_screen(imgr, x, dx, d, h, [0.0, per / 2], n)
    want = d * (n - 1) * a * 2 * np.pi / per
    assert abs(b[0] - b[1]) / 2 == pytest.approx(want, rel=0.05)
