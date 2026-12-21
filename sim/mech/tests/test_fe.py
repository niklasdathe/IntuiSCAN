"""Voxel finite elements (sim/mech/fe.py) against closed-form beam results."""
import numpy as np

from sim.mech.fe import VoxelModel, hex8_stiffness, rigid_fit

E, NU, RHO = 70000.0, 0.33, 2.70e-9


def _cantilever(L, b, t, h):
    m = VoxelModel(np.ones((int(round(L / h)), int(round(b / h)), int(round(t / h))), bool), (0, 0, 0), h, E, NU, RHO)
    fix = np.where(m.nodes[:, 0] < 1e-9)[0]
    tip = np.where(m.nodes[:, 0] > L - 1e-9)[0]
    return m, fix, tip


def test_element_rigid_modes():
    # Reference: a stiffness matrix of an unsupported solid element has exactly six zero
    # eigenvalues (rigid-body modes) and is symmetric positive semi-definite (Zienkiewicz &
    # Taylor, The Finite Element Method vol. 1, 7th ed., sec. 2.2).
    K = hex8_stiffness(2.0, E, NU)
    w = np.linalg.eigvalsh(K)
    assert np.allclose(K, K.T)
    assert np.sum(np.abs(w) < 1e-6 * w.max()) == 6
    assert w.min() > -1e-6 * w.max()


def test_cantilever_tip_deflection():
    # Reference: Timoshenko beam, tip load P on a cantilever: d = P L^3 / (3 E I) + P L / (k G A),
    # k = 5/6 for a rectangle (Gere & Timoshenko, Mechanics of Materials, 4th ed., sec. 9.11).
    # Full-integration hex8 is too stiff when the section is few elements thick; with 4 elements
    # through the thickness the error is under 6 %, with 2 under 15 % (measured here, and used
    # as the model error of the head study).
    L, b, t, P = 100.0, 10.0, 10.0, 10.0
    I, A, G = b * t ** 3 / 12, b * t, E / (2 * (1 + NU))
    ref = P * L ** 3 / (3 * E * I) + P * L / (5 / 6 * G * A)
    for h, tol in ((2.5, 0.06), (5.0, 0.15)):
        m, fix, tip = _cantilever(L, b, t, h)
        F = np.zeros((m.nn, 3))
        F[tip, 2] = -P / len(tip)
        u = m.solve(F, fix)
        d = -u[tip, 2].mean()
        assert d < ref * 1.01            # never softer than the beam
        assert d > ref * (1 - tol), (h, d, ref)


def test_cantilever_first_frequency():
    # Reference: Euler-Bernoulli cantilever, f1 = (1.87510^2 / 2 pi L^2) sqrt(E I / rho A)
    # (Blevins, Formulas for Natural Frequency and Mode Shape, 1979, table 8-1).
    L, b, t = 100.0, 10.0, 10.0
    I, A = b * t ** 3 / 12, b * t
    ref = 1.87510 ** 2 / (2 * np.pi * L ** 2) * np.sqrt(E * I / (RHO * A))
    m, fix, _ = _cantilever(L, b, t, 2.5)
    f, _ = m.modes(fix, k=1)
    assert abs(f[0] / ref - 1) < 0.04, (f[0], ref)


def test_rigid_fit_recovers_motion():
    # Reference: closed form, a rigid motion u = t + w x (p - c) is fitted exactly.
    rng = np.random.default_rng(3)
    P = rng.uniform(-10, 10, (40, 3))
    t, w = np.array([0.01, -0.02, 0.005]), np.array([1e-4, -2e-4, 3e-4])
    c = P.mean(0)
    U = t + np.cross(w, P - c)
    c_, t_, w_ = rigid_fit(P, U)
    assert np.allclose(t_, t) and np.allclose(w_, w)
