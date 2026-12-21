"""TLS-mini receiver tests (params/tlsmini.yaml), each anchored to an outside reference."""
import os

import numpy as np
import pytest

from sim.optics import designs as dz
from sim.optics.receiver import load_params

LAM_D = 0.5875618
MINI = os.path.join(os.path.dirname(__file__), "..", "..", "..", "params", "tlsmini.yaml")


def test_edmund_33419_dcx_efl_bfl():
    # Reference: Edmund Optics #33-419 product page (40 mm Dia. x 80 mm FL uncoated
    # double-convex, N-BK7; read 2026-12-21): EFL 80.00 mm at 587.6 nm, R1 = -R2 = 81.3 mm,
    # CT 8.00 mm, BFL 77.32 mm.  Edmund rounds R to 0.1 mm, hence the 0.3 % EFL tolerance.
    spec = dict(kind="biconvex", f=80.0, R=81.3, CA=38.0, tc=8.0, material="N-BK7")
    efl, bfl = dz.paraxial_of(dz.lens_surfaces(spec), LAM_D)
    assert efl == pytest.approx(80.0, rel=3e-3)
    assert bfl == pytest.approx(77.32, abs=0.05)


def test_symmetric_unit_relay_has_m_minus_one_and_no_coma_or_distortion():
    # Reference: symmetrical principle (Smith, Modern Optical Engineering, 4th ed., sec. 12.6;
    # Kingslake, Lens Design Fundamentals): a system symmetric about its stop, used at
    # m = -1, has zero coma, distortion and lateral colour; the afocal 4f relay has
    # m = -f2/f1 = -1 (Goodman, Introduction to Fourier Optics, 3rd ed., sec. 5.2).
    # "Nearly" zero: the sensor sits at the mirror position of the object only for the
    # paraxial focus; the residual is bounded by chief angle x field curvature (assumed
    # bound 0.2 % of the field height, prediction of the trace = 0.1 %).
    p = load_params(MINI)
    S = dz.TracedReceiver(p)
    h = np.linspace(-14.0, 14.0, 9)
    X = S.Xa + h
    o = S.map(X, 0 * X)
    m = o["magnification"][4]
    assert m == pytest.approx(-1.0, abs=2e-3)
    dist = np.abs(o["u_mm"] - o["u_mm"][4] + m * h)          # u grows with X; m < 0
    assert np.max(dist) <= 2e-3 * 14.0
    coma = np.abs(o["u_centroid_mm"] - o["u_mm"])
    assert np.max(coma) < 1e-3                                # < 1 um: cancelled by symmetry
    # mirror symmetry: image-space chief angles equal object-space ones in magnitude
    assert np.allclose(np.abs(o["image_chief_angle_rad"]), np.abs(o["chief_angle_rad"]), atol=2e-4)
