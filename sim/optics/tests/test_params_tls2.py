"""params/tls2.yaml, the build design (TLS-2e): checks against closed-form optics."""
import numpy as np
import pytest

from sim.e2e import params as P
from sim.optics import designs as dz
from sim.optics import materials as mat
from sim.optics.receiver import load_params

LAM = 0.527


def rv(p, k):
    return p["receiver"][k]["value"]


@pytest.fixture(scope="module")
def p():
    return load_params()


def test_default_is_tls2(p):
    # Reference: none outside (owner decision 2026-12-21: TLS-2 is the build design);
    # regression test that every default loader reads the same file.
    assert p["design"]["value"] == "TLS-2e"
    assert P.PARAMS_PATH.name == "tls2.yaml"


def test_l1_efl_matches_gullstrand(p):
    # Reference: Gullstrand 1/F = 1/fa + 1/fb - e/(fa fb) (Hecht, Optics, 5th ed., sec. 6.2);
    # PCX curved side first: e = gap + tc_a / n.
    g = mat.MATERIALS["K9"]
    n = float(g.n(LAM))
    fa = 2 * rv(p, "L1_focal_mm") * (float(g.n(dz.LAM_D)) - 1) / (n - 1)
    fb = fa * rv(p, "L1_f_ratio_b")
    e = rv(p, "L1_pair_gap_mm") + rv(p, "L1_tc_mm") / n
    F = 1 / (1 / fa + 1 / fb - e / (fa * fb))
    assert rv(p, "L1_efl_mm") == pytest.approx(F, rel=3e-3)


def test_l2_efl_matches_gullstrand(p):
    # Reference: Gullstrand as above; facing PCX pair: both principal planes on the curved
    # vertices, so e = gap.
    g = mat.MATERIALS["K9"]
    n = float(g.n(LAM))
    f = 2 * rv(p, "L2_focal_mm") * (float(g.n(dz.LAM_D)) - 1) / (n - 1)
    e = rv(p, "L2_pair_gap_mm")
    F = 1 / (2 / f - e / f ** 2)
    assert rv(p, "L2_efl_mm") == pytest.approx(F, rel=3e-3)


def test_magnification_is_minus_f2_over_f1(p):
    # Reference: afocal (bi-telecentric) relay m = -f2/f1 (Hecht sec. 6.2).
    assert rv(p, "magnification") == pytest.approx(-rv(p, "L2_efl_mm") / rv(p, "L1_efl_mm"), rel=0.01)


def test_traced_receiver_matches_the_parameter_file(p):
    # Reference: m = -f2/f1 for the traced axis magnification; object at the L1 front
    # focal plane (front focal distance, closed-form paraxial); field covers the owner's
    # required -4..51 mm (owner spec 2026-12-21).
    c = dz._cfg_from_params(p, "bitelecentric")
    S = dz.TracedReceiver(None, cfg=c)
    X = np.array([c["X_axis"] - 0.5, c["X_axis"] + 0.5])
    u = S.map(X, 0 * X, transmission=False)["u_mm"]
    m = (u[1] - u[0]) / 1.0
    assert abs(m) == pytest.approx(rv(p, "L2_efl_mm") / rv(p, "L1_efl_mm"), rel=0.01)
    ffl = dz.ffl_of(dz.lens_surfaces(c["L1"], 20.0, None, "L1"), c["lam_um"])
    assert rv(p, "L1_y_mm") == pytest.approx(ffl, abs=0.02)
    lo, hi = rv(p, "field_X_mm")
    req = p["object"]["required_field_X_mm"]["value"]
    assert lo <= req[0] and hi >= req[1]


def test_na_and_source_fill(p):
    # Reference: closed form. Object-space NA of a stop at the L1 back focus = half stop / EFL1;
    # source fill sigma = slit image on the stop / stop = slit * EFL1 / (EFL_c * stop)
    # (Hopkins partial coherence, Born & Wolf 7th ed. sec. 10.5).
    na = rv(p, "stop_x_mm") / (2 * rv(p, "L1_efl_mm"))
    assert rv(p, "NA_object") == pytest.approx(na, rel=0.02)
    sig = p["source"]["aperture_x_mm"]["value"] * rv(p, "L1_efl_mm") / (
        p["collimator"]["focal_mm"]["value"] * rv(p, "stop_x_mm"))
    assert sig == pytest.approx(3.6, rel=0.02)
    assert P.sigma_ill(P.load()) == pytest.approx(sig, rel=0.02)
