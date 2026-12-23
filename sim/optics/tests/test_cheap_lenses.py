"""Receiver built from mixed commodity singlets (docs/optics/cheap-lenses.md)."""
import numpy as np
import pytest

from sim.optics import designs as dz
from sim.optics import materials as mat
from sim.optics.studies import cheap_lenses as cl
from sim.optics.studies import compact as cp
from sim.optics.studies import short_path as sp

LAM_D = 0.5875618


def _spec(elements, gaps=()):
    return dict(kind="train", elements=elements, gaps=list(gaps), CA=72.0, f=1.0, tc=1.0, material="N-BK7")


@pytest.mark.parametrize("shape,f,t", [("bcx", 200.0, 8.5), ("bcx", 80.0, 6.5), ("cx", 150.0, 12.7), ("px", 80.0, 7.0)])
def test_single_element_focal_length(shape, f, t):
    # Reference: thick-lens lensmaker equation, Hecht, Optics, 5th ed., sec. 6.1:
    # 1/f = (n-1) [1/R1 - 1/R2 + (n-1) t / (n R1 R2)].
    n = float(mat.N_BK7.n(LAM_D))
    R = (2 if shape == "bcx" else 1) * f * (n - 1)
    c1, c2 = {"bcx": (1 / R, -1 / R), "cx": (1 / R, 0.0), "px": (0.0, -1 / R)}[shape]
    want = 1 / ((n - 1) * (c1 - c2 + (n - 1) * t * c1 * c2 / n))
    got, _ = dz.paraxial_of(dz.lens_surfaces(_spec([(shape, f, t)])), LAM_D)
    assert got == pytest.approx(want, rel=1e-9)


def test_today_is_the_adopted_receiver():
    # Reference: the independent pcx_pair path of the adopted TLS-2e (short_path.PROPOSED).
    a = sp.surfaces(cl.option_cfg(cl.OPTIONS[cl.TODAY])[0])
    b = sp.surfaces(cp.make_cfg(sp.CANDIDATES[sp.PROPOSED]))
    assert list(a) == list(b)
    assert np.allclose(list(a.values()), list(b.values()), atol=0.01)


@pytest.mark.parametrize("name", [k for k in cl.OPTIONS if not k.startswith(("3a", "3b"))])
def test_magnification_is_the_focal_ratio(name):
    # Reference: afocal relay m = -f2/f1 (closed form, Hecht sec. 6.2).  The two single-lens
    # L2 options are left out: they have no common focus over the field.
    m = cp.nominal_metrics(cl.option_cfg(cl.OPTIONS[name])[0])
    assert m["m_axis"] == pytest.approx(-m["efl2"] / m["efl1"], rel=0.01)


@pytest.mark.parametrize("name", ["3a L2 one plano-convex f50", "3b L2 one double-convex f50"])
def test_one_lens_l2_misses_rayleighs_limit(name):
    # Reference: Rayleigh quarter-wave limit, Born & Wolf, Principles of Optics, 7th ed., sec. 9.3.
    assert cp.nominal_metrics(cl.option_cfg(cl.OPTIONS[name])[0])["max_defocus_waves"] > 0.25


def test_listed_edge_thickness_does_not_fit_f200():
    # Reference: sagitta s = R - sqrt(R^2 - h^2) and R = 2 f (n-1) of a thin equiconvex lens
    # (Hecht sec. 5.2).  Listing eBay 173875481691: D75, f200, centre 8.5, edge 2.5 mm.
    n = float(mat.N_BK7.n(LAM_D))
    s, h = (8.5 - 2.5) / 2, 37.5
    f = (h ** 2 + s ** 2) / (2 * s) / (2 * (n - 1))
    assert f == pytest.approx(cl.CHECK["2, if the double-convex lens is really f228"][0][0][1], abs=1.0)
