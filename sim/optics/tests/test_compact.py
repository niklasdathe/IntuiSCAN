"""TLS-2 compact layout: checks against closed-form optics and catalogue data."""
import numpy as np
import pytest

from sim.optics import designs as dz
from sim.optics import materials as mat
from sim.optics.studies import compact as cp

LAM_D = 0.5875618


def test_edmund_45_371_single_lens():
    # Reference: Edmund Optics #45-371, D75 EFL 200 N-BK7 plano-convex, CT 8.74 mm
    # (product page read 2026-12-21). EFL must come out at the catalogue value.
    spec = dict(kind="pcx", f=200.0, CA=72.0, tc=8.74, orient="convex_object", material="N-BK7")
    efl, _ = dz.paraxial_of(dz.lens_surfaces(spec), LAM_D)
    assert efl == pytest.approx(200.0, abs=0.02)


def test_pair_efl_matches_gullstrand():
    # Reference: Gullstrand thick-lens combination 1/F = 1/f1 + 1/f2 - e/(f1 f2), e = the
    # distance between the rear principal plane of lens 1 and the front one of lens 2
    # (Hecht, Optics, 5th ed., sec. 6.2). Thick-lens principal planes (same section): for a
    # PCX with the curved side first, H lies at the curved vertex and H' at tc/n before the
    # flat vertex, so e = gap + tc/n_d.
    tc, gap = 8.74, 8.0
    spec = dict(kind="pcx_pair", f=100.0, CA=72.0, tc=tc, orient="convex_object", material="N-BK7",
                pair_gap=gap)
    efl, _ = dz.paraxial_of(dz.lens_surfaces(spec), LAM_D)
    f = 200.0 * (1 + 0.0)   # each element: R = 2 f (n_d - 1) -> EFL 200 at the d-line
    e = gap + tc / float(mat.N_BK7.n(LAM_D))
    F = 1 / (2 / f - e / f ** 2)
    assert efl == pytest.approx(F, rel=2e-3)


def test_bitelecentric_magnification_is_minus_f2_over_f1():
    # Reference: afocal (bi-telecentric) relay, m = -f2/f1 (closed form, Hecht sec. 6.2).
    c = cp.make_cfg(cp.CANDIDATES[cp.CHOSEN])
    m = cp.nominal_metrics(c)
    assert m["m_axis"] == pytest.approx(-m["efl2"] / m["efl1"], rel=0.01)


def test_chosen_layout_covers_d100_chuck():
    # Reference: owner's requirement (scan the full D100 chuck, radius 50 + 1 mm runout,
    # pins <= 8 mm with both edges). No outside optical reference: regression of the
    # traced nominal field.
    c = cp.make_cfg(cp.CANDIDATES[cp.CHOSEN])
    lo, hi = cp.nominal_metrics(c)["field_mm"]
    assert lo <= cp.REQUIRED_FIELD[0] and hi >= cp.REQUIRED_FIELD[1]
