"""Shorter TLS-2 receiver (docs/optics/short-path.md): checks against closed-form optics."""
import pytest

from sim.optics import designs as dz
from sim.optics import materials as mat
from sim.optics.studies import compact as cp
from sim.optics.studies import short_path as sp

LAM_D = 0.5875618


def test_unequal_pair_efl_matches_gullstrand():
    # Reference: Gullstrand thick-lens combination 1/F = 1/fa + 1/fb - e/(fa fb) (Hecht,
    # Optics, 5th ed., sec. 6.2). PCX with the curved side first: H at the curved vertex,
    # H' tc/n before the flat vertex, so e = gap + tc_a / n_d.
    tca, tcb, gap = 8.74, 12.7, 14.0
    spec = dict(kind="pcx_pair", f=100.0, CA=72.0, tc=tca, orient="convex_object", material="N-BK7",
                pair_gap=gap, f_ratio_b=0.75, tc_b=tcb)
    efl, _ = dz.paraxial_of(dz.lens_surfaces(spec), LAM_D)
    fa, fb = 200.0, 150.0
    e = gap + tca / float(mat.N_BK7.n(LAM_D))
    F = 1 / (1 / fa + 1 / fb - e / (fa * fb))
    assert efl == pytest.approx(F, rel=2e-3)


def test_equal_pair_unchanged_by_ratio_one():
    # Reference: same Gullstrand formula; f_ratio_b = 1 must give the equal pair exactly.
    base = dict(kind="pcx_pair", f=100.0, CA=72.0, tc=8.74, orient="convex_object", material="N-BK7", pair_gap=8.0)
    e0, _ = dz.paraxial_of(dz.lens_surfaces(base), LAM_D)
    e1, _ = dz.paraxial_of(dz.lens_surfaces(dict(base, f_ratio_b=1.0)), LAM_D)
    assert e1 == pytest.approx(e0, rel=1e-12)


@pytest.mark.parametrize("name", list(sp.CANDIDATES))
def test_bitelecentric_magnification(name):
    # Reference: afocal relay m = -f2/f1 (closed form, Hecht sec. 6.2).
    m = cp.nominal_metrics(cp.make_cfg(sp.CANDIDATES[name]))
    assert m["m_axis"] == pytest.approx(-m["efl2"] / m["efl1"], rel=0.01)


def test_f100_pair_puts_l1_inside_the_part():
    # Reference: closed-form geometry. The L1 front vertex sits about FFL ~ EFL from the
    # object plane; a 2 x f100 pair (EFL ~55) puts it inside a D100 part (radius 50).
    y = sp.surfaces(cp.make_cfg(sp.REJECTED_F100))
    assert y["L1.1"] < 50.0
