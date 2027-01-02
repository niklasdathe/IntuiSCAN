"""The bench that sets the receiver by itself (docs/bench/self-setting.md, issue #222)."""
import numpy as np
import pytest

from sim.optics.studies import bench_align as ba

F1, F2, M = 89.81, 44.53, 0.4959       # traced focal lengths and magnification, params/tls2.yaml receiver
PITCH = 0.008


def test_signals_answer_as_the_closed_forms_say():
    # Reference: closed form of an afocal relay, thin lenses (Hecht, Optics, 5th ed., sec. 6.1 and 6.2).
    # Stop off by d: the light crosses the part at the angle d / f1, so an edge moves by m * d / f1 per mm of depth.
    # Two readings with the stop 2 s apart: the light meets the sensor 2 s / f2 apart, times the focus error.
    # Exact for thin lenses on the axis; the pins are up to 26.5 mm off it, hence 5 %.
    _, J = ba.design(ba.TWO_PINS)
    k = {n: i for i, n in enumerate(ba.MOTORS)}
    parallel = M * 2 * ba.DY / F1 / PITCH
    assert abs(J[1, k["stop X"]]) == pytest.approx(parallel, rel=0.05)
    assert abs(J[2, k["stop X"]]) == pytest.approx(parallel, rel=0.05)
    assert abs(J[3, k["focus"]]) == pytest.approx(2 * ba.D_STOP / F2 / PITCH, rel=0.05)
    assert J[5, k["stop Z"]] == pytest.approx(-1.0, rel=0.02)
    # Stop off by d along the beam: angle h d / f1^2 at the height h, so the two edges differ by their distance;
    # the lenses are not thin, hence 10 %.
    assert abs(J[2, 4] - J[1, 4]) == pytest.approx(parallel * (ba.TWO_PINS - ba.X_LOW) / F1, rel=0.1)


def test_every_motor_has_a_signal():
    # Reference: linear algebra: six unknowns need a response of rank six; without the stop's way along the beam, five.
    _, J = ba.design(ba.TWO_PINS)
    A = J * ba.RANGE
    assert np.linalg.matrix_rank(A, tol=1e-2 * np.abs(A).max()) == 6


def test_the_loop_finds_the_design_again():
    # Reference: the design itself: perfect parts put together wrongly must end where the drawing puts them, within
    # what noise and motors allow. Noise over response (closed form, 3 sigma) is below 0.05 mm for X, Z and focus.
    B = ba.Bench(ba.config())
    q = ba.align(B, ba.START * [1, -1, 1, -1, 1, -1], np.random.default_rng(1), *ba.VARIANTS["stop also moves along the beam, two pins"])[-1]
    assert np.all(np.abs(q[[2, 3, 5]]) < [0.05, 0.15, 0.08])
    assert abs(q[4]) < 0.3 and abs(q[0]) < 0.6


def test_a_stop_that_cannot_move_along_the_beam_leaves_slanted_light():
    # Reference: closed form: L1 longer by df leaves the stop df before its focus: the light at the height h
    # slants by h df / f1^2. Here 3 %, 2.7 mm, over 54 mm of field: 18 mrad between its two ends.
    X = np.array([-3.5, 50.5])
    ends = {}
    for name, (motors, upper) in ba.VARIANTS.items():
        B = ba.Bench(ba.config(), {"L1": {"f_rel": 0.03}})
        q = ba.align(B, np.zeros(6), np.random.default_rng(2), motors, upper[1:5])[-1]
        ends[name] = np.ptp(B.receiver(q).map(X, 0 * X, transmission=False)["chief_angle_rad"]) * 1e3
    nominal = np.ptp(ba.Bench(ba.config()).receiver(np.zeros(6)).map(X, 0 * X, transmission=False)["chief_angle_rad"]) * 1e3
    fixed, _, moving = ends.values()
    assert abs(abs(fixed - nominal) - 54 * 0.03 / F1 * 1e3) < 6
    assert abs(moving - nominal) < 1.5


def test_lenses_that_enlarge_too_much_still_show_both_edges():
    # Reference: closed form: focal lengths 4 % short and 4 % long enlarge the shadow by 1.04 / 0.96. The edge at
    # X -5 then lies beside the 3648 pixels (Toshiba TCD1304DG datasheet), the one at X -3 on them.
    px = lambda x: (23.5 - x) * M * 1.04 / 0.96 / PITCH
    assert px(ba.X_LOW) < 3648 / 2 < px(-5.0)
    B = ba.Bench(ba.config(), {"L1": {"f_rel": -0.04}, "L2": {"f_rel": 0.04}})
    q = ba.align(B, np.zeros(6), np.random.default_rng(3), *ba.VARIANTS["stop also moves along the beam, two pins"])[-1]
    assert np.all(np.isfinite(B.measure(q, ba.TWO_PINS)))
