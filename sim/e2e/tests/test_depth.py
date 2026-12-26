"""Depth sensitivity of the traced receiver (sim/e2e/study_depth.py)."""
import numpy as np

from sim.e2e import params as P
from sim.e2e.study_depth import BLOCK, slope
from sim.optics.receiver import build_system


def test_stop_away_from_the_focus_tilts_the_chief_rays():
    # Reference: paraxial optics of a telecentric stop.  With the stop dy behind the focus of a
    # lens of focal length f the chief ray at height h makes the angle h dy / f^2 with the axis,
    # so the apparent width of a block changes by (h2 - h1) dy / f^2 per unit of depth.
    p = P.load()
    f = build_system(p).b["info"]["efl1"]

    def width_slope(dy):
        s = build_system(p, {"stop": {"dy": dy}})
        a, b = slope(lambda x, y: np.asarray(s.map(x, y)["u_px"], float), BLOCK)
        return b - a

    got = width_slope(1.0) - width_slope(-1.0)
    want = (BLOCK[1] - BLOCK[0]) * 2.0 / f ** 2 * 1e3
    assert abs(abs(got) / want - 1) < 0.05, (got, want)
