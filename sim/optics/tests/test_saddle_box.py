"""Electronics box on the scanner post (issue #128): sizes and heat, no CAD kernel needed."""
import os
import sys

import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "cad", "gen"))
sys.path.insert(0, ROOT)


def test_box_and_board_fit_the_makers_sizes():
    # Reference: Hammond part page 1550Z106, 115.4 x 65.4 x 30.4 mm outside, largest board 107.07 x 57.07 mm.
    import saddle_box as S
    lo, hi = S.ENVELOPE
    assert [hi[i] - lo[i] for i in (2, 1, 0)] == pytest.approx([115.4, 65.4, 30.4])
    assert S.BOARD[0] <= 107.07 and S.BOARD[1] <= 57.07
    g = S.layout()
    front = g["board"][0] + S.BOARD[2] + S.PIN + 1.6 + 3.3           # Black Pill's USB socket is the highest part of a module
    assert front <= g["top"] - S.LID_AIR


def test_cables_end_at_the_glands_with_their_bend_radius():
    # Reference: igus CF240.PUR data sheet, fixed bend radius 5 x d. The sensor cable turns down and back to the box.
    import saddle_box as S
    V3 = S.V3
    drop = V3.RX_GLAND[1] - V3.BOX_RX_Z
    assert drop >= 2 * 5 * V3.CABLE_RX[1]
    z = sorted((g[3], g[1]["af"] / 0.8660254 / 2) for g in S.GLANDS if g[2] < 0)
    assert z[1][0] - z[0][0] >= z[0][1] + z[1][1]                    # the two front glands can both be turned


def test_heat_closed_form():
    # Reference: Newton's law of cooling, dT = P / (h A), and the surface of a cuboid.
    import saddle_box as S
    h = S.heat()
    area = 2 * (0.1154 * 0.0654 + 0.1154 * 0.0304 + 0.0654 * 0.0304)
    assert h["rise_k"] == pytest.approx(h["total_w"] / (10.0 * area), abs=0.1)
