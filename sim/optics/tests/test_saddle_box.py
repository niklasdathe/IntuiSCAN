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
    front = g["board"][0] + S.BOARD[2] + S.CB.MODULE_LIFT + S.CB.MODULE_T + S.CB.MODULE_TOP           # Black Pill's USB socket is the highest part of the module
    assert front <= g["top"] - S.LID_AIR


def test_cables_end_at_the_glands_with_their_bend_radius():
    # Reference: igus CF240.PUR data sheet, fixed bend radius 5 x d. The sensor cable turns down and back to the box.
    import saddle_box as S
    V3 = S.V3
    drop = V3.RX_GLAND[1] - V3.BOX_RX_Z
    assert drop >= 2 * 5 * V3.CABLE_RX[1]


def test_chain_cable_fits_its_gland_and_the_chain():
    # Reference: igus catalogue EU2024, CF10.01.12: 12 cores, 7.5 mm at most, 5 x d in the chain; LAPP SKINTOP ST-M
    # table: M16 clamps 4 to 10 mm; igus E2.15.20.038.0 bends at 38 mm (IntuiLATHE params/coolant.yaml).
    import saddle_box as S
    k = S.CB.SUPPLY_CABLE
    assert sum(S.CHAIN_CORES.values()) == 12
    assert S.CHAIN_D == k["d"] == 7.5 and 4.0 <= S.CHAIN_D <= 10.0 and k["bend_moving"] * S.CHAIN_D <= S.CB.CHAIN_BEND == 38.0


def test_usb_cable_fits_its_gland_and_the_chain():
    # Reference: LAPP UNITRONIC FD CP (TP) plus product information, 0030962: 4.7 mm, 7.5 x d moving; SKINTOP ST-M table: M12 clamps
    # 3.5 to 7 mm; igus E2.15.20.038.0 bends at 38 mm (IntuiLATHE params/coolant.yaml).
    import saddle_box as S
    k = S.CB.USB_CABLE
    assert S.USB_D == k["d"] == 4.7 and 3.5 <= S.USB_D <= 7.0 and k["bend_moving"] * S.USB_D <= S.CB.CHAIN_BEND


def test_all_glands_on_one_face_clear_each_other_and_the_corners():
    # Reference: closed form, a hexagon of width af turns in a circle of af / cos 30 deg; box 115.4 mm long and the
    # lid screws' 103.00 mm spacing: maker's drawing 1550Z106BK (issue #170).
    import saddle_box as S
    assert {g[2] for g in S.GLANDS} == {1}
    z = sorted((g[3], g[1]["af"] / 0.8660254 / 2, g[1]["d"] / 2) for g in S.GLANDS)
    for a, b in zip(z[:-1], z[1:]):
        assert b[0] - a[0] >= a[1] + b[1] + 1.0
    assert z[0][0] - z[0][2] >= S.Z0 + S.BOSS and z[-1][0] + z[-1][2] <= S.Z0 + S.LEN - S.BOSS


def test_heat_closed_form():
    # Reference: Newton's law of cooling, dT = P / (h A), and the surface of a cuboid.
    import saddle_box as S
    h = S.heat()
    area = 2 * (0.1154 * 0.0654 + 0.1154 * 0.0304 + 0.0654 * 0.0304)
    assert h["rise_k"] == pytest.approx(h["total_w"] / (10.0 * area), abs=0.1)
