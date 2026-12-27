"""TLS-2 v3 head in 80 x 80 x 2 tube (issue #102): geometry checks that need no CAD kernel."""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "cad", "gen"))
sys.path.insert(0, ROOT)


def _v3():
    import tls2v3 as V3
    L = V3.layout()
    parts = V3.head(L)
    return V3, L, parts


def test_tube_voxel_volume_closed_form():
    # Reference: closed form. A 80 x 80 x 2 tube of length l holds (2(w+h)t - 4t^2) l
    # = 624 mm2 x l; the logged receiver tube (corner radii left out of the voxel log) must match.
    import concepts as K
    V3, L, parts = _v3()
    tube = next(P for P, g in parts if P.name == "tls2v3_rx_tube")
    C = K.Concept("t", "tube")
    C.log["rx_tube"] = [x for x in tube.vlog if x[3].startswith("xz")]
    occ, lo, body = K.voxelise(C.log, ["rx_tube"], [], 0.5)
    a, b, y0, y1 = V3.ext(L, 1)
    assert body * 0.5 ** 3 == pytest.approx(624.0 * (y1 - y0), rel=0.02)


def test_window_and_strips_cover_the_traced_field():
    # Reference: the traced field of params/tls2.yaml (optics.field_X_mm, -5.75..52.75, from
    # sim/optics/designs.compute_nominal); the beam runs at z = X in the head frame. The window
    # slot and the 66 mm lens strips must pass it whole (test_l1_crop.py: an aperture of
    # span + 2 mm passes the whole field).
    from sim.optics.receiver import load_params
    V3, L, parts = _v3()
    p = load_params()
    f0, f1 = p["receiver"]["field_X_mm"]["value"]
    assert V3.ZA - V3.SLOT_H / 2 < f0 and V3.ZA + V3.SLOT_H / 2 > f1
    assert V3.CROP >= (f1 - f0) + 2.0
    assert V3.ZA == pytest.approx((f0 + f1) / 2)


def test_everything_inside_the_tube():
    # Reference: closed form. Every logged part of a module lies inside the 80 x 80 tube section
    # (caps and gaskets close the ends); the tube is the outer skin.
    import concepts as K
    V3, L, parts = _v3()
    for s, mod in ((1, "rx"), (-1, "tx")):
        a, b, y0, y1 = V3.ext(L, s)
        for P, g in parts:
            if not isinstance(P, V3.VPart) or "tube" in P.name or "cap" in P.name:
                continue
            if (mod == "rx") != (P.name in ("tls2v3_L2_bar", "tls2v3_stop_carrier", "tls2v3_sensor_carrier")
                                 or "_rx" in P.name):
                continue
            for pts, z0, z1, op in P.vlog:
                if op != "join":
                    continue
                pts = np.asarray(pts)
                assert pts[:, 0].min() >= a + V3.TW - 1e-6 and pts[:, 0].max() <= b - V3.TW + 1e-6, P.name
                assert z0 >= V3.ZF - 1e-6 and z1 <= V3.ZT + 1e-6, P.name


def test_cable_bends_and_glands():
    # Reference: igus CF240.PUR data sheet 11/2025: bend radius at least 5 x d fixed, 14 x 0.14 mm2 is 7.5 mm and 4 x 0.14
    # is 5.5 mm; LAPP SKINTOP ST-M table: M16x1.5 clamps 4-10 mm, M12x1.5 3.5-7 mm. Closed form: the circle
    # through three points of a rounded corner has the bend radius.
    V3, L, parts = _v3()
    assert (V3.CABLE_RX[1], V3.CABLE_TX[1]) == (7.5, 5.5)
    assert 4.0 <= V3.CABLE_RX[1] <= 10.0 and 3.5 <= V3.CABLE_TX[1] <= 7.0
    for d, pts in V3.cable_runs(L).values():
        assert all(r >= 5.0 * d for p, r in pts[1:-1])
        q = V3.rounded(pts, 9)
        for i in range(len(pts) - 2):
            a, b, c = q[1 + 9 * i + 1], q[1 + 9 * i + 4], q[1 + 9 * i + 7]
            area2 = np.linalg.norm(np.cross(b - a, c - a))
            R = np.linalg.norm(a - b) * np.linalg.norm(b - c) * np.linalg.norm(c - a) / (2 * area2)
            assert R == pytest.approx(pts[i + 1][1], rel=1e-6)
        # the bends fit between the corners: the polyline never doubles back
        seg = np.diff(q, axis=0)
        seg = seg[np.linalg.norm(seg, axis=1) > 1e-6]
        cos = [x @ y / np.linalg.norm(x) / np.linalg.norm(y) for x, y in zip(seg[:-1], seg[1:])]
        assert min(cos) > 0.9


def test_cables_stay_inside_the_lathes_limits():
    # Reference: IntuiLATHE mechanics/design/enclosure.py lid_line(): the lid's inner faces are z = 97.5 (the window
    # reaches down to 91.5) and |x| + z = 253.8 on the front; issues #117 and #126: nothing behind y 171.2 on the
    # receiver, nothing behind y 145 on the illuminator.
    V3, L, parts = _v3()
    e = V3.cable_envelope(L)
    assert e["rx"]["run"]["y"][1] < 171.2 and e["tx"]["run"]["y"][1] < 145.0 and V3.ext(L, -1)[3] + 5.0 < 145.0
    d, pts = V3.cable_runs(L)["tx"]
    q = V3.rounded(pts, 40)
    assert q[:, 2].max() + d / 2 < 91.5
    front = q[q[:, 0] < 0]
    assert (front[:, 2] - front[:, 0]).max() + d / 2 * np.sqrt(2) < 253.8


def test_led_gap_matches_the_light_model():
    # Reference: the light model the accuracy simulation uses (sim/optics/transmitter.py led_gap_mm): the chip stands
    # 5 mm behind the diffuser. The CAD had them touching (issue #127).
    from sim.optics import transmitter as txm
    V3, L, parts = _v3()
    assert V3.LED_GAP == txm.TX_DESIGN["source"]["led_gap_mm"]
    assert V3.spacer_len() - V3.LED_STAR_T - V3.LED_DIE_H == pytest.approx(V3.LED_GAP)
    assert V3.LED_DIE_H + V3.LED_GAP > 2 * V3.CORE_D        # room for a soldered core on the star face


def test_temperature_sensor_bus_and_place():
    # Reference: closed form, RC rise time between 0.3 and 0.7 of the supply is ln(0.7 / 0.3) R C = 0.8473 R C. The limits
    # 400 pF and 1000 ns are those of standard mode in NXP UM10204 (unverified against the text).
    import tls2v3 as V3
    out = V3.run_length(V3.cable_runs(V3.layout())["rx"][1]) / 1000.0
    c = (out + 0.4) * 150e-12 + 20e-12                    # 0.4 m inside head and box, 150 pF/m, 20 pF of pins: assumed
    r = 4700.0                                            # only the pull-up on the carrier board: the temperature board has none (issue #162)
    assert c < 400e-12 and np.log(0.7 / 0.3) * r * c < 1000e-9
    # the board stays inside the height of the plate arm and the bar it is taped to
    L = V3.layout()
    h = V3.TEMP_BOARD[1]
    assert V3.ZF < V3.ZP + V3.TEMP_TOP - h < V3.ZP - 2.0 and 2.0 < V3.TEMP_TOP < 12.0      # touches both
