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


def test_receiver_cable_leaves_through_the_floor():
    # Reference: the lathe's layout limits recorded in issue #117: gland and bend within 172 mm of the
    # beam plane, at least 80 mm from the spindle axis (headstock box ends at 73.5 mm), at most 55 mm
    # below the tube. Gland size: LAPP SKINTOP ST-M 12x1.5 catalogue page (30 mm long, 8 mm thread, 15 AF).
    V3, L, parts = _v3()
    e = V3.cable_envelope(L)
    assert e["y"][1] <= 172.0 and e["x"][0] >= 80.0 and V3.ZB - e["z"][0] <= 55.0
    # the locknut inside clears the rods, the plate arm and sensor carrier foot, and the rear gasket
    r, yc = V3.GLAND_NUT[0] / 2, V3.cable_y(L.y_pix - V3.PIX_DEPTH + V3.CCD_FRONT)
    assert V3.GLAND_X - r > V3.rod_xz(1)[0][0] + V3.ROD_D / 2
    assert V3.GLAND_X + r < L.sf_rx - 14.0
    assert yc + r < V3.ext(L, 1)[3] - 3.0
