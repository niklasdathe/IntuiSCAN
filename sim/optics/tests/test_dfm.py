"""Design-for-machining helpers and the v2.3 gasket groove (issue #64)."""
import json
import math
import os
import sys

import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "cad", "gen"))

import dfm  # noqa: E402

IN = 25.4


def test_offset_square_closed_form():
    # Reference: closed form. A square of side a offset outwards by d (edges moved along their
    # normals) is a square of side a + 2d with the same centre.
    a, d = 10.0, 1.5
    sq = [(0, 0), (a, 0), (a, a), (0, a)]
    out = np.array(dfm.offset_poly(sq, d))
    assert out.min(axis=0) == pytest.approx([-d, -d])
    assert out.max(axis=0) == pytest.approx([a + d, a + d])


def test_corner_radius_fits_the_edges():
    # Reference: closed form. A fillet of radius r between edges meeting at turn angle t has
    # tangent length r tan(t/2); the helper caps it at 0.45 of the shorter edge.
    pts = [(0, 0), (4, 0), (4, 40), (0, 40)]
    rad, cvx, ang = dfm.corner_radii(pts, 10.0, 10.0)
    assert all(cvx)
    assert ang == pytest.approx([90.0] * 4)
    for r in rad:
        assert r * math.tan(math.radians(45)) <= 0.45 * 4 + 1e-9


def test_clean_ring_collapses_short_edges():
    # Regression (no outside reference): a 1 mm jog in a 40 mm edge is removed.
    pts = [(0, 0), (20, 0), (20, 1), (40, 1), (40, 30), (0, 30)]
    out = dfm.clean_ring(pts, 3.0)
    P = np.array(out)
    edges = np.linalg.norm(np.roll(P, -1, axis=0) - P, axis=1)
    assert edges.min() >= 3.0


def test_groove_matches_the_gland_table():
    # Reference: Marco Rubber face-seal gland table (AS568 0.070 in cross-section): gland depth
    # 0.052 in, width 0.084 in; Parker O-ring handbook, face type seals: inside corner radius
    # >= 3 x cross-section. Values not checked against ISO 3601-2 (unverified).
    import tls2v2
    assert tls2v2.GR_D == pytest.approx(0.052 * IN, abs=0.01)
    assert tls2v2.GR_W == pytest.approx(0.084 * IN, abs=0.01)
    assert tls2v2.GR_RMIN == pytest.approx(3 * 0.070 * IN, abs=0.01)


def test_generated_groove_keeps_bend_radius_and_screw_land():
    # Reference: Parker bend rule as above; ISO 2306 tap drill for M3 is 2.5 mm, so a screw hole
    # edge is 1.25 mm from its axis: the groove edge must stay at least 1 mm beyond that.
    p = os.path.join(ROOT, "cad", "reports", "interference_tls2v2.json")
    rep = json.load(open(p))
    for mod, d in rep["shell"].items():
        assert d["groove_min_r"] >= 3 * 0.070 * IN - 0.01, mod
        assert d["groove_to_screw_min_mm"] >= 1.25 + 1.0, mod


def test_pour_test_box_with_pocket():
    # Reference: closed form. A 20 x 20 x 10 block with a 6 x 8 pocket 4 deep milled from the top
    # holds water over exactly the pocket (48 mm2, 4 mm deep); a slot run out through a side
    # drains it, and a step open to the side holds none.
    import traps
    occ = np.zeros((22, 22, 12), bool)
    occ[1:21, 1:21, 1:11] = True
    blk = occ.copy()
    blk[5:11, 5:13, 7:11] = False
    a, d, _ = traps.top_traps(blk, 1.0)
    assert a == pytest.approx(48.0)
    assert d == pytest.approx(4.0)
    slot = blk.copy()
    slot[5:11, 0:13, 7:11] = False            # pocket run out through the side
    assert traps.top_traps(slot, 1.0)[0] == 0.0
    step = occ.copy()
    step[1:8, 1:21, 6:11] = False             # a step across the whole part
    assert traps.top_traps(step, 1.0)[0] == 0.0


def test_pour_test_tilted_step_corner():
    # Reference: closed form. A step corner (tread 30 mm wide, riser at its low end, both ends
    # closed by walls) turned 45 deg about the trough axis holds a right isosceles triangle of
    # water with legs equal to the tread width: 30^2/2 = 450 mm2 of section per mm of length.
    # A chamfer steeper than the tilt in the corner leaves it dry.
    import traps
    nx, ny, nz = 44, 24, 46
    occ = np.zeros((nx, ny, nz), bool)
    occ[2:42, 2:22, 2:7] = True                # tread, top at z = 7
    occ[2:12, 2:22, 2:44] = True               # riser block at the low-x end, taller than the
    occ[2:42, 2:4, 2:44] = True                # water line (else it spills over the riser top)
    occ[2:42, 20:22, 2:44] = True              # end walls
    vol = traps.wet_local(occ, 45.0, 1.0)[:, 4:20].sum()
    assert vol / 16 == pytest.approx(450.0, rel=0.12)
    ch = occ.copy()
    t = np.tan(np.radians(50.0))
    for i in range(12, 42):
        top = 7 + int((42 - (i + 0.5)) * t)
        ch[i, 4:20, 7:min(top, 44)] = True     # 50 deg chamfer from the lip up to the riser
    assert traps.wet_local(ch, 45.0, 1.0).sum() == 0


def test_concept_tube_mass_against_published_kg_per_m():
    # Reference: trusted published data. Lemu (EN AW-6060 T66, EN 755-9 tolerances) lists the
    # 100 x 100 x 3 rectangular tube at about 3.14 kg/m; the sharp-corner section 2(w+h)t - 4t^2
    # at 2.70 g/cm3 must agree within the corner radii (a few per cent).
    import concepts_fig as cf
    assert cf.tube_kg_m(100, 100, 3) == pytest.approx(3.14, rel=0.03)


def test_concept_tube_voxel_volume_closed_form():
    # Reference: closed form. The concept voxeliser fills a 100 x 100 x 2 tube 200 mm long with
    # (2(w+h)t - 4t^2) x L = 156.8 cm3.
    import concepts as K
    C = K.Concept("t", "tube")
    K.tube(C, "t_tube", 0.0, 100.0, 0.0, 200.0, 2.0)
    occ, lo, body = K.voxelise(C.log, ["t_tube"], [], 1.0)
    assert body / 1e3 == pytest.approx(156.8, rel=0.01)


def test_emit_keeps_rotations_rigid():
    # Reference: closed form. A rotation matrix is orthonormal, R^T R = I; SolidCraft refuses a
    # placement with |R^T R - I| above 1e-9 (CLI 0.68.0 message, issue #92), which 4-decimal
    # rounding of a 45 deg rotation broke (1.9e-5).
    import sclib as s
    P = s.Part("a")
    P.box([0, 0, 0], [10, 10, 10])
    mv = [c for c in s.emit(P, "a", s.mat(s.rotx(45))) if c["command"] == "solid.move"][0]
    R = np.array(mv["params"]["matrix"])[:, :3]
    assert np.abs(R.T @ R - np.eye(3)).max() < 1e-12


def test_a_fit_check_that_left_pairs_out_is_not_passed():
    # Reference: output of SolidCraft 0.68.0 `inspect.interference` (fields budget_exceeded,
    # pairs_not_checked): a check is complete only when every pair was looked at (issue #218).
    import sclib as s
    whole = dict(budget_exceeded=False, pairs_candidate=471, pairs_not_checked=0, truncated=False, count=94)
    part = dict(whole, budget_exceeded=True, pairs_not_checked=12)
    assert s.incomplete([{}, whole]) == []
    assert s.incomplete([part, whole, "text"]) == [0]
