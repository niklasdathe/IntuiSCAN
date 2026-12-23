"""Pour test on tessellated solids (issue #85)."""
import os
import struct
import sys

import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "cad", "gen"))

import meshpour  # noqa: E402


def box_tris(lo, hi):
    lo, hi = np.asarray(lo, float), np.asarray(hi, float)
    c = np.array([[lo[0] if i & 1 == 0 else hi[0], lo[1] if i & 2 == 0 else hi[1], lo[2] if i & 4 == 0 else hi[2]]
                  for i in range(8)])
    q = [(0, 2, 3, 1), (4, 5, 7, 6), (0, 1, 5, 4), (2, 6, 7, 3), (0, 4, 6, 2), (1, 3, 7, 5)]
    return np.array([[c[a], c[b], c[d]] for a, b, cc, d in q for (a, b, d) in ((a, b, cc), (a, cc, d))])


def write_stl(path, tris):
    with open(path, "wb") as f:
        f.write(b"\0" * 80 + struct.pack("<I", len(tris)))
        for t in tris:
            f.write(struct.pack("<3f", 0, 0, 0) + struct.pack("<9f", *t.reshape(-1)) + b"\0\0")


def test_box_volume_closed_form(tmp_path):
    # Reference: closed form. A 30 x 20 x 10 box holds 6000 mm3; ray-parity voxels at h 0.5
    # must match it within a voxel layer.
    p = tmp_path / "b.stl"
    write_stl(p, box_tris([0, 0, 0], [30, 20, 10]))
    occ, lo = meshpour.voxelise_stl([str(p)], 0.5)
    assert occ.sum() * 0.125 == pytest.approx(6000.0, rel=0.03)


def test_counterbore_cup_holds_water_closed_form(tmp_path):
    # Reference: closed form. A 40 x 40 x 20 block with a 10 x 10 x 10 pocket in its top face
    # (built as five overlapping boxes, as an assembly of bodies) holds water over the pocket
    # area, 100 mm2, 10 mm deep; tilted 60 deg the pocket's water line stays inside it, so it
    # still holds some. The prism-log pour test can't see such a pocket (issue #85).
    parts = [([0, 0, 0], [40, 40, 10]), ([0, 0, 0], [15, 40, 20]), ([25, 0, 0], [40, 40, 20]),
             ([0, 0, 0], [40, 15, 20]), ([0, 25, 0], [40, 40, 20])]
    paths = []
    for k, (a, b) in enumerate(parts):
        p = tmp_path / f"p{k}.stl"
        write_stl(p, box_tris(a, b))
        paths.append(str(p))
    res, occ, lo = meshpour.pour(paths, 0.5, angles=(0.0, 60.0))
    assert res["0"]["trap_area_mm2"] == pytest.approx(100.0, rel=0.12)
    assert res["0"]["trap_depth_max_mm"] == pytest.approx(10.0, abs=0.6)
    assert res["60"]["trap_area_mm2"] > 0.0


def test_x_cylinder_volume_closed_form(tmp_path):
    # Reference: closed form pi d^2 / 4 l. The stub that stands for a cable in its gland.
    p = tmp_path / "c.stl"
    meshpour.write_x_cylinder(str(p), 10.0, -20.0, 3.0, 4.0, 8.0)
    occ, lo = meshpour.voxelise_stl([str(p)], 0.5)
    assert occ.sum() * 0.125 == pytest.approx(np.pi * 16.0 * 30.0, rel=0.03)
