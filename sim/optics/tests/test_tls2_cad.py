"""TLS-2 CAD layout (cad/gen/tls2.py, cad/reports/tls2_layout.json): geometry checks
against closed-form optics, catalogue data and plane geometry. Runs without SolidCraft."""
import json
import math
import os
import sys

import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "cad", "gen"))
import tls2  # noqa: E402

LAY = json.load(open(os.path.join(ROOT, "cad", "reports", "tls2_layout.json")))


def test_sag_gives_edmund_edge_thickness():
    # Reference: Edmund Optics #45-371 (D75, EFL 200, N-BK7 PCX): CT 8.74 mm, ET 1.70 mm
    # (product page read 2026-12-21); sphere sag s = R - sqrt(R^2 - r^2), R = f (n_d - 1).
    R = 200.0 * (tls2.N_K9 - 1)
    assert 8.74 - tls2.sag(R, 37.5) == pytest.approx(1.70, abs=0.05)


def test_bitelecentric_magnification():
    # Reference: bi-telecentric (4f) magnification m = -f2/f1 (Hecht, Optics, 5th ed., sec. 6.2).
    m = LAY["metrics"]
    assert m["m_axis"] == pytest.approx(-m["efl2"] / m["efl1"], rel=0.01)


def test_l2_pair_efl_thin_lens_combination():
    # Reference: two thin lenses 1/F = 1/f1 + 1/f2 - d/(f1 f2) (Hecht, Optics, 5th ed.,
    # sec. 6.1); for 2 x f80 at the 30 mm vertex gap, F = 49.2 mm. The traced thick pair
    # must agree to 1 %.
    f, d = LAY["L2"]["element_focal_mm"], LAY["L2"]["vertex_gap_mm"]
    F = 1.0 / (2.0 / f - d / (f * f))
    assert LAY["metrics"]["efl2"] == pytest.approx(F, rel=0.01)


@pytest.mark.parametrize("side,d_in,d_out", [("rx", (1, 0), (0, 1)), ("tx", (0, -1), (1, 0))])
def test_fold_mirrors_turn_the_beam_toward_the_tailstock(side, d_in, d_out):
    # Reference: law of reflection in vector form d' = d - 2 (d.n) n (Hecht, Optics, 5th ed.,
    # sec. 4.3); both arms must leave along +Y (machine +Z, tailstock side).
    L = tls2.Lay()
    _, n, d = tls2.mirror_frame(L, side)
    v = np.array(d_in, float)
    r = v - 2 * np.dot(v, n) * n
    assert np.allclose(r, d_out)
    assert abs(np.dot(n, d)) < 1e-12


def test_clip_halves_a_square():
    # Reference: closed form; the diagonal x + y = 0 cuts the square [-1, 1]^2 into halves (area 2).
    q = tls2.clip(tls2.rect(-1, 1, -1, 1), np.array([1.0, 1.0]) / math.sqrt(2), 0.0)
    x, y = np.array(q).T
    area = 0.5 * abs(np.dot(x, np.roll(y, 1)) - np.dot(y, np.roll(x, 1)))
    assert area == pytest.approx(2.0)


def test_field_covers_the_d100_chuck():
    # No outside reference: owner's requirement (radius field -4 ... 51 mm, docs/optics/compact.md);
    # regression on the traced layout the CAD is built from.
    lo, hi = LAY["metrics"]["field_mm"]
    assert lo <= -4.0 and hi >= 51.0


def test_v2_holder_pocket_section_has_catalogue_thickness():
    # Reference: Edmund Optics #45-371 CT 8.74 mm / ET 1.70 mm (D75 f200 PCX, page read
    # 2026-12-21): the clamshell pocket section (lens profile, zero clearance) must be CT wide
    # on the axis and ET wide at the rim.
    import tls2v2
    el = (0.0, 200.0 * (tls2.N_K9 - 1), 8.74, math.inf)
    pts = np.array(tls2v2.lens_profile(el, 75.0, 0.0))
    width = lambda z: np.ptp(pts[np.isclose(pts[:, 1], z)][:, 0])
    assert width(0.0) == pytest.approx(8.74, abs=1e-6)
    assert width(37.5) == pytest.approx(1.70, abs=0.05)


def test_v21_channel_passes_the_field():
    # No outside reference: owner's field requirement (radius -4 ... 51 mm, full D100 chuck,
    # docs/optics/compact.md) and the traced field in tls2_layout.json; regression test that the
    # v2.1 beam channel (radial half height, the tx field stop) passes the whole field.
    import yaml
    with open(os.path.join(ROOT, "cad", "gen", "cad_params.yaml")) as f:
        ch = yaml.safe_load(f)["tls2v2"]["channel_half_mm"]["value"]
    lo, hi = LAY["metrics"]["field_mm"]
    za = 23.5   # optical axis above the spindle axis (X_axis, params/tls1.yaml)
    assert za - ch <= min(lo, -4.0) and za + ch >= max(hi, 51.0)
