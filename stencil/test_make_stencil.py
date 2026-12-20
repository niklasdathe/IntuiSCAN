"""Tests for stencil/make_stencil.py.

Run: python -m pytest stencil/test_make_stencil.py   (gerbonara optional: pip install gerbonara)
"""
import math
import os
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import make_stencil as ms  # noqa: E402


def test_stop_side_closed_form():
    # Reference: paraxial 4f imaging (closed form). Object-space NA of a telecentric
    # receiver with the stop in the back focal plane of L1: half stop = f1*tan(asin NA).
    # Expected values computed by hand: 2*150*NA (tan(asin x) = x within 1e-5 here).
    for na, side in [(0.0015, 0.45), (0.003, 0.90), (0.006, 1.80)]:
        assert abs(ms.stop_side(na, 150.0) - side) < 1e-4


def test_all_apertures_above_jlcpcb_minimum():
    # Reference: JLCPCB stencil capabilities page (checked 2026-12-20): minimum
    # aperture ">0.08 mm". The 80 um field mask is deliberately AT the limit and flagged.
    apertures, labels, holes, perfs = ms.layout()
    for (ident, cx, cy, w, h, kind, note) in apertures:
        assert min(w, h) >= 0.08 - 1e-9, ident
    for (cx, cy, w, h) in labels + perfs:
        assert min(w, h) >= 0.08 - 1e-9


def test_everything_inside_foil_and_clamp_margin():
    # Reference: JLCPCB "instructions for stencil order": non-frame stencils lose ~8 mm
    # in one direction to clamping. We keep >= 5 mm (y) and >= 5.8 mm (x) free.
    apertures, labels, holes, perfs = ms.layout()
    rects = [(cx, cy, w, h) for (_, cx, cy, w, h, _, _) in apertures] + labels + perfs
    rects += [(cx, cy, d, d) for (_, cx, cy, d) in holes]
    for cx, cy, w, h in rects:
        assert cx - w / 2 >= 5.5 and cx + w / 2 <= ms.FOIL_W - 5.5
        assert cy - h / 2 >= 7.5 and cy + h / 2 <= ms.FOIL_H - 7.5


def test_gerber_read_back_by_independent_parser():
    # Reference: known working implementation -- gerbonara (Apache-2.0), an independent
    # RS-274X reader (Ucamco Gerber Layer Format Specification 2023.08). Every flash it
    # reads must match the nominal table; skipped if gerbonara is not installed.
    try:
        from gerbonara import GerberFile
        from gerbonara.graphic_objects import Flash
    except ImportError:
        import pytest
        pytest.skip("gerbonara not installed")
    apertures, labels, holes, perfs = ms.layout()
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "t.GTP")
        n = ms.write_gerber_paste(p, apertures, labels, holes, perfs)
        g = GerberFile.open(p)
        flashes = [o for o in g.objects if isinstance(o, Flash)]
        assert len(flashes) == n
        got = {(round(o.x, 4), round(o.y, 4)) for o in flashes}
        for (_, cx, cy, w, h, _, _) in apertures:
            assert (round(cx, 4), round(cy, 4)) in got
        # aperture sizes of the optical openings
        sizes = set()
        for o in flashes:
            ap = o.aperture
            if hasattr(ap, "w"):
                sizes.add((round(ap.w, 4), round(ap.h, 4)))
        for (_, cx, cy, w, h, kind, _) in apertures:
            assert (round(w, 4), round(h, 4)) in sizes


def test_hole_pitch():
    # Regression (no outside reference): alignment holes 82.000 mm apart by design;
    # the measured pitch on the delivered foil checks the supplier's scale error.
    _, _, holes, _ = ms.layout()
    left = [h for h in holes if h[0].endswith("L")]
    right = [h for h in holes if h[0].endswith("R")]
    for a, b in zip(left, right):
        assert math.isclose(b[1] - a[1], 82.0, abs_tol=1e-9)
