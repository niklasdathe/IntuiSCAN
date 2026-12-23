"""Traced light envelopes that the CAD checks use (issue #132). No CAD kernel needed."""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "cad", "gen"))
sys.path.insert(0, ROOT)


def _rays(**k):
    import beamtrace
    import tls2v3 as V3
    L = V3.layout()
    return beamtrace, V3, L, beamtrace.traced_rays(L, **k)


def test_receiver_light_at_the_stop_and_on_the_sensor():
    # Reference: closed form. All light passes the 0.6 mm stop, and paraxial imaging maps the field height h to |m| h
    # (Hecht, Optics, 5th ed., 5.2); 2 % allowed for distortion and the finite stop.
    B, V3, L, (tx, rx) = _rays()
    lo, hi = B.limits(rx, [L.s["stop"]])
    assert hi[0] - lo[0] == pytest.approx(L.j["stop_mm"], abs=0.01)
    lo, hi = B.limits(rx, [L.s["sensor"] - 1.0])
    assert hi[0] - lo[0] == pytest.approx(abs(L.m) * (L.field[1] - L.field[0]), rel=0.02)


def test_transmitter_shift_keeps_the_light_straight():
    # Reference: Snell's law, no bend without a surface: between object and window the ray keeps its slope, and moving
    # collimator and source together moves the light at the source by the same amount.
    B, V3, L, (tx, _) = _rays()
    tx2, _ = B.traced_rays(L, tx_shift=V3.K.TX_SHIFT)
    for (s, x), (s2, x2) in zip(tx, tx2):
        assert s2[-1] == pytest.approx(0.0) and s2[0] == pytest.approx(s[0] - V3.K.TX_SHIFT)
        assert (x2[-1] - x2[-2]) / (s2[-1] - s2[-2]) == pytest.approx((x[-1] - x[-2]) / (s[-1] - s[-2]), abs=1e-9)


def test_light_clears_window_slots_and_mirror_screws():
    # Reference: closed form, the head of an ISO 4762 M3 screw is 5.5 mm wide and 3 mm high.
    import concepts
    B, V3, L, (tx, rx) = _rays(tx_shift=concepts.TX_SHIFT)
    V3.head(L)
    for r, s in ((tx, -70.0), (rx, 70.0)):
        lo, hi = B.limits(r, [s])
        assert lo[0] > V3.ZA - V3.SLOT_H / 2 and hi[0] < V3.ZA + V3.SLOT_H / 2
    for mod, r, fold in (("tx", tx, L.sf_tx), ("rx", rx, L.sf_rx)):
        for it in L.kits[mod].items:
            if it["size"] != "M3" or it["direction"][2] < 0.5 or it["point"][1] > 30.0 or "socket" not in it["family"]:
                continue
            x, y, z = (float(v) for v in it["point"])
            if abs(y) < 1.25 + 2.75 and abs(x) < abs(fold):       # in the line leg, on the light's side of the mirror
                assert z + 3.0 < B.limits(r, [x])[0][0]
