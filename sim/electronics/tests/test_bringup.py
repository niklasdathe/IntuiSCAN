"""Bring-up test of the sensor board (issue #135): the limits in the document, and the check of the dark frames."""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "electronics", "sensor_board"))

import bringup as B   # noqa: E402
import design as D    # noqa: E402


def dark(level=0.3, noise_mv=1.0, n=100, gain=None):
    """Frames of a CCD in the dark behind the board's amplifier: `noise_mv` rms at the CCD."""
    g = D.gain() if gain is None else gain
    r = np.random.default_rng(1)
    v = level + g * noise_mv * 1e-3 * r.standard_normal((n, B.PIXELS))
    return np.clip(np.round(v / B.V_LSB), 0, 4095)


def failed(frames, unity=False):
    return [r[0] for r in B.check(frames, unity) if not r[-1]]


def test_a_good_board_passes_and_the_noise_is_read_back():
    # Reference: closed form: the noise put in at the CCD times the gain R10/R9, over the 3.3 V / 4096 step.
    rows = {r[0]: r for r in B.check(dark(noise_mv=1.0))}
    assert all(r[-1] for r in rows.values())
    assert rows["noise of a pixel, at the CCD"][1] == pytest.approx(1.0, rel=0.03)
    assert rows["dark level"][1] == pytest.approx(0.3, abs=B.V_LSB)
    assert failed(dark(2.5, gain=1.0), unity=True) == []


def test_faults_are_found():
    # Reference: TCD1304DG datasheet rev. 1.5: 3694 elements (p. 1), dark signal at most 5 mV (p. 3).
    assert failed(dark()[:, :-1]) == ["values per frame"]
    assert "dark level" in failed(dark(0.8))
    assert "noise of a pixel, at the CCD" in failed(dark(noise_mv=5))
    assert "noise of a pixel, at the CCD" in failed(np.full((100, B.PIXELS), 372))      # converter reads nothing
    assert "values at the end of the range" in failed(dark(0.0))
    for signal, bad in ((4e-3, False), (7e-3, True)):
        f = dark(noise_mv=0.5)
        f[:, 2000] += signal * D.gain() / B.V_LSB
        assert ("pixel farthest from the shielded ones" in failed(f)) == bad


def test_the_document_states_the_calculated_limits():
    # Reference: design.py (closed forms, checked against the datasheets in test_sensor_board.py); voltage divider.
    with open(os.path.join(ROOT, "docs", "bench", "sensor-board.md"), encoding="utf8") as f:
        doc = f.read()
    v = D.v_ccd()
    a, b = B.divider(1e3), B.divider(1 / (1 / 1e3 + 1 / 1.2e3))
    lo, hi = D.trim_range()
    assert lo < D.trim_for(a) < hi
    for text in (f"({v:.2f} V expected)", f"{v - B.CLK_HIGH_BELOW_VDD:.2f} V or more", f"{B.CLK_LOW} V or less",
                 f"about {a:.2f} V", f"about {b:.2f} V", f"about {D.os_gain(b, D.trim_for(a)):.2f} V", f"({D.gain():.2f} calculated",
                 f"{D.clamp_current() * 1e3:.0f} mA in D1", f"{D.settle_us(c_load=150e-12):.1f} µs with 150 pF",
                 f"{D.settle_us():.1f} µs with 300 pF"):
        assert text in doc, text
    assert 3.90 < v * 0.97 + 0.01 and v * 1.03 < 4.16
