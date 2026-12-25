"""Lathe board (issue #183): signals from the lathe to the scanner, 5 V, board file. No KiCad needed."""
import importlib.util
import math
import os
import re
import sys

import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
LB = os.path.join(ROOT, "electronics", "lathe_board")
sys.path.insert(0, os.path.join(ROOT, "electronics", "sensor_board"))
import sx                                  # noqa: E402


def _load(name, folder):
    spec = importlib.util.spec_from_file_location(name, os.path.join(ROOT, "electronics", folder, "design.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


D = _load("lathe_board_design", "lathe_board")
CB = _load("carrier_board_design_l", "carrier_board")


def test_scanner_plug_matches_the_carrier_board():
    # Reference: the other end of the cable, electronics/carrier_board/design.py plug J3, pin for pin.
    here, there = D.PARTS["J4"]["nets"], CB.PARTS["J3"]["nets"]
    kind = lambda n: "5V" if n.startswith("+5V") else "GND" if n == "GND" else n.split("_")[0] + n.split("_")[1][0]
    assert {k: kind(v) for k, v in here.items()} == {k: kind(v) for k, v in there.items()}
    assert list(map(kind, here.values())) == ["5V", "5V", "GND", "GND", "SPA", "SPB", "SPZ", "ZA", "ZB", "ZZ"]


def _gate(ref, a, y):
    n = D.PARTS[ref]["nets"]
    return n[a], n[y]


def test_receiver_pins_and_polarity():
    # Reference: TI AM26LS32A datasheet, pin functions: 1A 2, 1B 1, 1Y 3; 2A 6, 2B 7, 2Y 5; 3A 10, 3B 9, 3Y 11; G 4, /G 12, GND 8, VCC 16.
    # Output is high when A is above B, so the + line of the drive belongs on A.
    n = D.PARTS["U1"]["nets"]
    for x, a, b, y in (("A", "2", "1", "3"), ("B", "6", "7", "5"), ("Z", "10", "9", "11")):
        assert (n[a], n[b], n[y]) == (f"Z{x}_P", f"Z{x}_N", f"RX_{x}")
    assert (n["4"], n["8"], n["12"], n["16"]) == ("+5V", "GND", "GND", "+5V")
    assert {x["nets"]["1"][:2] for r, x in D.PARTS.items() if x["value"] == "120R"} == {"ZA", "ZB", "ZZ"}


def test_spindle_copy_is_not_inverted_and_leaves_the_controller_alone():
    # Reference: TI SN74HC14 datasheet: six inverters, 1-2, 3-4, 5-6, 9-8, 11-10, 13-12. Two in a row do not invert.
    inv = dict(_gate("U2", a, y) for a, y in (("1", "2"), ("3", "4"), ("5", "6"), ("9", "8"), ("11", "10"), ("13", "12")))
    for x in "ABZ":
        assert inv[inv[f"ENC_{x}F"]] == f"BUF_{x}"
        on_bare = {r for r, p in D.PARTS.items() if f"ENC_{x}" in p["nets"].values()}
        assert {"J1", "J2"} < on_bare and not on_bare & {"J4", "U1", "U2"}         # no scanner line touches the controller's line


def test_z_scale_and_rate():
    # Reference: StepperOnline A6-RS manual: C00.28 is pulses per motor turn (section 4.1.6), 0 to 4194304, outputs at most 4 Mpps;
    # quadrature: four counts per pulse; SFU2005 screw: 5 mm per turn. Issue IntuiLATHE 125: about 1 um per count.
    assert D.z_resolution() == pytest.approx(0.001)
    assert D.z_count_rate() == pytest.approx(6000 / 60 * 5 / 0.001)
    assert D.z_count_rate() / 4 < 4e6 and D.z_count_rate() < 1e6
    assert D.z_count_rate() / 125 < 32767                                  # the scanner's 16-bit counter between two frames


def test_levels_at_the_scanner():
    # Reference: TI SN74LVC14A datasheet, thresholds 0.6 V (lowest) and 2.0 V (highest); TI AM26LS32A: low at most 0.4 V, high at least 2.7 V.
    # By hand: (5.25 - 0.4) / 2247.276 ohm = 2.158 mA over 47.276 ohm = 0.102 V.
    assert D.low_at_scanner() == pytest.approx(0.4 + 0.1020, abs=1e-3) and D.low_at_scanner() < 0.6
    assert CB.R_PULL == 2.2e3 and 2.7 > 2.0


def test_encoder_line():
    # Reference: Omron E6B2-CWZ6C datasheet: sinks 35 mA, 100 kHz; RC rise in closed form to the highest threshold in TI's SN74HC14 datasheet, 3.13 of 4.5 V.
    assert D.SUPPLY[1] / D.R_PULL < 0.035
    tau = 2200 * 400e-12 + 1000 * 100e-12
    assert D.encoder_delay() == pytest.approx(tau * math.log(4.5 / 1.37)) and D.encoder_delay() < 1 / 100e3 / 4


def test_supply_voltage():
    # Reference: Ohm's law by hand: 0.6 A x (0.21 + 0.276) ohm = 0.2916 V. Needed at the scanner: 4.75 V (IntuiLATHE issue 125).
    # AM26LS32A: 4.75 to 5.25 V (TI).
    assert D.volts_at_scanner() == pytest.approx(5.15 - 0.2916) and D.volts_at_scanner() >= 4.75
    assert D.SUPPLY[1] <= 5.25


def test_board_file_matches_the_design():
    # Reference: the design table (regression of generated files); KiCad's own rule checks are in fab/*.rpt.
    with open(os.path.join(LB, "lathe_board.kicad_pcb"), encoding="utf8") as f:
        b = sx.load(f.read())
    got = {}
    for f in sx.find(b, "footprint"):
        ref = next(str(p[2]) for p in sx.find(f, "property") if p[1] == "Reference")
        for p in sx.find(f, "pad"):
            n = sx.find(p, "net")
            got[(ref, str(p[1]))] = str(n[0][-1]).lstrip("/") if n else ""
    for ref, p in D.PARTS.items():
        for pin, net in p["nets"].items():
            assert got[(ref, pin)] == net, (ref, pin)
    for rpt, want in (("erc.rpt", ["ERC messages: 0"]), ("drc.rpt", ["Found 0 DRC violations", "Found 0 unconnected pads"])):
        with open(os.path.join(LB, "fab", rpt), encoding="utf8") as f:
            t = f.read()
        assert all(re.search(w, t) for w in want)
