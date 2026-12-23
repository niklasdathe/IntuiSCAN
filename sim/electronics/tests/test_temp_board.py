"""Temperature board (issue #162): circuit, footprint and board file. No KiCad needed."""
import importlib.util
import os
import re
import sys

import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
TB = os.path.join(ROOT, "electronics", "temp_board")
spec = importlib.util.spec_from_file_location("temp_board_design", os.path.join(TB, "design.py"))
D = importlib.util.module_from_spec(spec)
spec.loader.exec_module(D)
sys.path.insert(0, os.path.join(ROOT, "electronics", "sensor_board"))
import sx                                  # noqa: E402


def read(ext):
    with open(os.path.join(TB, "temp_board." + ext), encoding="utf8") as f:
        return sx.load(f.read())


def test_circuit_follows_the_datasheet():
    # Reference: TI TMP117 datasheet SNOSD82D: DRV pins 1 SCL, 2 GND, 3 ALERT, 4 ADD0, 5 V+, 6 SDA; ADD0 to GND gives
    # address 1001000 (0x48); 0.1 uF from V+ to GND; pull-ups away from the sensor.
    assert D.PIN_NAMES == {"1": "SCL", "2": "GND", "3": "ALERT", "4": "ADD0", "5": "V+", "6": "SDA"}
    u = D.NETS["U1"]
    assert (u["1"], u["6"], u["2"], u["5"]) == ("SCL", "SDA", "GND", "+3V3") and u["4"] == "GND" and 0b1001000 == 0x48
    assert set(D.NETS["C1"].values()) == {"+3V3", "GND"} and D.PARTS["C1"][1] == "100n"
    assert not any(v[0] == "R" for v in D.PARTS.values())


def test_chip_land_pattern():
    # Reference: same datasheet, DRV0006A: pitch 0.65 mm, package 2 x 2 mm, pads 0.3 mm wide with rows 1.95 mm apart,
    # pins 1 to 3 down the left side and 4 to 6 up the right one. The thermal pad has no solder pad (rigid board).
    p = D.CHIP_PADS
    assert sorted(p) == list("123456")
    assert p["1"][1] - p["2"][1] == pytest.approx(0.65) and p["5"][1] - p["4"][1] == pytest.approx(0.65)
    assert p["1"][:2] == pytest.approx((-p["6"][0], p["6"][1])) and p["3"][:2] == pytest.approx((-p["4"][0], p["4"][1]))
    assert abs(p["1"][0] - p["6"][0]) == pytest.approx(1.95, abs=0.06)
    assert 0.3 <= p["1"][3] <= 0.65 - 0.15                       # least gap between pads: 0.15 mm


def test_board_file_matches_the_design():
    # Reference: the design table (regression of generated files); KiCad's own rule checks are in fab/*.rpt.
    b = read("kicad_pcb")
    got = {}
    for f in sx.find(b, "footprint"):
        ref = next(str(p[2]) for p in sx.find(f, "property") if p[1] == "Reference")
        for p in sx.find(f, "pad"):
            n = sx.find(p, "net")
            assert "B.Cu" not in str(sx.find(p, "layers")[0])     # the back stays flat
            got[(ref, str(p[1]))] = str(n[0][-1]).lstrip("/") if n else ""
    for ref, nets in D.NETS.items():
        for pin, net in nets.items():
            assert got[(ref, pin)] == net, (ref, pin)
    assert all(str(sx.find(s, "layer")[0][1]) == "F.Cu" for s in sx.find(b, "segment"))
    for rpt in ("erc.rpt", "drc.rpt"):
        with open(os.path.join(TB, "fab", rpt), encoding="utf8") as f:
            t = f.read()
        assert re.search(r"Found 0 DRC violations|ERC messages: 0", t)
