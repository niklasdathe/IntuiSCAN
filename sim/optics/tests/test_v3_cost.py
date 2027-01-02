"""Parts cost of the v3 scanner at 100 pieces (issue #133)."""
import csv
import importlib.util
import json
import os

import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
spec = importlib.util.spec_from_file_location("v3_cost", os.path.join(ROOT, "docs", "bom", "v3_cost.py"))
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)


def test_every_made_part_is_priced_and_the_mass_agrees():
    # Reference: the part list and stock mass that the CAD build writes (cad/reports/tls2v3.json).
    with open(os.path.join(ROOT, "cad", "reports", "tls2v3.json")) as f:
        rep = json.load(f)
    made = [n for n in rep["made_parts"] if "bracket" not in n]           # the ModuLathe brackets are not part of the lathe build
    assert sum(n for _, n, _, _ in C.machining()) == len(made)
    stock = next(r for r in C.rows() if r["part"].startswith("Aluminium stock"))
    assert float(stock["qty"]) == pytest.approx(rep["stock"]["kg_without_brackets"], abs=0.02)


def test_total_and_report_agree_with_the_price_list():
    # Reference: plain sum of quantity times price, plus the machining rows.
    with open(os.path.join(ROOT, "docs", "bom", "v3_100pcs.csv")) as f:
        R = list(csv.DictReader(f))
    assert all(r["kind"] in ("read", "assumed") and (r["kind"] == "assumed" or r["source"]) for r in R)
    parts = sum(float(r["qty"]) * float(r["unit_eur"]) for r in R)
    work = sum(e for *_, e in C.machining())
    assert sum(C.totals().values()) == pytest.approx(parts + work)
    with open(os.path.join(ROOT, "docs", "bom", "v3-cost.md")) as f:
        assert f"**Total EUR {parts + work:.0f}**" in f.read()


def test_laser_work_closed_form():
    # Reference: closed form, by hand. An 80 x 80 end cap of 4 mm sheet with four M3 tapping holes of 2.5 mm: cut 4 x 80 + 4 pi 2.5
    # = 351 mm. At 6 m/min with 1 s per pierce that is 3.5 s + 5 s = 0.142 min.
    with open(os.path.join(ROOT, "cad", "reports", "tls2v3.json")) as f:
        d = json.load(f)["laser"]["tls2v3_rx_cap_front"]
    assert d == dict(t_mm=4.0, cut_mm=351, contours=5, bends=0, taps=4, sinks=0)
    cut, bend, hand = C.laser_part("tls2v3_rx_cap_front", d)
    assert cut == pytest.approx(0.1418, abs=1e-3) and bend == 0 and hand == pytest.approx(0.5 + 4 * 0.25)


def test_bent_carrier_flat_length():
    # Reference: closed form. A 90 degree bend with inside radius 4 in 4 mm sheet has its neutral line, taken at half the thickness,
    # on radius 6: arc 9.42 mm. Stop carrier, leg 50 and foot 30 over the outside: 42 + 22 + 9.42 = 73.42 mm long, 28 wide.
    with open(os.path.join(ROOT, "cad", "reports", "tls2v3.json")) as f:
        d = json.load(f)["laser"]["tls2v3_stop_carrier"]
    slot, notches = 2 * (3.4 + 2 * 1.0 + 3.4 + 2 * 6.0), 4 * 1.5
    assert d["cut_mm"] == pytest.approx(2 * (73.42 + 28) + notches + 2 * slot + 2 * (8 + 10) + 2 * 3.14159 * 2.5, abs=1.0) and d["bends"] == 1
