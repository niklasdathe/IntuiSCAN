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
    assert sum(n for n, _ in C.MINUTES.values()) == len(made)
    stock = next(r for r in C.rows() if r["part"].startswith("Aluminium stock"))
    assert float(stock["qty"]) == pytest.approx(rep["stock"]["kg_without_brackets"], abs=0.02)


def test_total_and_report_agree_with_the_price_list():
    # Reference: plain sum of quantity times price, plus minutes / 60 times the hourly rate and overhead.
    with open(os.path.join(ROOT, "docs", "bom", "v3_100pcs.csv")) as f:
        R = list(csv.DictReader(f))
    assert all(r["kind"] in ("read", "assumed") and (r["kind"] == "assumed" or r["source"]) for r in R)
    parts = sum(float(r["qty"]) * float(r["unit_eur"]) for r in R)
    work = sum(n * m for n, m in C.MINUTES.values()) / 60 * 45.0 * 1.18
    assert sum(C.totals().values()) == pytest.approx(parts + work)
    with open(os.path.join(ROOT, "docs", "bom", "v3-cost.md")) as f:
        assert f"**Total EUR {parts + work:.0f}**" in f.read()
