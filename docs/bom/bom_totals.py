#!/usr/bin/env python3
"""Sum docs/bom/bom.csv (or the CSV given as the first argument, e.g. tls2_bom.csv) into the build totals quoted in docs/bom/bom.md.
E = initial optical experiment, B = functional bench prototype (includes E),
L = integrated lathe prototype (includes E and B). 'opt' and 'equip' are listed apart."""
import csv, os, sys
FX = {"EUR": 1.0}
path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), "bom.csv")
rows = list(csv.DictReader(open(path)))
def gross(r):
    v = float(r["unit_price"]) * float(r["qty"]) * FX[r["currency"]]
    return v * (1 + float(r["vat_pct"]) / 100) if r["price_basis"] == "net" else v
groups = {}
for r in rows:
    groups.setdefault(r["build"], []).append(r)
def tot(keys):
    g = sum(gross(r) for k in keys for r in groups.get(k, []))
    unc = sum(gross(r) for k in keys for r in groups.get(k, []) if r["confidence"] != "verified")
    return g, unc
for name, keys in [("E initial experiment", ["E"]), ("B bench prototype", ["E", "B"]),
                   ("L lathe prototype", ["E", "B", "L"]), ("equipment (if not owned)", ["equip"]),
                   ("options / upgrades (all)", ["opt"])]:
    g, u = tot(keys)
    print(f"{name:28s} {g:8.2f} EUR incl. VAT+shipping   of which uncertain {u:7.2f} EUR")
for k in ["E", "B", "L"]:
    print(k, "items only:", round(tot([k])[0], 2))
