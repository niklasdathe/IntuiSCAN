#!/usr/bin/env python3
"""Totals for docs/bom/mini/bom-mini.csv and the comparison with docs/bom/bom.csv (TLS-1).
B = bench head + readout, L = lathe add-ons, C = calibration, alt/opt = not counted.
TLS-1 equivalents: head = builds E+B minus section d; add-ons = build L; calibration = section d."""
import csv, os
h = os.path.dirname(os.path.abspath(__file__))
def load(p): return list(csv.DictReader(open(p)))
def gross(r):
    v = float(r["unit_price"]) * float(r["qty"])
    return v * (1 + float(r["vat_pct"]) / 100) if r["price_basis"] == "net" else v
def tot(rows, pred):
    sel = [r for r in rows if pred(r)]
    return sum(gross(r) for r in sel), sum(gross(r) for r in sel if r["confidence"] != "verified")
mini = load(os.path.join(h, "bom-mini.csv"))
t1 = load(os.path.join(h, "..", "bom.csv"))
rows = [("TLS-mini head + readout (B)", tot(mini, lambda r: r["build"] == "B")),
        ("TLS-mini lathe add-ons (L)", tot(mini, lambda r: r["build"] == "L")),
        ("TLS-mini calibration (C)", tot(mini, lambda r: r["build"] == "C")),
        ("TLS-1 head + readout (E+B, no section d)", tot(t1, lambda r: r["build"] in ("E", "B") and r["section"] != "d")),
        ("TLS-1 lathe add-ons (L)", tot(t1, lambda r: r["build"] == "L")),
        ("TLS-1 calibration (section d, E+B)", tot(t1, lambda r: r["build"] in ("E", "B") and r["section"] == "d"))]
for n, (g, u) in rows:
    print(f"{n:44s} {g:8.2f} EUR   of which uncertain {u:7.2f}")
mh, mc = rows[0][1][0], rows[2][1][0]
print(f"{'TLS-mini bench total (B+C)':44s} {mh + mc:8.2f}   TLS-1 bench total (E+B) {rows[3][1][0] + rows[5][1][0]:8.2f}")
print(f"{'TLS-mini on lathe (B+C+L)':44s} {mh + mc + rows[1][1][0]:8.2f}   TLS-1 on lathe (E+B+L) {sum(r[1][0] for r in rows[3:]):8.2f}")
alt = {r["id"]: gross(r) for r in mini if r["build"] == "alt"}
print("alternatives (not counted):", {k: round(v, 2) for k, v in alt.items()})
lens_alt = alt["X01"] + alt["X02"]
print(f"verified-catalogue lens swap (X01+X02 instead of M01+M02): total B becomes {mh - tot(mini, lambda r: r['id'] in ('M01','M02'))[0] + lens_alt:.2f}")
