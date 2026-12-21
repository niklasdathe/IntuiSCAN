# TLS-mini bill of materials (v0.1, dated 2026-12-21, issue #18)

Machine-readable: `bom-mini.csv` (same columns as `../bom.csv`). Totals and the TLS-1 comparison:
`python3 docs/bom/mini/bom_mini_totals.py`. Nothing has been ordered.

Conventions as in `../bom.md`: EUR incl. 19 % VAT, net shop prices x 1.19, eBay/AliExpress "import duties included" taken
as gross, EUR 3 EU duty per HS code on China parcels, shipping once per supplier. **verified** = read from the supplier page
on 2026-12-20/21; **uncertain** = estimate or not readable. Every price here is an *assumption of cost*, not an order.
Lens: `params/tlsmini.yaml` 0.1.0, three identical N-BK7/K9 double-convex D40, EFL 80, CT 8 (Edmund #33-419 prescription).

## Result

| EUR incl. VAT + shipping | TLS-mini | of which uncertain | TLS-1 | Source of the TLS-1 figure |
|---|---|---|---|---|
| head + readout (optics, sensor, LED, stencil, windows, mirrors, sync, housing, bridge) | **275.73** | 182.02 | 566.35 | `bom.csv` E+B without section d |
| calibration (balls + 1 certified pin) | **77.30** | 11.90 | 518.34 | section d (8 pins DAkkS, gauge block, balls) |
| **bench total (head + calibration)** | **353.04** | | **1084.69** | `bom_totals.py` E+B |
| lathe add-ons (encoder, Z scale, brackets, interface) | 169.85 | 165.06 | 269.34 | build L |
| **on the lathe (bench + add-ons)** | **522.89** | | **1354.03** | E+B+L |

The head alone is **49 %** of the TLS-1 head; the bench total is **33 %** of TLS-1. With the catalogue lens instead of
commodity K9 (rows X01/X02, all verified) the head is **420.32** and the bench total about 498. The main uncertainty is the
price of three commodity D40 f80 K9 lenses (EUR 36 incl. shipping assumed): **no eBay.de, Amazon.de or AliExpress listing
with D40 / EFL 80 could be read** (AliExpress pages are unreadable to the tools; Amazon.de was not reachable). The nearest real
listings are quoted in `bom-mini.csv` M01 (D50-D300 plano-convex EUR 8.52 + 4.49 shipping, 2x D30 f50 EUR 8.84 + 7.44).
Thorlabs was not priced (catalogue page not readable); Edmund is the verified fallback: #33-382 PCX D40 f80 EUR 42.25 net
(38.00 at 10+), 3-4 days; the optics workstream's DCX #33-419 is USD 51 on edmundoptics.com (EU price not read).

## (a) Cheapest bench head

| Function | Part (price incl. VAT) | Conf. |
|---|---|---|
| 3 lenses | K9 D40 f80 x3, about 10 each + 6 ship = 36.00 | **uncertain** |
| Line sensor | TCD1304DG, DigiKey 48.56 (0 in stock, 50 due 29-Dec-2026) | verified, stock risk |
| Readout | WeAct STM32F401 6.00 + Rossel PCB 2.17 + parts 6.00 | uncertain |
| LED + driver + heatsink | SST-10-G starboard 14.49 (verified) + driver 8.00 + heatsink 2.00 (a generic 3 W green star costs 2.50 but has no spectrum, row X04) | mixed |
| Diffuser | opal PMMA 2 mm cut to D25: 4.00 (was 33.92 ground glass) | uncertain |
| Stencil | JLCPCB 100x100 foil 3.26 + ship 17.85 + duty 6.00 (shared with the PCB order) | verified/uncertain |
| 2 windows | slide glass cut 25x50x1: 5.00 (soda-lime; borosilicate not priced) | uncertain |
| 2 fold mirrors | first-surface Al 40x30x2, 2 x 5.00 (verified fallback Edmund #48-450 pair 84.49, row X05) | uncertain |
| Sync + temperature | Pico 2 5.50 + 5.00; 2 x TMP117 15.90 + 7.00 | verified/uncertain |
| Fasteners, inserts, felt, paint | 20.00 | uncertain |
| Housing, printed | 0.5 kg PETG/ASA 10.00 (own printer); JLC3DP quote not obtained (guess 70, row X06) | uncertain |
| Bridge | Al plate 272x102x10, sawn: 30.00 (JLCCNC quote not run) | uncertain |
| PSU, USB cable | 10.00 + 3.00 | uncertain |

Savings vs TLS-1 come from: D40 K9 lenses (36 vs 2 x 86.50 + 52.50 net + 25 ship net = about 298 incl. VAT), no rail/T-nuts (-38),
opal PMMA diffuser (-30), cheap mirrors, a smaller LED heatsink. Not saved: the sensor (48.56) and its stock risk.

## (b) Lathe add-ons (separate; owner has no encoder or scale yet, both are proposals)

| Item | EUR | Conf. |
|---|---|---|
| Spindle encoder 600 P/R (E6B2-CWZ6C type) + shipping | 25.68 | uncertain (genuineness) |
| Z glass scale Sino KA300 1 um TTL | 99.17 | uncertain (accuracy grade; 1 um is resolution, not accuracy) |
| 2 saddle brackets (as TLS-1 geometry) | 30.00 | uncertain |
| Encoder mount, cable, level shifters | 15.00 | uncertain |
| **Sum** | **169.85** | |

## (c) Calibration standards

| Item | EUR | Conf. |
|---|---|---|
| 5 precision steel balls G10, D3/D6/D10/D15/D20, 3.55 each (listing 1-20 mm, duties incl.) + 3.74 ship | 21.49 | price verified (eBay.de 146621693212, read 2026-12-21); **grade G10 is the seller's claim, no certificate**; D25 not offered |
| DIN 2269 class-1 pin D10, 31.80 net | 37.84 | verified |
| standard (non-DAkkS) calibration of that pin, 5.10 net per piece (DAkkS would be 18.20) | 6.07 | verified (Hoffmann page 483920 5) |
| Hoffmann shipping 10.00 net | 11.90 | uncertain |
| **Sum** | **77.30** | |

ISO 3290-1 G10 limits the diameter variation of a lot to about 0.5 um, but a ball's absolute diameter is only known after
calibration against the certified pin (check with the scanner against the pin, then the balls), so balls give lot-wise
reproducibility, not a size standard. Balls are used for scale/centre checks (a sphere's silhouette diameter is independent of
orientation). ISO 3290-1 values: **unverified** (text not checked).

## (d) Stencil for f = 80 mm

`python3 docs/bom/mini/stencil_mini.py` (reuses `stencil/make_stencil.py:stop_side`, writes nothing). Stop side 2 f tan(asin NA):
NA 0.0015 / 0.002 / 0.0025 / 0.003 / 0.0035 / **0.004** / 0.005 / 0.006 -> 0.240 / 0.320 / 0.400 / 0.480 / 0.560 / **0.640** / 0.800
/ 0.960 mm (TLS-1 strip S3 holds 0.45-1.8, so S3 must be regenerated with `F1_MM = 80`). Source aperture from
`tlsmini.yaml`: 1.9 x 1.4 mm (sigma 2.97 x 2.19); the TLS-1 source strips have squares up to 2.0 and 1.35-wide slots but **no
1.9 x 1.4 row**, so one row must be added to `SOURCE_LONG` before the foil is ordered. Field mask 90 um slot, 32 mm long (object
Z slice 90 um at m = -1, TLS-1 180 um). `stencil/make_stencil.py` was not changed in this workstream.
