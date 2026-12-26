# TLS-1 test sheet

Build id: ______  Date: ______  Operator: ______  params version: ______  calib id: ______
Room temperature at start / end: ______ / ______ °C   Warm-up: ______ min

| # | Test (procedure §) | Measured | Pass limit | Pass? |
|---|---|---|---|---|
| A2 | Collimation, beam size difference Y −62 vs +62 | ____ mm | ≤ 0.5 mm | |
| A5 | Telecentricity: growth of the 50 mm block's width per mm of Y | ____ µm/mm | 0.7 ± 1.5 µm/mm | |
| A6 | ESF width centre / field ends | ____ / ____ px | report | |
| T2 | Full well / conversion gain / read noise | ____ e⁻ / ____ µV/e⁻ / ____ e⁻ | full well ≥ 100 k e⁻ | |
| T1 | Datum shift per K (two runs) | ____ / ____ µm/K | runs agree within 0.3 µm/K | |
| V1 | Unseen pins: worst \|ΔD\| | ____ µm | ≤ 3 µm | |
| V2 | Repeatability Ø20, 100 frames, unaveraged σ | ____ µm | ≤ 0.5 µm | |
| V2a | Same, 5-frame / 25-frame averages | ____ / ____ µm | report with latency | |
| V3 | Depth ±0.5 mm, Ø10: worst change of D | ____ µm | ≤ 5 µm | |
| V4 | Stepped master: worst \|ΔD\| / shoulder Z error | ____ µm / ____ mm | ≤ 3 µm / ≤ 0.2 mm | |
| V5 | 0.3 mm groove floor read | yes / no | yes | |
| V6 | Surface offsets matte / turned / Al | ____ / ____ / ____ µm | report | |
| V7 | Dust before / after flat | ____ / ____ µm | report; flagged? | |
| V8 | Remount: worst \|ΔD\| after re-flat + datum | ____ µm | ≤ 3 µm | |

Attach: raw-v1 captures, calib.json, edges.csv/profile.json, temperatures, photos of the setup.
Results here are **measurements**; compare them with the predictions in `docs/sim/report.md` §11.
