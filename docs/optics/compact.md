# TLS-2: a smaller, cheaper head that still scans the full Ø100 chuck

Status 2026-12-21: **design study, simulated only.** Every performance number below is a
prediction of the ray-trace model (`sim/optics/studies/compact.py`, results in
`sim/optics/out/compact.json`); every price is labelled verified or uncertain in
`docs/bom/tls2_bom.csv`. Nothing was bought or built.

Owner's ask: much cheaper than a desktop lathe, fits easily on one, easier to make, and still
scans the whole Ø100 chuck as a reference. So the radius field must stay at least
−4 … 51 mm (Ø ≤ 8 mm parts with both edges, the R50 chuck edge plus 1 mm runout). A 1:1 Ø50
head was rejected for that reason.

## 1. Result

| | TLS-1 (v0.2.0) | **TLS-2 (proposed)** |
|---|---|---|
| Receiver L1 | 1 × Ø75 f150 (Edmund) | **2 × Ø75 f200 K9 PCX, 8 mm gap (EFL 103)** |
| Receiver L2 | 2 × Ø50 f150 (EFL 75) | **2 × Ø40 f100 K9 PCX (EFL 50)** |
| Collimator | 1 × Ø75 f150 (Edmund) | **2 × Ø75 f200 glass biconvex (eBay, €15.65 each)** |
| Magnification on axis | −0.501 | −0.485 |
| Object → sensor | 444 mm | **308 mm** |
| Source → sensor, unfolded | 663 mm | **486 mm** |
| Folded head, top view | 378 × 355 mm | **322 × 260 mm** (−38 % footprint) |
| Traced field (nominal) | −4.25 … 51.25 mm | **−6.5 … 53.5 mm** |
| Builds whose field covers −4 … 51 (60 cheap-K9 builds) | 60 % | **98 %** |
| Distortion at the field edge | 4.3 % | **0.29 %** |
| Max defocus over the field | 0.22 waves | **0.08 waves** |
| Max object-space chief angle (depth sensitivity) | 2.4 mrad | 3.2 mrad |
| Calibrated diameter error, worst over field, p50 / p95 (set A) | 0.61 / 1.06 µm | 0.61 / 1.02 µm |
| Same, with the cheap calibration set B | – | 0.69 / 1.14 µm |
| Head temperature → datum on D | −5.6 µm/K | −5.5 µm/K (Al), −4.3 µm/K (PETG body) |
| Bench build, delivered DE incl. VAT | €1,085 | **€474** (€248 of it uncertain) |
| Lathe build | €1,354 | **€531** (no Z glass scale, see §6) |

The shorter design is *better* optically, not just smaller: a pair of weak lenses has much
less field curvature and pupil aberration than one strong singlet, so distortion drops from
4.3 % to 0.3 % and the field grows by 3 mm. That also fixes TLS-1's known shortfall above
Ø86 (gap in `README.md`), which came from the field being 1–2 mm too short at the top.

![Optical trains to scale](../figures/optics/compact_layout.png)

![Folded heads to scale, top view](../figures/optics/compact_package_top.png)

## 2. Candidates traced

All bi-telecentric, NA 0.003, TCD1304, object at the L1 front focal plane, stop at the
minimax-telecentric position (`designs.compute_nominal`). Nominal values (60-build MC only
for the chosen one):

| Candidate | Field (mm) | Distortion | Defocus | Chief angle | Obj → sensor |
|---|---|---|---|---|---|
| TLS-1 baseline, 1 × f150 | −4.25 … 51.25 | 4.3 % | 0.22 λ | 2.4 mrad | 444 |
| **2a: 2 × PCX Ø75 f200, gap 8** | −6.5 … 53.5 | 0.29 % | 0.08 λ | 3.2 mrad | 308 |
| 2b: 2 × biconvex Ø75 f200, gap 8 | −6.0 … 53.0 | 0.33 % | 0.09 λ | 6.0 mrad | 311 |
| 2c: 2 × PCX Ø75 f250 (EFL 125) | −5.75 … 52.75 | 0.13 % | 0.06 λ | 1.4 mrad | 378 |

- **2a is chosen.** 2c is optically best but 70 mm longer. 2b uses the cheapest lenses found
  (biconvex magnifier glass, €15.65 delivered) but doubles the chief angle; in a 12-build
  check its calibrated error was p95 1.4 µm against 1.1 µm for 2a. It stays the fallback if
  K9 PCX Ø75 lenses turn out to be expensive.
- The **8 mm air gap** in the L1 pair lifts the pair EFL from 101 to 103 mm (m −0.485).
  With a 1 mm gap only 92 % of ±5 % focal-length builds covered −4 … 51; with 8 mm, 100 %
  in a 12-build check and 98 % in the 60-build run. The gap is set by a printed spacer.

## 3. Transmitter

With a bi-telecentric receiver the collimator only has to fill the 0.6 mm stop; its
aberrations become a brightness change, not an edge shift. The study traces four choices
against the 2a receiver (max |beam angle − receiver chief angle| over the field):

| Collimator | Mismatch | Source → object | Source slit X |
|---|---|---|---|
| 1 × PCX f150 (TLS-1) | 0.16 mrad | 219 mm | 3.3 mm |
| **2 × biconvex f200 (pair)** | 2.75 mrad | 178 mm | 2.7 mm |
| 1 × PCX f100 | 5.9 mrad | 167 mm | 3.3 mm |
| 1 × biconvex f100 | 8.1 mrad | 169 mm | 3.8 mm |

The biconvex pair keeps the TLS-1 fill ratio (σ = 3.6) with a 2.7 mm slit and is 40 mm
shorter. It is the €31 part of the optics.

## 4. Packaging (easier to make)

- **One printed body** (PETG, owner's printer, about 0.6 kg) replaces the 2040 extrusion,
  brackets and their shipping (€38). The body is a U: the beam crosses the part at Z = 0,
  and two 45° first-surface mirrors fold both arms toward the tailstock (+Z), so nothing
  reaches over or under the part. The receiver fold sits between L1 and the stop, where the
  beam is converging and about 48 mm wide at the fold (14 mm behind L1), so a 50 × 70 mm
  mirror is enough; its tilt is taken up when the stop is aligned to the actual focus.
  *CAD correction (`docs/cad/tls2.md`, issue #21):* at 14 mm behind L1 the ends of a 50 × 70
  mirror at 45° cut into the L1 rim, and at Y −100 into the collimator rim. The CAD folds at
  Y 148 (rx) and −116 (tx); the mirror's 50 mm side is radial (vertical) and its 70 mm side
  lies along the 45° line.
- Lens cells are printed into the body with a 0.3 mm fit and foam retaining rings; only
  two lens sizes (Ø75, Ø40) and one stencil foil.
- Thermal: a PETG body moves the datum by −4.3 µm/K on D (aluminium −5.5) and the scale by
  4.6 ppm/K (aluminium 1.4). The datum drift is the dominant error in both cases, which is
  why §5 matters more than the body material.

## 5. The chuck as a running datum

The owner wants to scan the Ø100 chuck as a reference. That also solves TLS-1's largest
error. A one-edge head measures `D = 2 (X_edge − X_c)`, and head temperature moves `X_c` by
about −5.5 µm/K on D. If the R50 chuck edge is in the field, then every scan can read the
chuck over one revolution and get `X_c = X_chuck − R_chuck`, with `R_chuck` calibrated
once. What is left (closed-form estimate, not simulated):

- chuck thermal growth: steel 11.5 ppm/K × 50 mm = 0.58 µm/K on radius, **1.15 µm/K on D**,
  against 5.5 µm/K uncompensated. With one TMP117 on the head body as a proxy for the chuck
  (±0.5 K), the residual is about 0.6 µm;
- scale drift between R50 and the part edge: below 1.4–4.6 ppm/K × 50 mm = 0.07–0.23 µm/K;
- chuck runout is averaged over the revolution (encoder angle), so only the mean radius enters.

So TLS-2 drops two of the three TMP117 and the lens heaters, and needs no 15-minute
re-zero on a datum pin. The end-to-end simulation of this has not been run yet (gap issue).

## 6. Calibration standards: €430 → €121

60 cheap-K9 builds of 2a, worst diameter error over −4 … 51 mm after calibration
(2 max|ε|, the calibration share of the 3 µm budget):

| Set | p50 | p95 | ≤ 1 µm | Cost |
|---|---|---|---|---|
| A: pins Ø5/10/16 + 50 mm block, DAkkS | 0.61 | 1.02 | 93 % | €430 (TLS-1) |
| **B: pin Ø10 + 50 mm block, standard certificate** | 0.69 | 1.14 | 87 % | **€121** |
| C: 3 gauge-marked G10 balls + 50 mm block | 0.67 | 0.98 | 95 % | balls not priced |
| E: same as B without certificates | 0.80 | 1.37 | 68 % | €95 |
| D: 3 G10 balls only, no long reference | 1.04 | 2.10 | 48 % | balls not priced |

![Calibration sets](../figures/optics/compact_mc_calibration.png)

- **B is recommended**: 0.1 µm worse than A at p95 for a quarter of the price. The datum pin
  Ø1 is included; the unseen test pins of TLS-1 (Ø0.5/2/3/8) are dropped from the build and
  can be borrowed or bought later.
- **Steel balls** work as well as pins *only if the lot's ball gauge is known*. ISO 3290-1
  sorts G10 balls into 1 µm gauge steps, and a lot may sit several µm from nominal
  (−5 … +5 µm gauges for G10; **unverified**, the standard is paywalled). A ball from a
  shop that does not state the gauge is a ±5 µm reference, which is useless here. A ball's
  silhouette is its diameter at any tilt, which is an advantage over pins. Balls still need a
  long reference (set D fails).

## 7. What this does not change

- Sensor, readout, LED, stencil and the Rust runtime are unchanged: same TCD1304, m ≈ −0.5,
  16.5 µm per object pixel. The single-frame repeatability (0.50 µm median, full well
  unknown) is unchanged and still marginal; m −0.485 makes it about 3 % worse.
- The €90 bare-sensor experiment in `README.md` is still the first thing to do.
- The depth sensitivity rises from 2.4 to 3.2 µm per mm of part Y position. With the
  Y-spread assumed in the MC (±0.05 mm) it is 0.16 µm.

## 8. Gaps (filed as issues)

- AliExpress prices for K9 PCX Ø75 f200 and Ø40 f100 are estimates: the pages cannot be read
  by the tools. The Ø40 listing found offers F80/F150/F200/F350 but not F100.
- CAD of the TLS-2 body: `docs/cad/tls2.md` (modelled and fit-checked, not printed).
- The end-to-end simulation (`sim/e2e`) and the chuck-datum scheme have not been re-run
  for TLS-2; `params/tls1.yaml` is unchanged until the owner adopts TLS-2.
- Surface ripple of commodity lenses is still unmeasured (as for TLS-1).

## References

- Edmund Optics #45-371, Ø75 EFL 200 N-BK7 PCX: CT 8.74 mm, ET 1.70 mm, EFL ±1 %, USD 86.50
  (product page read 2026-12-21).
- eBay item 173875481691: Ø75 f200 double convex optical glass, CT 8.5, ET 2.5,
  USD 10.26 + 6.99 shipping, import fees included (stored page 2026-11-15).
- eBay item 389269425000: K9 PCX Ø40, F80/F150/F200/F350, USD 28.43 each for 2.
- Thick-lens combination and principal planes: Hecht, *Optics*, 5th ed., §6.1–6.2
  (checked in `sim/optics/tests/test_compact.py`).
- ISO 3290-1:2014 rolling bearing balls (grade tolerances **unverified**).
