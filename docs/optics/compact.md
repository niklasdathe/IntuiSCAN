# TLS-2: a smaller, cheaper head that still scans the full Ø100 chuck

Status 2026-12-21 (v2: L2 = 2 × Ø40 f80, chuck datum simulated; **adopted as the build design in the 29 mm shorter layout 2e of [short-path.md](short-path.md), numbers in `params/tls2.yaml`**): **design study, simulated only.** Every performance number below is a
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
| Receiver L2 | 2 × Ø50 f150 (EFL 75) | **2 × Ø40 f80 K9 PCX, 30 mm gap (EFL 49)** |
| Collimator | 1 × Ø75 f150 (Edmund) | **2 × Ø75 f200 glass biconvex (eBay, €15.65 each)** |
| Magnification on axis | −0.501 | −0.476 |
| Object → sensor | 444 mm | **303 mm** |
| Source → sensor, unfolded | 663 mm | **481 mm** |
| Folded head, top view | 378 × 355 mm | **322 × 255 mm** (−39 % footprint) |
| Traced field (nominal) | −4.25 … 51.25 mm | **−6.75 … 53.75 mm** |
| Builds whose field covers −4 … 51 (60 cheap-K9 builds) | 60 % | **100 %** |
| Distortion at the field edge | 4.3 % | **1.1 %** |
| Max defocus over the field | 0.22 waves | **0.05 waves** |
| Max object-space chief angle (depth sensitivity) | 2.4 mrad | 3.4 mrad |
| Calibrated diameter error, worst over field, p50 / p95 (set A) | 0.61 / 1.06 µm | 0.61 / 0.99 µm |
| Same, with the cheap calibration set B | – | 0.71 / 1.19 µm |
| Head temperature → datum on D | −5.6 µm/K | −5.5 µm/K (Al), −4.2 µm/K (PETG body) |
| Datum drift over 2 h after warm-up, p95 | 4.2 µm (pin every 15 min) | **1.3 µm (chuck read before every scan)** |
| Bench build, delivered DE incl. VAT | €1,085 | **€471** (€196 of it uncertain) |
| Lathe build | €1,354 | **€529** (no Z glass scale, see §6) |

The shorter design is *better* optically, not just smaller: a pair of weak lenses has much
less field curvature and pupil aberration than one strong singlet, so distortion drops from
4.3 % to 1.1 % and the field grows by 3.5 mm. That also fixes TLS-1's known shortfall above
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
| 2a: 2 × PCX Ø75 f200, gap 8; L2 2 × Ø40 f100 | −6.5 … 53.5 | 0.29 % | 0.08 λ | 3.2 mrad | 308 |
| **2d: 2a with L2 = 2 × Ø40 f80, gap 30** | −6.75 … 53.75 | 1.1 % | 0.05 λ | 3.4 mrad | 303 |
| 2b: 2 × biconvex Ø75 f200, gap 8 | −6.0 … 53.0 | 0.33 % | 0.09 λ | 6.0 mrad | 311 |
| 2c: 2 × PCX Ø75 f250 (EFL 125) | −5.75 … 52.75 | 0.13 % | 0.06 λ | 1.4 mrad | 378 |

- **2d is chosen** (v2, issue #23): the only Ø40 K9 PCX listing found offers F80/F150/F200/F350
  but no F100, so L2 is two F80 lenses with a 30 mm printed spacer. That gap also trims the
  magnification: 26 mm gives m −0.46, 34 mm m −0.49, so a build with off-spec focal lengths
  is corrected with a different spacer instead of a different lens. Set-B calibration error
  is the same as 2a (p95 1.10 vs 1.14 µm in 12-build checks).
- 2c is optically best but 70 mm longer. 2b uses the cheapest lenses found
  (biconvex magnifier glass, €15.65 delivered) but doubles the chief angle; in a 12-build
  check its calibrated error was p95 1.4 µm against 1.1 µm for 2a. It stays the fallback if
  K9 PCX Ø75 lenses turn out to be expensive.
- The **8 mm air gap** in the L1 pair lifts the pair EFL from 101 to 103 mm (m −0.485).
  With a 1 mm gap only 92 % of ±5 % focal-length builds covered −4 … 51; with 8 mm, 100 %
  in a 12-build check and 98 % in the 60-build run. The gap is set by a printed spacer.

## 3. Transmitter

With a bi-telecentric receiver the collimator only has to fill the 0.6 mm stop; its
aberrations become a brightness change, not an edge shift. The study traces four choices
against the 2d receiver. *Mismatch* is the largest difference between the beam and the
receiver's chief ray over the field, *slit needed* the shortest slit that lights the whole
stop at every X of −4 … 51 mm:

| Collimator | Mismatch | Source → object | Slit needed, X × Z |
|---|---|---|---|
| 1 × PCX f150 (TLS-1) | 4.2 mrad | 220 mm | 1.97 × 0.86 mm |
| **2 × biconvex f200 (pair)** | 6.9 mrad | 179 mm | 1.96 × 0.59 mm |
| 1 × PCX f100 | 13.4 mrad | 168 mm | 2.21 × 0.57 mm |
| 1 × biconvex f100 | 13.9 mrad | 170 mm | 2.79 × 0.58 mm |

The biconvex pair is 40 mm shorter than TLS-1's lens. It is the €31 part of the optics.

*Correction 2026-12-22 (issue #129):* this table said 2.75 mrad for the pair. The study had
the sign of the receiver's chief angle wrong. The collimator sits mirrored to the receiver, so the
two angles add up instead of cancelling.

**Slit of the adopted 2e: 3.10 × 1.60 mm** (radial × along the spindle, issues #129, #149).
Behind the 2e receiver the pair misses by 7.4 mrad and needs 2.15 × 0.67 mm. The rest is
0.45 mm on every side for a slit that is off centre: ±0.45 mm is what a fold mirror 2.2 mrad
(0.13°) off gives. The slits before had almost no margin in X (0.03 mm for 2.43 mm in the
parameters, 0.12 mm for 2.61 mm in the CAD) and far more than needed along the spindle,
which only blurred shoulders: at radius 50 the penumbra drops from 0.83 to 0.56 mm.

![Light on the stop](../figures/optics/source_slit.png)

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
- Thermal: a PETG body moves the datum by −4.2 µm/K on D (aluminium −5.5) and the scale by
  2.8 ppm/K (aluminium 0.3). The datum drift is the dominant error in both cases, which is
  why §5 matters more than the body material.

## 5. The chuck as a running datum

The owner wants to scan the Ø100 chuck as a reference. That also solves TLS-1's largest
error. A one-edge head measures `D = 2 (X_edge − X_c)`, and head temperature moves the
reading by about −5.5 µm/K on D. With the R50 chuck edge in the field, every scan can first
read the chuck over one revolution and set `X_c = mean(X_chuck) − R_chuck`, with `R_chuck`
calibrated once. Because chuck and part sit on the same spindle, the headstock warm-up
shift cancels too; the head's own drift cancels except for its small scale term.

`sim/e2e/study_chuck_datum.py` (issue #22) runs this on the drift models of
`study_datum.py`: head drift ±0.2–3 K/h, headstock rise 2–30 µm, axis tilt up to half the
rise per 150 mm (assumed), chuck warm-up 1–6 K (assumed), straightness-map residual 0.3 µm
(assumed), 300 runs, part Ø40 measured 55 mm in front of the chuck, one scan per minute
for 2 h. Worst |D error| from the datum alone:

| Strategy | after a 4 h warm-up, p50 / p95 | from a cold start, p50 / p95 |
|---|---|---|
| X_c frozen at calibration | 19.4 / 35.7 µm | 31.0 / 72.8 µm |
| re-zero on a datum pin every 15 min (TLS-1) | 2.3 / 4.2 µm | 12.1 / 21.1 µm |
| **chuck datum before every scan** | **0.49 / 1.35 µm** | 7.2 / 12.5 µm |
| chuck datum + chuck IR temperature | 0.70 / 1.54 µm | 3.0 / 8.1 µm |

![Datum strategies](../figures/sim/tls2_chuck_datum.png)

- After warm-up the chuck datum meets the budget (1.35 µm datum + 1.2 µm calibration at
  p95, against 3 µm) and needs no datum pin, no lens heaters and only one TMP117.
- **From a cold start it does not.** What remains is the axis tilt between the chuck and the
  part Z and the chuck's own growth (steel, 1.15 µm/K on D). So measure after the spindle
  has run about 1 h (3 time constants of the assumed 30 min), or map X_c along Z with the
  rotating rod of `study_datum.py` part B. The tilt and chuck warm-up ranges are guesses;
  the bench test should measure both.
- An IR thermometer on the chuck helps only from cold; after warm-up its reading noise
  (0.1 K assumed) costs more than the growth it removes.
- Limits: kinematic model, no image rendering; the per-scan chuck reading is taken as
  0.02 µm noise (125 frames × 0.2 µm edge noise from the MC).
- A dedicated reference ring on the spindle, behind the chuck, works as well as the chuck
  edge after warm-up and gets worse the further it sits from the part when cold:
  `docs/optics/reference-ring.md`.

## 6. Calibration standards: €430 → €119

60 cheap-K9 builds of 2d, worst diameter error over −4 … 51 mm after calibration
(2 max|ε|, the calibration share of the 3 µm budget):

| Set | p50 | p95 | ≤ 1 µm | Cost |
|---|---|---|---|---|
| A: pins Ø5/10/16 + 50 mm block, DAkkS | 0.61 | 0.99 | 95 % | €430 (TLS-1) |
| **B: pin Ø10 + 50 mm block, standard certificate** | 0.71 | 1.19 | 90 % | **€119** |
| C: 3 gauge-marked G10 balls + 50 mm block | 0.67 | 1.03 | 93 % | balls not priced |
| E: same as B without certificates | 0.80 | 1.37 | 73 % | €95 |
| D: 3 G10 balls only, no long reference | 1.05 | 2.11 | 48 % | balls not priced |

![Calibration sets](../figures/optics/compact_mc_calibration.png)

- **B is recommended**: 0.2 µm worse than A at p95 for a quarter of the price. The datum pin
  Ø1 is included; the unseen test pins of TLS-1 (Ø0.5/2/3/8) are dropped from the build and
  can be borrowed or bought later.
- **Steel balls** work as well as pins *only if the lot's ball gauge is known*. ISO 3290-1
  sorts G10 balls into 1 µm gauge steps, and a lot may sit several µm from nominal
  (−5 … +5 µm gauges for G10; **unverified**, the standard is paywalled). A ball from a
  shop that does not state the gauge is a ±5 µm reference, which is useless here. A ball's
  silhouette is its diameter at any tilt, which is an advantage over pins. Balls still need a
  long reference (set D fails).
- The cheapest balls found are "Grade 10" chrome steel balls at €3.55 each delivered (eBay
  146621693212, Ø1–20 mm, read 2026-12-21). The grade is the seller's claim and no gauge is
  stated, so they count as uncertified: useful as unseen test parts, not as set C.

## 7. What this does not change

- Sensor, readout, LED, stencil and the Rust runtime are unchanged: same TCD1304, m ≈ −0.5,
  16.8 µm per object pixel. The single-frame repeatability (0.50 µm median, full well
  unknown) is unchanged and still marginal; m −0.485 makes it about 3 % worse.
- The €90 bare-sensor experiment in `README.md` is still the first thing to do.
- The depth sensitivity rises from 2.4 to 3.4 µm per mm of part Y position. With the
  Y-spread assumed in the MC (±0.05 mm) it is 0.17 µm.

## 8. Gaps (filed as issues)

- The K9 PCX Ø75 f200 price is an estimate: AliExpress pages cannot be read by the tools and
  no eBay listing was found (#23). L2 now uses a listed part.
- CAD of the TLS-2 body: `docs/cad/tls2.md` (modelled and fit-checked, not printed).
- The rendered end-to-end simulation (`sim/e2e/run_all`) still uses the TLS-1 receiver;
  only the kinematic chuck-datum study is TLS-2. `params/tls1.yaml` is unchanged until the
  owner adopts TLS-2.
- Surface ripple of commodity lenses is still unmeasured (as for TLS-1).

## References

- Edmund Optics #45-371, Ø75 EFL 200 N-BK7 PCX: CT 8.74 mm, ET 1.70 mm, EFL ±1 %, USD 86.50
  (product page read 2026-12-21).
- eBay item 173875481691: Ø75 f200 double convex optical glass, CT 8.5, ET 2.5,
  USD 10.26 + 6.99 shipping, import fees included (stored page 2026-11-15).
- eBay item 389269425000: K9 PCX Ø40, F80/F150/F200/F350, USD 28.43 each for 2, free
  shipping (page read 2026-12-21).
- Thick-lens combination and principal planes: Hecht, *Optics*, 5th ed., §6.1–6.2
  (checked in `sim/optics/tests/test_compact.py`).
- ISO 3290-1:2014 rolling bearing balls (grade tolerances **unverified**).
