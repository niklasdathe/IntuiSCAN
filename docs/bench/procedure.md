# TLS-1 bench procedure: assembly, alignment, calibration, validation

Status: **procedure written from the design and the simulation; never executed.** Every
pass limit below comes from the owner's targets or from the simulation report
(`docs/sim/report.md`, predictions only). Record results on the test sheet
(`docs/bench/test-sheet.md`) and keep the raw-v1 captures of every step.

References used: ISO 841 axes; DIN 2269 gauge pins (class 1, ±1 µm, values
**unverified** against the standard text); EMVA 1288 photon-transfer method for the
sensor test (method only, **unverified** clause numbers); GUM (JCGM 100:2008) for the
uncertainty budget.

## 0. Conditions

- Room: no direct sun or draught, same room for at least 12 h before the session.
- Warm-up: LED and electronics on for **45 min** before any calibration or test
  (optoCONTROL 2700 uses 45 min for its figures; our own warm-up time is measured in T1).
- Record both lens temperatures (TMP117 on L1 and L2 cells) and the head (rail) temperature
  in every capture (`aux.csv` columns `temp_*`).
- Gauge pins: handle with gloves or tweezers, let them soak on the rail for 30 min.

## 1. Mechanical assembly (P1 bench, see `docs/cad/README.md`)

1. Print the parts in `cad/stl/` (PETG/ASA, settings in `docs/cad/printed-parts.md`),
   set M3/M4 heat-set inserts.
2. Mount the stations on the 2040 rail at the Y positions of the layout table in
   `docs/cad/README.md` (tls1.yaml 0.2.0): source −219.5, collimator −70, windows ±62,
   L1 +149.1, stop ≈ +298, L2 pair ≈ +373, sensor ≈ +449. Measure each Y with a steel rule
   from the object-plane mark; ±1 mm is enough before alignment.
3. Fit the stencil strips (snap-out strips S1–S6, `stencil/out/`): S2 source (3.2 × 2.7 mm),
   S3 stop (0.90 mm square = NA 0.003), S4 field mask (90 µm slot).

## 2. Optical alignment (order matters)

| Step | Adjust | Target | How to see it |
|---|---|---|---|
| A1 | LED + diffuser behind the source aperture, X/Z | aperture uniformly lit | look through the aperture with a diffuser card |
| A2 | Source Y (focus) | beam collimated | a card at Y = −62 and at Y = +62: beam size equal within 0.5 mm (±2 mrad) |
| A3 | Sensor without stop: line profile | flat profile, no clipping | `intuiscan info` + live plot |
| A4 | Stop X/Z | maximum, symmetric signal | move the stop in 0.05 mm steps; centre between the two half-power points |
| A5 | **Stop Y (telecentricity null)** | width independent of depth | put the 50 mm gauge block in the middle of the field, both edges in view, and move it ±2 mm in Y; adjust stop Y until its width grows by 0.7 ± 1.5 µm per mm away from the source (simulation, 30 builds: 0.7, standard deviation 0.7; 1 mm of stop travel changes it by about 5). The width does not depend on how straight the stage moves; a single edge does. This step is mandatory: without it only 34 % of cheap-lens builds pass the mapping budget (optics MC) |
| A6 | Sensor Y (focus) | narrowest ESF at the field centre and edges balanced | `replay` reports `width_px` per edge |
| A7 | Field-mask slot over the pixel row, sensor tilt | uniform signal along the row | flat capture, row profile |
| A8 | Lock all screws, re-check A5 and A6 | unchanged within 1 µm | |

## 3. Dark and flat correction

- Dark: LED off, 200 frames at the measurement exposure → `kind: dark` capture.
- Flat: LED on, nothing in the beam, 200 frames → `kind: flat` capture. **Mandatory**
  (simulation: PRNU bias 1.24 µm without, 0.11 µm with). Re-take after any cleaning, at
  every session start and after the window has been touched.
- First capture with a new sensor board: a flat of 200 frames without the field-mask foil
  and the housing. `record` must give no warning: it checks byte order, frame rate and the
  first lit pixel (issue #12).
- Exposure: set for 60–80 % of saturation in the flat (simulation: 0.11–1.1 ms of the 8 ms frame).

## 4. Sensor test (T2, photon transfer)

A new sensor board first passes its own test: [sensor-board.md](sensor-board.md). So do the other boards:
[carrier board](carrier-board.md), [lathe board](lathe-board.md), [temperature board](temp-board.md).

Nothing in the beam, LED current fixed, only the exposure changes. Flat captures of 40
frames at about 5, 10, 20, 30, 45, 60, 75, 85, 90, 95, 100, 110 and 130 % of saturation,
and a dark capture of 100 frames at the shortest and the longest exposure. **The series
must go past saturation**: the full well is read at the variance peak, and a series that
stops at 95 % only gives a lower bound.

```
intuiscan ptc flat_*/ --dark dark_short,dark_long --out ptc.json
```

This gives the conversion gain, read noise and full well (EMVA 1288 method,
`docs/formats/ptc-v1.md`). `plateau_e` is the full well of the mean pixel; in simulation
it comes out within 2 % (`docs/figures/sim/ptc.png`, `sim/e2e/study_ptc.py`). Then set `sensor.conversion_uV_per_e` in `params/tls2.yaml` to
`gain_dn_per_e` × 806 µV (the 12-bit step at 3.3 V). Pass: `plateau_e`
≥ 100 k e⁻ for the single-frame repeatability target with one edge (simulation: 0.50 µm
median at the estimated full well; 54 k–210 k e⁻ range). Below that, plan on averaging.

## 5. Calibration (fit once, then freeze)

Artifacts (BOM, calibration standards): DIN 2269 class 1 pins with certificate, e.g.
Ø1, 2, 3, 4.5, 6, 8, 10, 16, 20 mm, plus a 50 mm gauge block used edge-on (for the outer
field). Write their certificate values and uncertainties into `artifacts.json`
(`format: intuiscan-artifacts-v1`, see `docs/runtime/README.md`).

1. Place each pin in the V-block at the object plane (Y = 0), 3 positions along X where
   the pin allows; 200 frames each.
2. Datum: the Ø4.5 pin shows **both edges** (field starts at X ≈ −4.4); its centre gives the
   centerline X_c directly.
3. Run `intuiscan calibrate <captures...> --artifacts artifacts.json --out calib.json`.
   For the TLS-2e head add **swept pins** (issue #103): put Ø1, Ø3 and Ø10 and the 50 mm
   block one after another on a slide and push each slowly across the whole field, both
   edges in view, at least 400 frames spread evenly (below 1 mm/s; the position is not
   needed). Pass them with `--sweep sweep_1,sweep_3,sweep_10,sweep_50`. Do it with the
   window in place and **repeat it after every window or mirror change**. A warning about
   pitches the pins cannot see means a pin is missing.
4. Freeze `calib.json` (commit it with the date, temperatures and artifact list).
5. Thermal coefficient (T1): heat the room or the head by ≈ 2 K (enclosure + heater film),
   record the Ø4.5 datum pin continuously for 2 h. Fit the centre shift per kelvin
   (simulation predicts about −3.2 µm/K on X_c, −6.4 µm/K on a one-edge diameter). This
   coefficient is what takes the absolute error from 48 % pass to 100 % pass in the
   simulation; if it is not stable between two runs, re-zero on the datum pin every
   15 min instead.

## 6. Independent validation (never with calibration artifacts)

Use pins and parts **not** used in step 5, measured independently (micrometer with
0.5 µm reading on a granite stand, or a CMM / certified value):

| Test | Artifact | Pass |
|---|---|---|
| V1 unseen sizes | pins Ø2.5, 7, 12, 18 (one edge and two edges) | \|ΔD\| ≤ 3 µm |
| V2 static repeatability | Ø20 pin, 100 single frames, stationary | σ ≤ 0.5 µm (unaveraged); also report 5- and 25-frame averages with latency |
| V3 depth | Ø10 pin at Y = −1, −0.5, 0, +0.5, +1 mm (T5) | D changes by at most 5 µm at ±0.5 mm (simulation, 30 builds: median 3.0, 95 % within 4.7 µm). More means that the stop is off centre in X: repeat A4. The slope goes into the uncertainty statement, §7 |
| V4 stepped shaft | ground stepped master, 3 diameters, Z traverse at 1 mm/s, 600 r/min (T4) | each step \|ΔD\| ≤ 3 µm, shoulders flagged, shoulder Z within 0.2 mm |
| V5 narrow groove | 0.3 mm groove | groove floor read in at least one unflagged bin |
| V6 surfaces (T6) | same Ø: polished steel, matte steel, turned Ra 1.6, aluminium | report offsets; simulation predicts −2.9 µm matte and −8.7 µm turned against a micrometer (optical edge at the mean line) |
| V7 contamination (T7) | dust on the receiver window before and after the flat | reading change; the runtime does not flag a speck after the flat yet (issue) |
| V8 remount | take the pin stage off and on 5 times; take the receiver off and on once | V1 still passes after re-taking only the flat and the datum |

## 7. Uncertainty statement

For each reported diameter give the GUM budget: certificate of the reference pin,
calibration fit residual, repeatability (V2), depth (V3 × depth uncertainty), thermal
(coefficient × temperature uncertainty), surface offset (V6). Report k = 2.

## 8. On the lathe (later, see `docs/cad/README.md` P2)

**Distance to the spindle axis:** it has to be within ±0.1 mm of the distance at calibration
(about 1 µm on the worst diameter, simulation, `docs/sim/report.md` §4.2). Best is to calibrate in the
lathe. Otherwise read known pins near Ø16 and Ø75 in the spindle: if one reads too small and the other
too large, the distance is wrong, by about 1 mm for −5 and +8 µm.

Separate validation after mounting on the saddle: map X_c(z) with a ground rod between
centres (rod mapping, simulation 0.27 µm rms) because carriage straightness otherwise
adds up to 20 µm; repeat V1, V2 and V4 with the spindle running. Automatic machine
corrections stay **disabled** during prototype validation; readings with any flag set
are invalid.
