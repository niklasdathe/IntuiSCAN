# TLS-2: a reference ring on the spindle, read before every scan

Status 2026-12-21: kinematic simulation (`sim/e2e/study_chuck_datum.py`, results in
`sim/e2e/out/tls2_chuck_datum.json`) plus closed-form estimates. Nothing built.

Owner's concept: a reference surface sits directly on the spindle, behind the chuck where
chips and tools never touch it, so it never changes. The head scans it every time, its
profile is known for every encoder step, and every measurement is referred to it.

I read "behind the tracks" as behind the chuck, between the chuck and the headstock.

## 1. What the ring corrects

A one-edge head measures `D = 2 (X_edge − X_c)`. Reading the ring over one revolution gives
`X_c(θ) = X_ring(θ) − R_ring(θ)`, where `R_ring(θ)` is the table recorded once at
calibration (2400 encoder counts per revolution). That removes:

- head thermal drift (optics, sensor mount, bracket: −5.5 µm/K on D for TLS-2), because it
  is common to the ring edge and the part edge. Only the scale term between R_ring and the
  part edge stays (0.3 ppm/K);
- headstock warm-up shift of the axis (2–30 µm assumed), because ring and part turn on the
  same spindle;
- slow fold-mirror and mount drift (`strip-lenses.md` §3), which is common-mode;
- **per encoder step:** the synchronous radial error motion of the spindle and the ring's
  own runout, as one table. Subtracting `R_ring(θ)` angle by angle removes the repeatable
  1× and lobing runout from the part's roundness profile. (Model: 1 µm synchronous error
  assumed, `scenes.Machine`.) The mean diameter does not need this, because a 1× term
  averages to zero over a turn.

What it cannot correct:

- asynchronous (non-repeating) error motion. The ring and the part are in different Z
  slices, so they are never in the same frame (0.05 µm rms assumed);
- axis **tilt** while the machine warms up: the axis moves differently at the ring Z and the
  part Z;
- the ring's own thermal growth (steel 11.5 ppm/K: 1.0 µm/K on D for a Ø90 ring).

## 2. Simulated datum error

Same drift models and ranges as the chuck-edge study (`compact.md` §5): 300 runs, part Ø40
55 mm in front of the chuck edge, ring Ø90, one scan per minute for 2 h. Worst |D error|:

| Datum | after 4 h warm-up, p50 / p95 | from a cold start, p50 / p95 |
|---|---|---|
| datum pin every 15 min (TLS-1) | 2.3 / 4.2 µm | 12.1 / 21.1 µm |
| chuck edge before every scan | 0.49 / 1.35 µm | 7.2 / 12.5 µm |
| **reference ring 60 mm behind the chuck edge** | **0.49 / 1.35 µm** | 9.8 / 20.6 µm |

![Ring distance](../figures/sim/tls2_reference_ring.png)

- **Once the machine is warm, the ring is as good as the chuck edge** (1.35 µm p95, within
  the 3 µm budget together with the 1.2 µm calibration share). Its distance behind the
  chuck does not matter then, because the tilt is no longer changing.
- **During warm-up, distance costs accuracy.** The axis tilts as the headstock warms (the
  assumed range is up to half the rise per 150 mm), and a ring 60 mm behind the chuck sees
  a different shift than a part 55 mm in front. After 1 h of spindle running the p95 is
  2.0 µm with the ring at the chuck, 3.0 µm at 60 mm and 4.1 µm at 120 mm. **So mount the
  ring as close to the chuck as the body clearance allows, and warm the spindle up first.**
  The tilt range is a guess and should be measured on the bench with a rod.
- Why use the ring rather than the chuck OD: the ring is a clean, finished surface that
  jaws, chips and coolant never touch. It stays on the spindle when the chuck is changed, so
  a chuck swap needs no new calibration. It also gives a θ table that the rough chuck body
  with its jaw slots cannot give.

## 3. Ring design rules

| Item | Value | Why |
|---|---|---|
| Diameter | Ø80–96 (radius 40–48) | inside the field top (53.75) with margin for runout; smaller than the Ø100 chuck so the head can pass |
| Width in Z | ≥ 8 mm | 0.2 mm slice plus ±2 mm Z positioning plus chamfers |
| Material | steel (C45 / 1.4305) or Invar 36 | steel grows 1.0 µm/K on D at Ø90; Invar (1.2 ppm/K) 0.1 µm/K (price not checked) |
| Make | turn the OD **in place** on the spindle after mounting, finish-turn Ra ≤ 0.8, light chamfers | concentric to the real axis by construction; the finish bias is constant and enters the one-off calibration |
| Mount | clamped on the spindle nose or the chuck back plate, not on the chuck | survives chuck changes; "never changes" |
| Protection | a sheet-metal or printed cover with a slot that the beam passes through | chips, coolant, fingerprints change the edge |
| Calibration | `R_ring(θ)` recorded once with the certified Ø10 pin between centres (`compact.md` §6) | the ring's absolute size need not be known in advance |

Head reach: the beam plane must reach the ring Z. The window frames straddle the chuck at
Y = ±62 mm, so they clear a Ø100 chuck (R50) with 12 mm to spare, but not open jaws that
stick out or a Ø125 chuck. The carriage must also travel far enough toward the headstock;
that depends on the lathe (issue #25 bed size, #26 chuck clash). If it cannot, the next
best place is a ring on the front flange of the chuck back plate, just behind the jaws.

## 4. Scan sequence

1. Move the head to the ring Z and read it for one revolution (125 frames at 60 r/min, about 1 s).
2. `X_c(θ) = X_ring(θ) − R_ring(θ)`; check the mean against the last reading. A jump above
   2 µm flags a dirty ring or a bumped head.
3. Scan the part; every frame at encoder angle θ uses `X_c(θ)`.
4. At the end, read the ring again. Use the mean of the two readings, and flag the scan if
   they differ by more than 1 µm (drift during the scan).

## 5. Gaps

- The axis tilt and spindle-nose warm-up ranges are assumptions; the bench test should
  measure them with a rod and a thermometer at the spindle nose.
- No CAD of the ring and its cover yet (body thread).
- The θ-table subtraction is not yet in the Rust runtime (`crates/`).
