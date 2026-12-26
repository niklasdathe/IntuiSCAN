# TLS-2: a reference ring on the spindle, read before every scan

Status 2026-12-21: kinematic simulation (`sim/e2e/study_chuck_datum.py`, results in
`sim/e2e/out/tls2_chuck_datum.json`) plus closed-form estimates. Nothing built.
The scan sequence of §4 is in the runtime since 2026-12-22 (issue #143):
`docs/formats/reference-v1.md`.

**On the Intui lathe (2026-12-24, issues #150, #144).** The lathe is designed now, and it settles
which reference is used. The spindle flange itself is the ring: one piece with the shaft, Ø96, Z −12 … −4 counted from
the back of the chuck, read with the beam at Z −8 (IntuiLATHE `mechanics/params/spindle.yaml`, no overlap in its
collision check). So:

- **The flange is read before every scan** (`replay --ref --flange`). It lies behind the chuck, whose rim stands
  2 mm further out, and it keeps its table when the chuck is changed. Coolant can still run onto it, so the checks for dirt stay
  (2 µm jump or runout, 1 in 10 frames off the curve). Spinning the chuck up before the reading should throw drops off; not tried.
- **The chuck band is optional**, for a check of the seating and of the warm-up. It cannot be covered.
- It costs little: worst |D error| p95 1.30 µm with the flange against 1.24 µm with the band after 4 h of warm-up, 3.0 against
  2.3 µm after 1 h (`run_two(300, dz_flange=57)`, prediction). So the machine should be warm, as before.
- **The separate 22 mm reference plate of §3b is not built.** There is no extra joint, overhang or runout to check.
- The three M8 studs of the chuck bulge the ring by 2.4 µm beside each hole (IntuiLATHE issue 114, calculated). The table
  is made with the nuts tight and holds that; nuts tightened 30 % differently change it by 0.7 µm.

§1 to §3b below are the way there, for a chuck and spindle that have no such flange.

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

Head reach (checked in CAD, issue #53): a ring behind the chuck cannot be reached. At the
beam plane it needs (Z −88), both TLS-2 module window ends hit the Ø125 spindle housing
(about 1020 mm³ overlap per tray). The head reaches Z −80 … −14, which is over the chuck body.

**Placement chosen: a reference band turned on the chuck body's own rim, centred at
Z −20 (band Z −24 … −16), radius about 49.8 after turning in place.** It is the closest
surface to the part that the head can reach, so it is also the best one thermally: in the
sweep above, 0–10 mm from the chuck edge gives p95 1.1 µm after warm-up and 11–13 µm from
cold, the lowest row. The radius stays inside the field (top 52.75 mm in TLS-2e).

What changes against the rules in the table:

| Item | Ring behind the chuck (not reachable) | **Band on the chuck rim (chosen)** |
|---|---|---|
| Diameter | Ø80–96 | **Ø99.6 (chuck OD skimmed 0.2 mm in place)** |
| Mount | spindle nose / back plate | **the chuck body itself** |
| Chuck change | table survives | **record `R_ring(θ)` again after every chuck change (one revolution, 1 s, plus the Ø10 pin check)** |
| Cover | slotted cover | **none possible on a rotating chuck: wipe before reading, flag jumps > 2 µm** |

If the chuck front is not at Z −14 on the real lathe, keep the band within 10 mm of the
chuck's front face and inside the head's reach.

## 3b. Two references: chuck band plus spindle flange (owner, 2026-12-21)

The owner's refinement: a second reference behind the chuck, on the spindle flange, that
never changes, and the chuck band in front of it. Reading both and comparing their
runout tables gives three uses. The simulation (`run_two` in
`sim/e2e/study_chuck_datum.py`, part D40, flange 50 mm behind the band, the flange
warming by an assumed 50–100 % of the chuck rise) gives these p95 values for the worst
|D error| over 2 h. They are predictions:

| X_c taken from | after 4 h warm-up | after 1 h | from cold |
|---|---|---|---|
| **chuck band only** | **1.21 µm** | **2.12 µm** | 11.8 µm |
| flange reference only | 1.28 µm | 2.89 µm | 18.6 µm |
| two-point fit (band + flange, tilt removed) | 2.80 µm | 3.13 µm | **9.1 µm** |

![Two references](../figures/sim/tls2_two_references.png)

What the second reference is good for:

1. **A master that survives chuck changes.** After a chuck change, read both for one
   revolution each. The flange gives `X_c(θ)`, so the new band table is
   `R_band(θ) = X_band(θ) − X_c(θ)`, with no gauge pin needed. The pin is needed only once,
   to calibrate the flange.
2. **Checking chuck seating.** The difference of the two runout tables is the chuck's
   eccentricity and wobble on the spindle. A change of more than 2 µm after re-mounting
   means the chuck was not seated or there is a chip on the register.
3. **A warm-up indicator.** The difference of the two mean readings follows the axis tilt.
   Scanning can start once it changes by less than 0.5 µm per 10 min (threshold assumed).

What it is not good for: correcting every scan with a two-point fit. Extrapolating
from the two readings to the part removes the tilt but adds the difference of the two
growths and straightness residuals. Once the machine is warm this costs more than it
removes (2.8 µm against 1.2 µm). From cold it helps (9.1 µm against 11.8 µm) but still
misses the 3 µm budget. So the band is used for each scan, and the flange is used for
calibration and checks.

**Reach.** The flange directly behind the chuck is not reachable (issue #53: at Z −88 the
module windows hit the Ø125 housing). A **reference plate** between the spindle flange and
the chuck makes it reachable. The CAD check of the TLS-2e head found that the housing box
ends at Z −80.3 and does not move with the chuck. The head clears it by 4.15 mm with the beam
plane at Z −62, by 0.15 mm at −66, and collides from −70. So:

- plate about 22 mm thick, from the flange at Z −80.3 to a front face at **Z −58**;
- **reference land Z −66 … −58** (8 mm wide) on the plate OD, about Ø96 (radius 48, inside the
  field), turned in place; beam plane at **Z −62**, 4 mm clear of the housing;
- the chuck moves 22 mm toward the tailstock, so the chuck band moves from Z −20 to **Z −8**, 5 mm behind the front edge of the
  body of the owner's chuck (Paulimot 4031, 55 mm deep, front at Z −3). It was Z +2 with an assumed depth of 66 mm, and
  that is in front of the real body (issue #208).

This costs 22 mm of Z travel and adds one more joint to the chuck stack. The plate must be
as stiff as a back plate (unverified, to check in CAD).

## 4. Scan sequence

0. After a chuck change: read the flange plate and the band, rebuild `R_band(θ)` from the
   flange (3b.1), and check the seating (3b.2).
1. Move the head to the ring Z and read it for one revolution (125 frames at 60 r/min, about 1 s).
2. `X_c(θ) = X_ring(θ) − R_ring(θ)`; check the mean against the last reading. A jump above
   2 µm flags a dirty ring or a bumped head.
3. Scan the part; every frame at encoder angle θ uses `X_c(θ)`.
4. At the end, read the ring again. Use the mean of the two readings, and flag the scan if
   they differ by more than 1 µm (drift during the scan).

`intuiscan reference` and `replay --ref --band --band-after` do these steps. A rendered run
of two hours with a head that warms by 3 K, a rising headstock and one chuck change
(`sim/e2e/study_reference.py`, real runtime, axis tilt and chuck growth left out) keeps
a Ø40 rod within 0.31 … 0.65 µm; with the centerline frozen at the calibration the error grows to
15.4 µm. Prediction.

![Chuck band in the runtime](../figures/sim/reference_band_tls2.png)

## 5. Gaps

- The axis tilt and spindle-nose warm-up ranges are assumptions; the bench test should
  measure them with a rod and a thermometer at the spindle nose.
- The band is on the chuck, so chips and coolant can reach it; the 2 µm jump check is the
  only guard (a cover is impossible on a rotating chuck). On the Intui lathe the flange behind the chuck is read instead
  (see the top); how clean it stays has to be tried.
- `R_flange(θ)` is recorded against a mean axis position, so it also holds the error motion
  that the spindle repeats every turn. What the runtime removes from the part angle by angle is
  the *change* since the table was made, not the repeatable error motion itself, as §1 says. Separating
  the two needs a reversal test. The mean diameter is not affected.
