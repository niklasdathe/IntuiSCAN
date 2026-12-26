# IntuiSCAN runtime (Rust)

Pure-Rust acquisition, edge estimator, calibration and profile builder. Python is used
only for simulation and analysis. All numbers below are labelled **prediction**
(computed from a model), **synthetic-test result** (closed-form synthetic data, not a
measurement) or **assumption**. Nothing here has been measured on hardware.

## Architecture

```
crates/
  intuiscan-core   no I/O, no threads, no clocks (builds for wasm32-unknown-unknown)
    raw         raw-v1 model (docs/formats/raw-v1.md)
    preprocess  optical-black clamp, dark/flat correction, photon-transfer noise model
    edge        coarse localisation, 50 % threshold, erf-ESF fit, template fit, two-edge model
    calib       u_px -> X map + centerline, certified artifacts, calib-v1.json
    profile     Z bins, theta aggregation, runout harmonic, shoulders -> profile-v1.json
    extend      one profile of a part longer than the reach, from both places of the scanner
    join        one profile from two scans of a part turned around in between
    reference   chuck band and spindle flange: R(theta) tables, axis X_c(theta), checks
    harmonic    x(theta) = c + R + e cos(theta - phi) fit
    edges_io    edges-v1.csv
    pipeline    capture -> edges glue
    math        erf, Cholesky/least squares, Levenberg-Marquardt, SplitMix64 (test PRNG)
  intuiscan-wire   scan-stream-v1 and the sensor timing, shared with the firmware (no_std)
  intuiscan-acq    LineSource, the scanner's controller, Rossel protocol, replay source, raw-v1 directory read/write
  intuiscan-cli    binary `intuiscan`
```

`intuiscan replay` reads only `meta.json`, `frames.u16` and `aux.csv`. The simulation's
`truth.json` is never opened (test `truth_json_is_never_read`).

## Equations

Signal (preprocess): `L_i = s (y_i - mean_OB(y))`, `t_i = (L_i - D_i)/(F_i - D_i)` with
D the mean dark frame and F the mean flat (two-point correction, EMVA 1288 R4.0).
Noise: `var(L) = read_var + K L` (photon transfer, EMVA 1288 R4.0 eq. 15).

Edge-spread model (edge): `m(u) = c + a s [G((u+1/2-u0)/s) - G((u-1/2-u0)/s)]`,
`G(x) = x Phi(x) + phi(x)`: Gaussian line spread integrated over a 1 px box. Fitted by
Levenberg-Marquardt, weighted by the noise model; `sigma(u0) = sqrt[(J^T W J)^-1]_00`
(Kay vol. 1 sec. 3.9). `thr`: linear interpolation of the 50 % level. `tpl`: same fit
with a measured ESF template built at calibration. Opposite-polarity edges closer than
4 ESF widths (thin wires) are fitted jointly with shared `s`.

Calibration (calib): `X = x_h(u) - X_c - s b`, `x_h(u) = sum_{k=1..d} a_k ((u-u_ref)/u_half)^k`,
`s` = edge side (top/bottom), `b` = side bias (estimated only when both edges are seen),
`X_c` = centerline. Observations come from certified pins (`X = X0 +- D/2`); the theta-mean
of u over full revolutions cancels the pin's own runout; weights use
`u(D)^2 + (dX/du sigma_u)^2`. The degree `d <= 9` is the smallest with leave-one-capture-out
CV RMS within 5 % (+0.01 um) of the minimum. The frozen `calib-v1.json` holds the
coefficients, covariance, the artifact table (ids, sizes, uncertainties), the template,
the noise model, temperatures and warnings; `calibrate` never changes after freezing.

Profile (profile): per frame the top edge (largest X); if a second edge lies at X < 0
the datum-free radius `(X_top - X_bot)/2` is used (cancels centerline error), otherwise
the centerline datum. Per Z bin: `X_top(theta) = c + e cos(theta - phi)` by linear least
squares (needs <= 90 deg gap); `r_mean = c`, `runout = 2e` (ISO 1101 total runout of a
pure eccentricity). A bin whose mean differs from its neighbour by more than
`--shoulder-um` (default 20) is flagged TRANSITION and listed in `shoulders`.

## CLI

```
intuiscan info <capture-dir>
intuiscan record --port PORT --out DIR --frames N --exposure-us US [--rate HZ]
                 --z-um-per-count K --theta-counts-per-rev N [--input gain|unity]
                 [--z-counts-per-turn N]
                 [--kind measure|dark|flat] [--artifact ID]
intuiscan linktest --port PORT [--seconds S]
intuiscan bootloader --port PORT
intuiscan record --ccd PORT --out DIR --frames N --exposure-us US [--rate HZ]
                 [--aux PORT --z-um-per-count K --theta-counts-per-rev N]
                 [--kind measure|dark|flat] [--artifact ID] [--byte-order le|be]
intuiscan replay <capture-dir> --out edges.csv [--calib calib.json] [--method fit|thr|tpl]
                 [--dark DIR] [--flat DIR] [--max-edges N]
                 [--rezero DIR [--rezero-center MM]]
                 [--ref ref.json --flange DIR [--flange-after DIR] [--ref-out ref.json]]
                 [--ref ref.json --band DIR [--band-after DIR] [--ref-out ref.json]]
intuiscan reference flange <dir> [--pin DIR] --calib calib.json --out ref.json
intuiscan reference band|check <dir> --flange DIR --ref ref.json --calib calib.json
                 [--out ref.json] [--minutes MIN]
intuiscan calibrate <capture-dir>... --artifacts artifacts.json --out calib.json
                 [--dark DIR] [--flat DIR] [--created ISO8601] [--max-edges N]
                 [--thermal DIR,DIR[,...]] [--sweep DIR[,DIR...]]
intuiscan profile <edges.csv> --out profile.json [--calib calib.json] [--method ...]
                 [--dz MM] [--min-n N] [--shoulder-um UM]
                 [--guideway UM/MM [--datum-z MM]] [--surface-ra UM]
                 [--z-scale UM/MM] [--part-temp K]
intuiscan ptc <flat-dir>... --dark DIR[,DIR...] --out ptc.json
intuiscan roundness <capture-dir>... --turned DEG,DEG[,...] --calib calib.json --out roundness.json
```

* `roundness`: roundness of a part without the spindle's error motion, from one section read with the
  part turned in the chuck ([roundness-v1](../formats/roundness-v1.md)).
* `ptc`: conversion gain, read noise and full well of the sensor by photon transfer from
  flats at several exposures (`docs/formats/ptc-v1.md`, bench procedure §4).
* `record --port` (**untested on hardware**, Unix only) records from the scanner's own controller, pixels, angle, Z, LED
  current and temperature in one stream (`docs/formats/scan-stream-v1.md`, `docs/electronics/firmware.md`). It warns about lost
  frames, lost encoder counts, a weak LED and a low supply. `linktest` measures the USB rate with the bare module.
* `record --ccd` (**untested on hardware**, Unix only) starts the line sensor board (Rossel
  protocol) and merges the θ/Z lines of the sync board by frame number
  (`docs/formats/aux-stream-v1.md`). A frame whose line was lost is kept with flag bit 3
  and gets no Z and no θ; `profile` leaves it out and says how many. It warns when pixel
  values exceed 12 bits (and says if the other `--byte-order` would fit), when frames
  arrive at another rate than commanded (2 %, 50 frames or more), and, with `--kind flat`,
  when the light does not begin at pixel 32 (`link`, issue #12).
* Dark/flat captures are found through `meta.json` (`dark_capture`, `flat_capture`,
  relative to the capture directory) or `--dark/--flat`. Without them the run still works
  and prints a warning (OB clamp only, per-frame bright-level normalisation).
* `replay` without `--calib` writes `u_px` and NaN `x_mm`.
* Head temperature (issue #7): `calibrate --thermal A,B[,...]` takes captures of one datum
  pin with both edges in view at two or more head temperatures (span >= 1 K, e.g. the
  T1 2-K step) and stores `thermal` in calib-v1: `k` = slope of the two-edge mid-point
  X over `temp_head_C`, per method, and `T_ref` = mean head temperature of the map.
  `replay` then subtracts `k (T_head - T_ref)` from every X. `replay --rezero DIR
  [--rezero-center MM]` instead (or as well) measures the datum pin's mid-point now
  and subtracts its offset from the centre (default 0: pin on the spindle axis).
* Light (issue #152): each frame is referred to its own open beam before the edge search, so
  a fading LED or a dirty window costs noise, not edges, down to 10 % of the flat. `replay`
  warns about frames without an open beam, and when the light is more than 15 % off the
  calibration's (`signal_counts` in calib-v1; the flat's for older files). Both limits are assumed.
* Chuck band (issue #143): `replay --ref --band` takes the axis from the reference band on
  the chuck rim, read for one turn before (and with `--band-after` also after) the scan:
  `X_c(theta) = X_band(theta) - R_band(theta)`. `reference` records the tables, checks how
  the chuck sits and whether the machine is warm: `docs/formats/reference-v1.md`. Rendered
  two-hour warm-up run: D error 0.65 um instead of 15.4 um (`docs/sim/report.md` §8.1).
* Spindle flange (issue #150): `replay --ref --flange` does the same with the ring behind the chuck,
  `X_c(theta) = X_flange(theta) - R_flange(theta)`. It needs no band table and no new table after a chuck
  change. This is the usual way on the Intui lathe; the band is there to check seating and warm-up.
* Swept pins (issue #103): `calibrate --sweep DIR[,DIR...]` takes captures of certified pins
  that are moved across the field, both edges in view, to positions nobody has to know, and
  fits a map with one knot per millimetre instead of a polynomial (`sweep`, key `field` in
  calib-v1). It follows wavy window or mirror glass. The ordinary captures of pins on the
  spindle axis are still needed: they fix the centerline. A pin cannot see an error whose
  period divides its diameter; the set is checked and a gap is warned about.
* `--max-edges N` (default 2): more edges in one frame set bit 4. Add one per edge of a
  reference blade fixed in the field.
* The flat is analysed once (`preprocess::Corrector::new`): pixels dark in the flat
  (< 50 % of its smooth envelope) are dead pixels (runs < 3 px, t interpolated) or an
  opaque object fixed in the field such as a reference blade (runs >= 3 px; it and 8 px
  around it are scaled by the envelope, so its edge is a normal edge). Contamination
  (bit 6) is a 5-px mean flat residual beyond 5 robust sigma (1.4826 MAD, Hampel
  identifier), at least 0.5 %, so the test follows the actual PRNU.
* Every frame is also checked for contamination that arrived after the flat (bit 6):
  on each edge's bright side, 2 ESF widths to 80 px out, t is fitted with the smooth
  wing model `p + q/d + r d`; a 5-px mean residual beyond max(1 %, 5 sigma) is flagged.
  A speck whose shadow covers the edge from the dark side (centre 0.02-0.22 mm into the
  shadow) is not detected in one frame and biases the edge by up to 5 um (geometric
  model).
* After all frames of a capture, a temporal check (`temporal`, issue #38) looks for
  such fixed specks: each pixel is averaged over the frames in which it is open beam
  (>= 40 px from every edge, t > 0.5; each frame divided by the median of its open
  pixels), compared with its running median over +-50 px, and a 5-px mean dip or bump
  beyond max(1 %, 5 robust sigma) marks it; every edge within 40 px of a marked pixel
  gets bit 6 in every frame. It needs the pixels under the speck to be open in at
  least 5 frames: the edge has to move by about 1 mm (a shoulder in the Z traverse) or
  the part has to leave the beam (empty-beam frames). A plain cylinder scanned at one
  diameter without empty-beam frames leaves those pixels unchecked.
* Without a flat, t is normalised by the frame's smooth bright envelope (running median
  of the bright pixels), which follows vignetting and the LED profile.
* `calibrate` assigns an artifact to each capture through `artifacts.json`
  (`captures`: dir name -> artifact id) or `meta.json` `artifact_id`. It runs `fit` and
  `thr`, builds the ESF template from the pooled fits (if the samples cover enough
  subpixel phases) and then also calibrates `tpl`.
* `artifacts.json`: `{"format":"intuiscan-artifacts-v1","artifacts":[{"id","kind":"pin",
  "diameter_mm","u_diameter_um","center_x_mm","certificate"}], "captures":{...}}`.
* Exit status is non-zero on any error; warnings go to stderr.

Formats: `docs/formats/{scan-stream-v1,raw-v1,edges-v1,calib-v1,reference-v1,artifacts-v1,aux-stream-v1}.md`. edges-v1 has three extra diagnostic
columns after the documented ten (`sigma_px,width_px,contrast`); readers find columns by
name. Flags: bit 0 saturated, 1 low contrast, 2 not converged, 3 near field end,
4 too many edges, 5 outside calibrated range, 6 contamination.

## profile-v1.json for IntuiCAM

```json
{ "format": "intuiscan-profile-v1", "units": "mm",
  "axes": "ISO 841: z along spindle, r = radius", "calibration": "<calib id>",
  "method": "fit", "dz": 0.1,
  "samples": [ {"z": -12.3, "r_mean": 9.9985, "r_min": 9.996, "r_max": 10.001,
                "runout": 0.0051, "n": 412, "u95_um": 2.1, "flags": 0,
                "datum": "two-edge|centerline", "ecc_phase": 0.7} ],
  "shoulders": [ {"z": -10.0, "r_before": 24.0, "r_after": 18.0} ],
  "warnings": [] }
```

`r` is radius (mm), `z` per ISO 841 (the part lies at z <= 0 with work zero on the face).
`u95_um` is the expanded (k = 2) uncertainty of the **diameter**. IntuiCAM must ignore
samples with any flag set (flags: 1 transition, 2 edge flags, 4 low count, 8 contamination,
16 invalid datum, 32 no runout fit). Automatic machine correction stays disabled during
prototype validation.

## A part of 150 to 200 mm

The scanner reaches 151 mm from the jaws. For a longer part the drills come out of the turret and
the scanner is pushed 49.5 mm nearer to the tools, against its second stop (IntuiLATHE issue 164).
From there it reaches 201 mm. The part stays in the chuck:

```
intuiscan extend back.json front.json --shift 49.5 --out profile.json
```

* `back.json`: from the jaws to 150 mm, scanner in its normal place. `front.json`: from about
  110 mm to past the free end, scanner pushed. Both keep the Z of the slide, and the shared
  stretch has to be 5 mm or more.
* The scanner does not come back to the same height. That moves its centerline, which is one
  constant on every one-edge radius; the shared stretch gives it and it is taken off. A shoulder
  in the shared stretch also gives the way between the stops, within 0.3 mm of `--shift`. On a
  plain stretch `--shift` counts as given, and the length is as good as the stop.
* It refuses when the shapes do not agree or the centerline moved by more than 0.5 mm: then the
  scanner does not sit on its stop.

![simulated 200 mm shaft from two places of the scanner](../figures/sim/extend_tls2.png)

*Simulated (`sim/e2e/study_extend.py`), not measured. The error grows to 5 µm when the
straightness of the slide is not mapped.*

## Two scans of a longer part

What sits in the jaws, some 20 mm, stays hidden. To see it too, scan the part, turn
it around, scan it again, both times past the free end, and join the two profiles:

```
intuiscan join first.json second.json --out profile.json [--length MM] [--face1 Z] [--face2 Z]
```

* Shoulders, grooves and cones that both scans saw place the second scan. A plain shaft has
  none and needs `--length`, the distance between its end faces (a calliper will do). Give the
  length anyway when a part repeats itself; if the shapes fit in several places the join
  refuses to guess.
* `--face1`, `--face2`: Z of the free end face in a scan that stopped before it.
* Leave the jaws out of the scans.
* It reports how much the diameters differ and how the part ran in each clamping. **Equal
  diameters do not prove them right**: a slide error that is symmetric about the middle of the
  shared stretch is the same in both scans, and so is a wrong centerline.

![simulated 171 mm shaft from two scans](../figures/sim/join_tls2.png)

*Simulated (`sim/e2e/study_join.py`), not measured.*

## Data rate (calculated)

One frame is 3694 x 2 B = 7388 B. At the Rossel limit of 135.3 Hz (ICG = 14776 ticks at
2 MHz) that is 1.0 MB/s = 8.0 Mbit/s; at 100 Hz 5.9 Mbit/s. raw-v1 stores the same bytes
(+ ~60 B aux per frame), i.e. about 3.6 GB per hour at 100 Hz.

## Results of the self-tests (synthetic data, not measurements)

| Item | Result | Reference |
|------|--------|-----------|
| Noiseless erf-fit bias, 120 cases (20 phases x 3 widths x 2 polarities) | < 1e-12 px (0 in double precision) | closed-form box-integrated erf edge |
| Gaussian noise (sigma 0.01 of step, s = 2 px, 2000 trials) | var/CRLB = 1.005; sqrt(CRLB) = 0.0334 px | Kay vol. 1 |
| Poisson noise (4000 e- open beam, 2000 trials) | var/CRLB = 0.919; sqrt(CRLB) = 0.0378 px | Poisson Fisher information |
| Calibration on 9 pins, closed-form cubic head map (kappa = 0.01), centerline | fit rms 0.007 um, CV rms 0.013 um, X_c error < 0.01 um | known map |
| Unseen stepped shaft R = 24 / 18 mm, eccentric 0.03 mm, one edge in view, 3000 frames | worst bin |r - R| = 0.02 um; runout 0.06 +- 0.01 mm | closed form |

The 0.02 um shaft result comes from noise-limited synthetic data whose optics model equals
the estimator's model (an inverse crime); it shows that the software chain is unbiased, not
that the instrument reaches 0.02 um. Real optics (diffraction, defocus, stray light,
thermal drift) are the subject of the simulation workstream (`docs/sim/`).

## Not tested on hardware

* The scanner's own controller and its stream: list in `docs/electronics/firmware.md`.
* The Rossel protocol implementation (`rossel.rs`): the byte order of the u32 fields and
  of the u16 pixels is unpublished (selectable, default little-endian); which of the 3694
  values are dummies is assumed (active 32..3679, optical black 16..28); timing helper
  assumes fM = 2 MHz from the published description.
* The Pico 2 theta/Z stream and its merge by ICG frame counter (`Merged`) is exercised
  only with in-memory streams; no serial transport for it exists yet.
* Sustained throughput, USB latency and dropped-frame handling.
* The temporal speck check constants (open beam >= 40 px from an edge, >= 5 open
  frames, 40 px reach) are assumptions without an outside reference.
* The contamination test constants (`CONTAMINATION_K` = 5, floor 0.5 %, 5-px box), the
  dark-in-flat limit (50 %, 3 px, 8 px margin) and the shoulder threshold (20 um) are
  assumptions without an outside reference.
* Performance in real time was not benchmarked separately; the end-to-end test suite
  (about 10 000 frames of 3648 px fitted) runs in 22 s release / 60 s debug.
