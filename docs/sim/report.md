# End-to-end simulation: report

**Every number in this report is a PREDICTION of a simulation** unless it is marked
*sourced* (datasheet / supplier) or *assumed*. Nothing here has been measured on hardware.

## Results for the current design, TLS-2e (2026-12-26)

`params/tls2.yaml` 1.2.0 (first receiver lens double-convex, issue #169), 30 simulated builds, sensor response spread (PRNU) 3 %, the actual
Rust runtime.

![What each error source costs](../figures/sim/error_terms_tls2.png)

| Target | Prediction | Met? |
|---|---|---|
| Diameter within 3 µm | calibration 1.35 µm and centerline 1.35 µm (both p95), together about 1.9 µm (root sum of squares, an estimate) | **yes**, on a warm machine that reads the chuck band before every scan, on polished parts |
| One frame repeats within 0.5 µm | Ø20, one edge: 0.41 µm median, 0.60 µm worst build | **27 of 30 builds**; the others need two frames averaged |
| Ø0.1 to Ø100 | Ø0.5–100 within 0.35 µm on build 1; Ø0.1 wire −1.6 µm with the measured edge template, −5.2 µm without | yes, with the template (`tpl`) for thin wires |
| 125 frames/s | 0.17–0.84 ms of light needed, 8 ms available | yes |
| Profile in one pass | shoulder, grooves, 2° taper: 0.10–0.14 µm rms away from edges | yes |

What breaks the 3 µm target:

- **A machine that is not warm** (12.5 µm), or **no centerline reading for an hour** (6.9 µm).
- **Turned surfaces** read 8.7 µm small at Ra 1.6 against a micrometer (`--surface-ra` gives the offset).
- **Dirt on the window** after the flat was taken (3.8 µm for a 100 µm speck).

![Old and new first lens](../figures/sim/lens_change_tls2.png)

**What the cheaper lens (1.2.0) changed** against 1.1.0: 95 % of the compensated readings are within
0.38 µm instead of 0.30 µm, both far below 3 µm. **The one real loss is depth:** if the spindle axis is
0.5 mm nearer or farther than at calibration, the diameter is up to 2.5 µm wrong instead of 2.1 µm (build 1, one
edge). Over 30 builds and all diameters it is worse, up to 5 µm for the same 0.5 mm, so the axis has to stay
within **±0.1 mm** of where it was at calibration (§4.2). The other differences are of the size of the noise from run to run:
the same build read again with other random noise moves by up to 0.4 µm. The single-build tables below cannot
show a smaller change of the lens.

The side studies were repeated too (issue #206), none got worse: swept pins on wavy glass (§4.7), the field end (`field_end.png`,
§12 item 4) and the edge template (`tpl_builds_tls2.png`, `out/tpl_tls2.json`: over 8 builds at most 0.20 µm of error with the
template and 0.34 µm with the fit, 0.60 and 0.73 before). The runtime and the simulation changed between the runs as well, so
the differences are not the lens alone. The edge physics of §4.8 does not depend on the lens.

Not in these numbers: wavy glass in windows and mirrors (§4.6, §4.7), and everything that only
hardware can show (§12, tests T1–T7).

| | Section | Figure, `docs/figures/sim/` |
|---|---|---|
| 30 builds | §9.1 | `mc_tls2.png` |
| One build in detail: sizes, depth, temperature, surfaces | §7.1 | `calib_frozen_b1_tls2.png` |
| Sensor and light, transfer loss | §5.1 | `sensor_precision_tls2.png`, `sensor_transfer.png` |
| Centerline over time and along Z, chuck band | §8.1 | `datum_tls2.png`, `reference_band_tls2.png` |
| Profiles and speed | §10.1 | `profiles_tls2.png`, `speed_tls2.png` |
| Two scans of a long shaft, joined | §10.2 | `join_tls2.png` |
| A 200 mm shaft from two places of the scanner | §10.3 | `extend_tls2.png` |
| Lens of 1.1.0 and 1.2.0 side by side (`study_lens_change.py`) | this section | `lens_change_tls2.png` |
| Edge physics | §4.8 | `imaging_*_tls2.png` |

**The rest of the report is the TLS-1 record** (`params/tls1.yaml` 0.2.0: σ = 3.56 source,
L1 at its front focal distance, 90 µm field mask, optical axis X = 23.5 mm), except the
sections that name TLS-2e. Its method and approximations hold for both.

Regenerate: `python3 -m sim.e2e.run_all --quick` (about 1.5 h on 4 cores; results of TLS-2e
are named `*_tls2`). For 30 builds: `python3 -m sim.e2e.study_mc --n 30 --jobs 4` (about 30 min,
`--resume` continues). For TLS-1 set `INTUISCAN_PARAMS=params/tls1.yaml`.
Tests: `python3 -m pytest sim/e2e -q` (`-m "not slow"` skips the one that renders a capture
and runs the Rust estimator).

## 1. Method

```
part geometry + machine kinematics ──► physical-optics edge image ──► pixel integration,
(scenes.py: Part, Machine)              (imaging.py: partially coherent,  photon budget,
                                         polychromatic, 1-D and 2-D;       noise, ADC
                                         exact Mie cylinder; screens)     (sensor.py)
        │                                                                     │
        └── truth.json (ground truth, read only by the scoring code)          ▼
                                                    raw-v1 capture (frames.u16, aux.csv)
                                                                              │
             ACTUAL Rust runtime: `intuiscan replay | calibrate | profile`    ▼
             (crates/intuiscan-core; never opens truth.json) ──► edges-v1, calib-v1, profile-v1
                                                                              │
                                              scoring vs truth (campaign.py) ◄┘
```

* **Estimator used.** All accuracy numbers come from the real Rust runtime: the
  `intuiscan` CLI (`target/release/intuiscan`, subcommands `replay`, `calibrate`,
  `profile`) called by `sim/e2e/pipeline.py`. While the CLI was still a stub, a thin
  driver over the same library functions (`sim/e2e/rust_bridge`, `process_capture`,
  `to_rows`, `calibrate`) was used; it stays as a fallback. The Python port
  `ref_estimator.py` is only a cross-check and produced no reported number.
* **Optics map.** `sim/optics/receiver.py` `build_system(params, seed, model="trace")`:
  real ray trace of the v0.2 bi-telecentric receiver with the `cheap_k9` tolerance set,
  its thermal model `perturb_thermal`, and `map(X, Y)` → `u_px`, telecentricity,
  defocus. The sim inverts the map per depth Y (cached). Seeds 1…N = builds.
* **Edge physics.** Scalar partially coherent imaging (Abbe source integration,
  Gauss–Legendre nodes split at the pupil edges), Gaussian LED spectrum (527 nm, FWHM
  33 nm, Gauss–Hermite), rect pupil NA 0.003 in X and Z, σ = a_x/(2·NA·f_T) = 3.56,
  thin-screen object on an FFT grid (1 µm); thick-cylinder correction from an exact 2-D
  Mie series (PEC and Leontovich impedance for steel / aluminium, both polarisations);
  2-D (x, z) image for shoulders, grooves, tapers and feed marks, averaged over the
  field-mask Z slice (90 µm slot → 179 µm on the object).
* **Sensor.** TCD1304DG (3694 elements, 8 µm, OB pixels 16–28, inverted video),
  Poisson shot noise, read noise 1 mV, dark signal with temperature doubling, PRNU and
  DSNU maps per build, saturation at full well, ADC (baseline = Esben Rossel STM32F401
  board: unity gain, 12 bit, 745 codes for the 600 mV swing).
* **Machine.** Carriage straightness (smooth random curve, 10 µm/300 mm), headstock
  warm-up drift (10 µm, τ = 30 min), spindle synchronous error motion 1 µm (1×),
  asynchronous 0.05 µm rms, vibration 0.02 µm at 47 Hz, encoder 2400 counts/rev and Z
  scale 1 µm latched at the exposure midpoint with 2 µs jitter, motion blur by three
  sub-exposures. Head: thermal optics shift (traced), sensor-mount drift
  0.5 µm/K (image), bracket 1.4 µm/K (60 mm Al). All machine values are *assumed*
  (no lathe exists yet; baseline §5).
* **Calibration** (Rust `calibrate`, frozen): certified pins on the spindle, one
  revolution each at 60 r/min (125 frames), polynomial u → X with leave-one-capture-out
  degree choice, centerline X_c, edge-side bias, ESF template for `tpl`.
  Baseline set A = 10 sizes (1, 3, 6, 10, 16, 25, 40, 60, 80, 100 mm); dense set B = 20
  sizes. Certified-diameter uncertainty 0.5 µm (k = 1, *assumed*). Every test part is a
  size, position, depth, temperature or geometry that is **not** in the calibration.

## 2. Approximations and their bounds

| Approximation | Bound / evidence |
|---|---|
| Scalar diffraction, paraxial pupil | NA 0.003: vector terms ~NA² ≈ 1e-5 of the field. Exact cylinder (Mie) used where polarisation matters (grazing reflection): E/H split ±0.3–0.5 µm, see §4.3. |
| Thin screen + Mie correction added as a shift | Mie and Kirchhoff images agree to < 0.03 I0 away from the edge (test `test_mie_large_cylinder_approaches_kirchhoff_strip`); the correction is applied as a rigid shift of the edge, valid while the ESF shape change is small (the measured width change is < 2 %). |
| Mie bias of thick cylinders | Computed exactly up to D = 100 mm since issue #16 (§4.3; chirp-z sum, kR = 6·10⁵). Results of §7–§10 were rendered with the older power law above 3 mm (2.1 instead of 1.0 µm at 100 mm); pins calibrate the term, so it enters only through material/finish differences. Metal constants stay **unverified**. |
| Same σ in Z as in X for 2-D images (σ_z = 3.0 in params, 3.56 used) | Z source fill changes only the Z blur of shoulders (≲ 5 µm on transition widths). |
| Turned surface as a periodic cusp (nose radius 0.4 mm) | Real surfaces add side-flow burrs and random roughness; the edge depth below the envelope is ~2.7 Ra in the model (1.35 Ra before issue #93: the marks were upside down), keep ±30 %. |
| Window specks as Gaussian shadows in the flat | Depth/width from the wave model (`imaging_window_contamination.png`); bias numbers from the wave model. |
| Optics map paraxial in Z, no vignetting in the flat | Flat falloff 15 % at the field ends (random per build), stray-light veil 0.2 %. |
| PRNU 1 % rms instead of 3 % in the end-to-end runs (TLS-1 only; TLS-2e uses 3 %) | **Workaround for a runtime gap** (§9): at 3 % the runtime's contamination flag rejects most calibration edges. Flat-field correction removes PRNU to 0.1 µm (§5), so the choice does not change accuracy once the flag is fixed. |
| Machine models (straightness, drift, error motion) | assumed; ranges in params; the datum study (§8) varies them. |

## 3. Validations and convergence (analytic references)

Figure: `docs/figures/sim/imaging_validation.png`, `imaging_esf_convergence.png`.

| Check | Reference | Result |
|---|---|---|
| Fresnel straight edge, plane wave, z = 100 mm | Born & Wolf §8.7.3 (Fresnel integrals), I(0) = 0.25 I0 | max \|ΔI\| = 2.8e-4 I0; I(0) = 0.250 |
| Coherent edge, 1-D rect pupil, θ = 0, 0.5, 1.3 NA | Goodman §6.5 (Si, + Ci for oblique incidence) | max \|ΔI\| = 2.2e-3, 2.0e-3, 4.8e-4 |
| Incoherent limit (σ → ∞) | Goodman §6.3, triangle OTF ESF | error 0.026 at σ = 4 → 0.0073 at σ = 16 (∝ 1/σ as the Hopkins TCC predicts) |
| Mie series | Bohren & Huffman §8.4 (\|c_n\|² = −Re c_n); extinction paradox Q_ext → 2 | pass (tests) |
| Leontovich → PEC | Senior & Volakis ch. 2 | \|Δc_n\| < 1e-5 |
| Photon transfer gain | EMVA 1288 R4.0 eq. 15 | gain within 5 % (test) |
| Whole chain scale (scenes → raw-v1 → Rust replay) | paraxial \|m\| = f2/f1 | pixel distance of two pin edges within 2e-4 (test, slow) |
| Edge precision vs Cramér–Rao bound | Kay vol. 1 §3.4 | estimator std 1.0–1.6 × CRB (§5) |

Convergence of the 50 % edge position of a knife edge (σ = 3.56, the quantity every
bias in this report is built on; value 2.455 µm into the bright side):

| Parameter | Values | 50 % offset (µm) | Change at the used setting |
|---|---|---|---|
| source points (GL split at ±NA) | 20 / 40 / 80 / 150 / 300 | 4.23 / 2.82 / 2.443 / 2.454 / 2.455 | 0.001 µm (300 used) |
| source points (midpoint rule) | same | 7.17 / 3.43 / 3.04 / 3.58 / 2.44 | erratic (log singularity at the pupil edge) — reason for the split rule |
| wavelengths | 1 / 3 / 5 / 9 | 2.457 / 2.455 / 2.454 / 2.455 | < 0.002 µm |
| grid step | 4 / 2 / 1 / 0.5 µm | 2.555 / 2.476 / 2.455 / 2.450 | 0.005 µm (1 µm used) |
| window | 8.2 / 16.4 / 32.8 mm | 2.442 / 2.455 / 2.461 | 0.006 µm |

## 4. Physical optics of the edge (task 1)

### 4.1 ESF and the 50 % point
Partially coherent ESF (σ = 3.56): 50 % point **2.46 µm into the bright side** of the
geometric edge (6.5 µm at σ = 1.5, 18.8 µm coherent). The ESF is nearly incoherent:
mild overshoot, slope 11.5 /mm at 50 %. A **thin strip** (projected pin) shows a
size-dependent 50 % offset: −1.66 µm (D 0.1 mm, the two edges overlap), +1.24 (0.3),
+2.15 (1.0), +2.29 µm (3 mm) — absorbed by calibration only for sizes close to the
calibrated ones; it is why the 0.1 mm wire needs the template or a two-edge model.

### 4.2 Defocus (object depth Y)
50 % shift vs Y (σ = 3.56): NA 0.003: −0.002 µm at ±10 mm, −0.044 µm at ±40 mm
(even in Y, no first-order term because the receiver is telecentric); NA 0.006:
−0.18 µm at ±20 mm. Depth enters mainly through the optics' residual telecentricity
(map), not through the ESF (`imaging_defocus_na.png`).

**What a wrong axis distance costs** (issue #205, `sim/e2e/study_depth.py`, 30 builds of parameters
1.2.0, one edge; the ray trace agrees with rendered frames read by the Rust runtime within 0.15 µm on
builds 1–4):

![Error when the spindle axis is 0.5 mm farther](../figures/sim/depth_tls2.png)

| D error per mm of axis distance | median build | 95 % of builds | worst |
|---|---|---|---|
| worst diameter, centerline kept from the calibration | 8.6 µm | 12.6 µm | 15.0 µm |
| worst diameter, centerline read again on the chuck band | 8.2 µm | 9.9 µm | 11.0 µm |
| Ø10 pin (test V3), for 0.5 mm | 3.0 µm | 4.7 µm | 7.2 µm |

The curve over the diameter belongs to the lens: small parts read too small and parts near Ø75 too
large, or the reverse for a nearer axis. No setting of the stop removes it. The offset that differs from build to build
goes away when the centerline is read on the band. With the band, ±0.1 mm costs at most about 1 µm and
±0.2 mm 2 µm, on top of the 1.9 µm of the summary above (root sum of squares: 2.1 and 2.8 µm). So
calibrate in the lathe, or bring the axis to within ±0.1 mm of the calibrated distance.

### 4.3 Thick cylinder and grazing reflection (exact Mie)
Outward shift of the 50 % edge relative to the thin screen (`imaging_thick_object.png`):

| D (mm) | 0.1 | 0.3 | 1 | 3 | 10 | 20 | 30 | 60 | 100 |
|---|---|---|---|---|---|---|---|---|---|
| steel, unpolarised (µm) | 0.46 | 0.59 | 0.78 | 0.99 | 1.23 | 1.32 | 1.34 | 1.25 | 1.01 |
| aluminium, unpolarised (µm) | 0.77 | 0.82 | 0.92 | 1.11 | 1.33 | 1.41 | 1.42 | 1.31 | 1.06 |
| PEC, E (µm) | 0.33 | 0.46 | 0.63 | 0.83 | 1.05 | 1.13 | 1.14 | 1.02 | 0.76 |
| PEC, H (µm) | −0.32 | −0.45 | −0.68 | −0.98 | −1.50 | −1.92 | −2.23 | −2.91 | −3.57 |

The shift peaks near 30 mm and then falls: light reflected at grazing angles within the
pupil comes from up to R·α²/2 inside the edge, which grows with R and works against the
outward diffraction shift. Halving the angular step and refining the pupil grid changes the
100 mm steel value by 0.001 µm, 120 instead of 200 source points the 10 mm value by
0.0004 µm. The power law used before gave 2.1 µm at 100 mm.

The LED is unpolarised; a polariser in the beam would change the bias by up to ±1 µm,
so no polarising element may be added later without recalibrating. Steel vs aluminium
differ by 0.1–0.3 µm (enters as a residual for parts of a material other than the pins).

### 4.4 Feed marks (2-D, Z slice 179 µm)
The optical edge sits at the **mean line**, not the peak envelope: 1.08 µm below
the peaks at Ra 0.4, 2.15 at Ra 0.8, 4.31 at Ra 1.6, 8.82 µm at Ra 3.2 (radius;
×2 on D), i.e. ≈ 2.7·Ra with Ra = f²/(32 r) (`imaging_feed_marks.png`). For the exact Ra of
the profile the closed form is (3√3/2)·Ra = 2.60·Ra. (Half of that was reported before
issue #93: the simulated marks had round peaks and sharp valleys.) The dependence on the phase of
the slice against the feed marks is < 0.02 µm up to Ra 0.8 and 0.55 / 4.9 µm p-p at Ra
1.6 / 3.2 (feed 0.14 / 0.20 mm ≈ the slice length). A micrometer measures the peak
envelope: comparisons with a contact measurement must add ≈ 5.2·Ra on the diameter
(`intuiscan profile --surface-ra` writes the offset into the profile). Full chain on a
TLS-2e build, Ø20 (`surface.png`, `study_surface.py`): polished +0.1, aluminium +0.2, matte
−1.9, turned Ra 0.4 / 0.8 / 1.6 −2.1 / −4.4 / −8.8 µm on D.

### 4.5 Windows and contamination
(`imaging_window_contamination.png`, windows at Y = ±62 mm.) Speck on the receiver
window over the edge: 20 / 50 / 100 µm speck → 0.19 / 0.99 / 3.8 µm bias if it arrived
after the flat, 0.04 / 0.19 / 0.57 µm if the flat contains it. A coolant / water film
acts as a prism, bias = d·(n−1)·h′ (wave model agrees with this geometric formula within
3 %): a 0.1 µm film bump over 0.5 mm gives 2.4 µm. **Wet operation is out of scope for
µm accuracy** (dry bench, as the spec says). Window tilt 1 mrad, 3 mm glass: 1.0 µm
static shift (calibrated). Veiling glare of 1 % with a fixed threshold: 0.43 µm (the
estimator's local-plateau normalisation removes it).

### 4.6 Ghosts, stray light and wavy glass (TLS-2e, issue #16)

`stray.png`, `sim/e2e/study_stray.py`, `sim/e2e/out/stray.json`. Predictions.

Run again on 2026-12-24 with the 3.10 × 1.60 mm slit and the current lenses (parameters 1.2.0). Compared with the first run
(2.7 mm slit, 1.0.0) the error before calibration is a fifth larger, and what is left after it is the same or smaller.

**Ghosts are harmless once calibrated.** Every pair of reflecting surfaces of the receiver
(window, four lenses, sensor cover glass, chip, field-mask foil) was followed with paraxial
ray matrices, added to the edge image and to the flat, and read with the erf fit.

| Lenses and window / foil | ghost light, open beam | D error before → after a degree-7 calibration | shaft against 5 mm pin |
|---|---|---|---|
| uncoated / bare steel | 21 % | 13.9 → 0.46 µm | 0.10 µm |
| uncoated / blackened | 10 % | 13.9 → 0.13 µm | 0.03 µm |
| 0.5 % per surface / bare steel | 4.9 % | 13.6 → 0.10 µm | 0.01 µm |
| 0.5 % per surface / blackened | 3.6 % | 13.6 → 0.10 µm | < 0.01 µm |

(Largest value at 28 edge positions.) Almost all of the shift comes from light that bounces between the chip and its cover glass
and lands beside the edge, because the beam meets the chip up to a few mrad off normal; it is
fixed and smooth over the field, so the calibration takes it. The last column is what a
calibration on pins leaves on a shaft. **Blacken the field-mask foil:** it halves the ghost light. At the
optical axis (X = 23.5 mm, Ø47) the flat lens faces send a sharp inverted copy back onto the edge;
the table's grid does not hit that point. A finer run within ±1 mm of it found 34 % ghost light with bare steel, 17 %
with blackened foil, and no difference between shaft and pin (below 0.001 µm). Assumed: chip reflectance 0.35, foil 0.6
bare and 0.05 black, cover glass 0.7 mm, 1.0 mm above the chip.

**Wavy glass is not harmless.** A slope h′ of the window thickness shifts the edge by
d (n − 1) h′ with d = 62 mm (the wave model agrees within 5 %, `tests/test_stray.py`). The fold
mirror behind L1 shifts it by √2 h′ × 92 mm. For the centre-line waviness that
US 6 818 308 B2 (Table 2, display glass) gives at 5–50 mm pitch, the largest D error over
X = −4…51 mm is (median of 400 random panes after a degree-7 calibration; 95 % quantile
with a map every 1 mm):

| Glass (centre-line waviness) | window, degree 7 | window, 1 mm map | fold mirror, degree 7 | fold mirror, 1 mm map |
|---|---|---|---|---|
| polished (0.01 µm) | 0.93 µm | 0.13 µm | 2.1 µm | 0.15 µm |
| float, best (0.03 µm) | 2.8 µm | 0.39 µm | 6.4 µm | 0.45 µm |
| float, middle (0.15 µm) | 14 µm | 2.0 µm | 32 µm | 2.2 µm |
| float, worst (0.45 µm) | 42 µm | 5.9 µm | 95 µm | 6.7 µm |

The BOM has microscope slides as windows (RB03) and cheap first-surface mirrors (T09), whose
waviness nobody states. The Monte Carlo of §9 does not contain this term. Assumed: height
amplitude proportional to pitch, the two faces of the window independent. Consequence:
polished glass, or a dense field map taken with the window in place and repeated after every
window change (§4.7).

### 4.7 Swept pins map the wavy glass (TLS-2e, issue #103)

`sweep.png`, `sim/e2e/study_sweep.py`, `sim/e2e/out/sweep.json`. Predictions. Rendered
frames went through the actual `calibrate --sweep`: certified pins moved across the field to
positions the calibration is not told, 400 frames each, plus Ø1, Ø10 and Ø50 on the axis. Then
31 unseen diameters from 2 to 100 mm were read with one edge. Largest |D error| of each of
three builds:

| Receiver window (centre-line waviness) | 10 pins on the axis | swept Ø10, 50 | swept Ø1, 10, 50 | swept Ø1, 3, 10, 50 |
|---|---|---|---|---|
| no waviness | 0.3–0.5 µm | 1.0–1.2 µm | 1.0–1.2 µm | 1.0–1.1 µm |
| polished (0.01 µm) | 0.9–2.1 µm | 1.2–1.4 µm | 1.0–1.2 µm | 1.0–1.1 µm |
| float, best (0.03 µm) | 2.4–6.6 µm | 1.9–2.9 µm | 0.9–1.4 µm | 0.9–1.2 µm |
| float, middle (0.15 µm) | 13–29 µm | 7.2–8.1 µm | 1.0–1.2 µm | 1.0 µm |

(Parameters 1.2.0. With the lenses of 1.1.0 it was up to 1.6 µm with Ø1, 10 and 50 swept, and up to 37 µm on the axis.)

- With Ø1, 10 and 50 swept, the calibration set the BOM already has, the error no longer
  depends on the glass and stays under 3 µm. Ø10 and 50 alone cannot see a 10 mm or 5 mm
  pitch; `calibrate` warns about it. Ø3 adds little here.
- About −0.9 µm remains near Ø97 in every build, also without waviness, so on perfect glass
  ten pins on the axis are better. The likely cause is the edge shift of thick cylinders
  (§4.3), which differs from pin to pin and is not in the certificates. The stated uncertainty
  (0.3 µm on X, k = 1) does not contain it.
- Assumed: the pin stands still during a frame, the 50 mm gauge block behaves like a Ø50
  cylinder, certificates are exact in the simulation and declared with 0.25 µm. Only a wavy
  window was simulated, not a wavy fold mirror.

### 4.8 Edge physics of TLS-2e

`imaging_*_tls2.png`, `out/imaging_tls2.json`. The wider source slit (σ = 4.6, issue #129)
makes the light less coherent, which helps:

| | TLS-1 (σ 3.56) | TLS-2e (σ 4.6) |
|---|---|---|
| 50 % point inside the bright side | 2.46 µm | 1.74 µm |
| edge slope at 50 % | 11.5 /mm | 12.6 /mm |
| steel cylinder against a thin screen, Ø1 / 10 / 100 | 0.78 / 1.23 / 1.01 µm | 0.74 / 1.00 / −0.21 µm |
| 100 µm speck after the flat | 3.8 µm | 2.7 µm |

The 300 source points converge to 0.05 µm at σ 4.6 (0.001 µm at 3.56). That error is the
same for every edge, so calibration removes it.

## 5. Sensor and photon budget (task 3)

`sensor_precision.png`, `sim/e2e/out/sensor.json`.

* Conversion gain is not in the datasheet: estimated **2.9–6.9 µV/e⁻** from the
  datasheet sensitivity (160 V/lx·s, illuminant A, QE 0.25–0.6) → full well
  **87 k–210 k e⁻** at 600 mV (calculated, *unverified*); the builds sample
  2.9–12 µV/e⁻ (full well 50 k–210 k).
* Light: SST-10-G 270 mW (sourced, 190–350 mW bins) → 3.0e8 e⁻/s per pixel in the open
  beam (calculated; diffuser/optics transmissions *assumed*). 75 % of full well needs
  **0.30 ms** nominal, **0.11–1.1 ms** over LED bins, conversion gain and assembly
  spread — at most 14 % of the 8.0 ms frame period at 125 Hz (7.4 ms at the 135 Hz
  limit). **Light margin ≥ 7×**; the LED can run at reduced current or pulsed.
  Rotation during 1 ms at 300 r/min: 1.8° (blur included in the scenes).
* Single-frame edge repeatability (one edge, stationary, Rust `fit`): 1.9 / 1.0 / 0.48 /
  0.34 / 0.20 µm at 6 / 12 / 25 / 50 / 75 % of full well; Cramér–Rao bound 1.35 / 0.70 /
  0.37 / 0.21 / 0.15 µm. **The 745-code read-out costs nothing measurable at ≥ 50 %
  fill**: 0.20 (745 codes) vs 0.24 (gain-4 12 bit) vs 0.20 µm (16 bit) at 75 % — all
  within the ±11 % sampling error of 40 frames. Quantisation (0.8 mV/√12 = 0.23 mV ≈
  46 e⁻ at 5 µV/e⁻) is far below the shot noise (≈ 300 e⁻ at 90 k e⁻). The gain stage
  matters only at low fill (short exposures, dim LED). Recommendation: keep the Rossel
  board; run at 60–80 % of full well.
* PRNU 3 % rms: with flat-field correction the residual edge bias is 0.11 µm rms; without
  it 1.24 µm rms (and the runtime finds spurious edges, §9). Flat-field is mandatory.
* Per-frame precision is full-well limited, not light limited: σ_X ≈ 0.2 µm at 120 k e⁻
  scales as 1/√(full well). D = 2·X doubles it (0.4 µm), so the 0.5 µm repeatability
  target is met only with a full well ≳ 100 k e⁻ (to be measured, photon-transfer test).

### 5.1 TLS-2e: less light than assumed, and charge transfer (issues #146, #141)

`sensor_precision_tls2.png`, `out/sensor_tls2.json`.

- The lenses, mirrors and windows are uncoated. Counting every surface, 48 % of the light gets
  through the optics (80 % was assumed) and 84 % through the windows. 75 % of full well now takes
  **0.44 ms** nominal and 0.17–1.6 ms over the range of LED, sensor and assembly: **light margin
  4.9×** at 125 frames/s.
- One stationary edge, 40 frames: 2.2 / 0.76 / 0.56 / 0.31 / 0.17 µm at 4 / 9 / 17 / 34 / 51 % of full
  well. A gain stage or a 16-bit converter still brings nothing at 50 % and above.
- PRNU 3 %: 0.07 µm rms left with the flat, 0.35 µm without.

**Transfer loss, shutter lag, odd/even** (`sensor_transfer.png`, `study_transfer.py`,
`out/transfer.json`). Datasheet TCD1304DG rev. 1.5, p. 3 (*sourced*): 95 % total transfer
efficiency (92 % worst), at most 10 mV lag at 100 µs, odd and even pixels at most 3 % apart.
How the loss depends on the signal is not stated, so three assumptions were run.

![Transfer loss](../figures/sim/sensor_transfer.png)

- Lost charge moves an edge by up to 2.4 µm on D (3.9 µm at 92 %), growing almost linearly along the
  line. The calibration takes it up: at most 0.24 µm is left.
- If the light falls 25 % below the calibration level, up to 1.8 µm comes back under the worst assumption
  (a fixed charge lost at each transfer), about 0.5 µm or less under the other two. **Keep the
  light near its calibration level.** `replay` warns when it is more than 15 % off.
- The runs of §7.1, §8.1, §9.1 and §10.1 contain the typical loss (5 %, proportional), the lag and
  the odd/even difference.

### 5.2 A fading lamp (TLS-2e, issue #152)

`light_tls2.png`, `study_light.py`, `out/light_tls2.json`. The runtime found no edge below
70 % of the flat's light, because the edge search used fixed levels. It now refers each frame to its
own open beam. One build, Ø20 and Ø90 rods, one turn each, typical transfer loss:

![Fading lamp](../figures/sim/light_tls2.png)

Down to 12 % of the light the mean diameter stays within 0.7 µm of its value at full light (Ø20 0.2 µm). A single
frame gets noisier: 0.22 µm on X at full light, 0.32 at 50 %, 0.60 at 25 %. With the worst
transfer-loss assumption of §5.1 the diameter also shifts, by 1.7 µm at 25 % less light.

## 6. L1 surface ripple: Fourier-filter study (task 2)

`l1_ripple_transfer.png`, `l1_technologies.png`, `sim/e2e/out/l1.json`. L1 is a phase
screen at its real distance from the object (d = 149.1 mm, params 0.2.0).

The baseline's "key insight" holds with one correction: ripple is filtered when the
deflection λ/p exceeds **(1+σ)·NA** (the oblique source points must also miss the
stop), i.e. p < 39 µm at σ = 3.56, not λ/p ≫ NA alone. Per 20 nm sinusoidal ripple:

| Period on L1 | Bias amplitude (wave model) | Geometric prism d(n−1)h′ | Comment |
|---|---|---|---|
| 8.2 mm | 1.20 µm | 1.19 | low order: pure distortion |
| 2.0 mm | 3.9 µm | 4.75 | distortion, not removable by a 10-pin polynomial |
| 0.51 mm | 1.6 µm | 19.0 | footprint 0.89 mm averages |
| 0.17 mm | 0.25 µm | 57 | λ/p = NA |
| 0.064 mm | 0.08 µm | 152 | |
| 0.032 mm | 0.0006 µm | 304 | filtered (light loss 0.8 %) |

**L1 surface requirement** (bias ≤ 0.1 µm, per spatial band, amplitude of a sinusoid,
prediction): p < 39 µm: ≤ 1 µm amplitude **and** total phase rms ≪ 1 rad (≤ 30 nm rms
height for n = 1.52) — larger random ripple mixes into low frequencies; 39 µm–0.5 mm:
≤ 4 nm; 0.5–5 mm: ≤ 0.5 nm (!), unless removed by a dense (≤ 0.25 mm pitch) field
calibration, which the pins cannot provide; > 5 mm: ≤ 1.7 nm uncalibrated, calibrated
by the polynomial when stable (depth sensitivity 0.003–0.04 µm/mm).

Candidate technologies (one random realisation each, bias rms over 4 mm of field):
polished K9, 5 nm rms in 1–10 mm: 0.58 µm; CNC-turned PMMA, 50 nm rms tool marks 10–50
µm: 0.61 µm (8 % light loss); SLA layer lines 200 nm rms: 12 µm (60 % loss); cast epoxy
waviness 200 nm rms: 32 µm; PMMA Fresnel 0.4 mm facets: 27 µm. **Printed, cast and
Fresnel L1 are rejected**; even a polished glass singlet's mid-spatial-frequency error
(5 nm rms assumed — not on any catalogue datasheet) gives ≈ 0.6 µm rms of uncalibrated
radius error. This makes the mm-period form of L1 (and of the windows, same formula with
d = 62 mm) a dominant unverified term; it must be measured (§10, test T3).

### 6.1 The same on TLS-2e (issue #16)

`l1_ripple_transfer_tls2.png`, `l1_technologies_tls2.png`, `sim/e2e/out/l1_tls2.json`: run 2026-12-24 with the
3.10 × 1.60 mm slit (σ = 4.61) and L1 at 76.9 mm instead of 149.1 mm. Predictions. **The conclusions of §6 stand.**

| Period on L1 | Bias amplitude per 20 nm, TLS-2e | TLS-1 |
|---|---|---|
| 8.2 mm | 0.61 µm | 1.20 µm |
| 2.0 mm | 2.3 µm | 3.9 µm |
| 1.0 mm | 3.7 µm | 3.5 µm |
| 0.51 mm | 2.5 µm | 1.6 µm |
| 0.17 mm | 0.63 µm | 0.25 µm |
| 0.064 mm | 0.05 µm | 0.08 µm |

The lens is half as far away, so slow ripple does half the harm. The light spot on it is also smaller (0.51 instead of
0.89 mm), so it averages less, and ripple below 1 mm does more. Requirement for a bias of 0.1 µm: below 28 µm period filtered; 28 µm–0.5 mm
≤ 2.9 nm (was 4); 0.5–5 mm ≤ 0.5 nm (same); above 5 mm ≤ 2.2 nm (was 1.7).

| Surface (one random realisation each) | bias rms, TLS-2e | TLS-1 |
|---|---|---|
| polished K9, 5 nm rms at 1–10 mm | 0.67 µm | 0.58 µm |
| 20 nm rms at 0.1–1 mm | 1.2 µm | 0.61 µm |
| CNC-turned PMMA, 50 nm rms | 0.55 µm | 0.61 µm |
| SLA print, 200 nm rms | 33 µm | 12 µm |
| cast epoxy, 200 nm rms | 29 µm | 32 µm |
| PMMA Fresnel | 15 µm | 27 µm |

This is one rippled surface. L1 of TLS-2e is two lenses with four surfaces; if all four are equally rippled and independent, the
bias is about twice as large (root of four, 1.3 µm rms for polished glass at the assumed 5 nm). It stays the largest unmeasured term (T3).

## 7. Calibration frozen and tested on unseen conditions (tasks 4–6)

(The `tpl` columns of this section were computed before the template and degree-choice
fix of issue #42 and have not been re-run; §9 and `study_tpl.py` have.)

`calib_frozen_b1.png`, `sim/e2e/out/calib_b1.json`. Build 1 (seed 1, `cheap_k9`
tolerances, conversion gain 11.2 µV/e⁻ → full well 54 k e⁻, auto exposure 124 µs).
Rust `calibrate` on calibration set A (10 pins, Z = −10, 20 °C, Y = 0), frozen:
degree 6 (`fit`) / 5 (`thr`, `tpl`) chosen by cross-validation, fit residuals 0.01–0.13
µm rms, edge-side bias 3.0 µm, calibrated u range 43…3003 px. The Ø100 master was
rejected by the runtime (edge within 8 px of the field end), so the calibrated range
ends at X ≈ 43 mm (D ≈ 86 mm). Every test below: one revolution at 120 r/min (63
frames), θ-mean, D = 2·X_top unless "two-edge".

**Unseen sizes** (D error in µm; one-edge / two-edge):

| D (mm) | fit | thr | tpl |
|---|---|---|---|
| 0.1 (wire) | −6.3 / −6.4 | +12.8 / +10.7 | +0.7 / +0.5 |
| 0.5 | +0.04 / +0.02 | +0.43 / +0.32 | +0.05 / +0.27 |
| 2 | +0.24 / +0.15 | +0.48 / +0.24 | −0.47 / −0.23 |
| 4.5 | +0.12 / −0.18 | +0.25 / −0.28 | −0.29 / −0.23 |
| 8 | −0.12 | +0.18 | +0.43 |
| 12.7 | +0.09 | +0.18 | −1.51 |
| 20 | +0.08 | +0.08 | −0.33 |
| 32 | +0.27 | +1.04 | +0.87 |
| 50 | +0.39 | +0.55 | +0.65 |
| 70 | −0.43 | +1.36 | +1.66 |
| 90 (outside calibrated range) | +10.4 | −8.4 | −8.9 |
| 100 (calibration master, rejected) | +62 | −50 | −39 |
| 104 | no edge (beyond the field) | | |

Within the calibrated range (0.5–80 mm) the frozen calibration predicts |ΔD| ≤ 0.43 µm
(`fit`), ≤ 1.4 µm (`thr`), ≤ 1.7 µm (`tpl`) at calibration conditions. The 0.1 mm
wire needs the measured template (`tpl` +0.7 µm); the erf `fit` (−6 µm) and the
threshold (+13 µm) are biased because the two edges overlap within the ESF.

**Unseen depths, Z positions, temperatures** (D error, µm, fit; one-edge / two-edge):

| Condition | D | fit | thr | tpl |
|---|---|---|---|---|
| part axis at Y = −2 / −0.5 / +0.5 / +2 mm | 4.5 | +7.2/+3.2, +1.9/+0.7, −1.7/−1.1, −7.0/−3.6 | similar | similar |
| Z = −60 / −150 mm (straightness, X_c not mapped) | 20 | −4.0 / −4.2 | −4.3 / −4.2 | −4.5 / −4.7 |
| head +0.5 / +1 / +3 K | 4.5 | −3.1/−0.05, −6.3/+0.07, −19.6/+0.01 | −2.8/0.0, −5.9/+0.3, −19.7/−0.2 | −4.1/−0.8, −5.8/+0.1, −19.8/−0.9 |

Depth sensitivity ≈ 3.5 µm/mm on a one-edge D (build 1's residual telecentricity
error ≈ 1 mrad at small X): the spindle axis must stay in the calibrated object plane
to ±0.4 mm (TLS-1, build 1; ±0.1 mm for TLS-2e, §4.2; fixed by the mount; it matters if the head is re-mounted). Temperature:
−6.4 µm/K on a one-edge D, < 1 µm at +3 K with two edges — the dominant term (§8, §9).

**Geometries, surfaces, contamination** (one-edge θ-mean D error, µm, fit / thr / tpl):
eccentric 50 µm (D 20): −0.6 / −0.2 / −0.6 (single frames show the 100 µm runout);
eccentric D 4.5 two-edge: −0.1 / −0.0 / −0.5; 3-lobe ±3 µm: +0.1 / +0.4 / −0.2;
aluminium (calibrated on steel): +0.2 / +0.4 / −0.4; **matte steel: −3.2 / −3.5 /
−3.8** (no grazing reflection, calibration made on polished pins — model-dependent,
see §2); **turned Ra 1.6: −4.3 / −4.3 / −4.7** (superseded: −8.7 µm with
the marks the right way up, §4.4);
100 µm speck on the window over the edge, present in the flat: +0.2 / +0.4 / −0.3;
**arrived after the flat: +5.1 / +6.5 / +4.1** and not flagged by the runtime.

**Estimator: threshold vs fitted ESF, sub-pixel phase, bias.** Stationary edge moved
through one pixel in 1/8 px steps (8 frames per step): output − truth spans 0.41 µm
(`fit`), 0.93 µm (`thr`), 1.17 µm (`tpl`) peak-to-peak, including ≈ ±0.1 µm noise per
step (prediction). The threshold's pixel-phase ripple is the known sampling bias of
linear interpolation (ISO 12233:2017 discusses the same for slanted-edge methods).
Absolute bias of the 50 % point (2.46 µm into the bright side, §4.1) and of the erf
model are removed by the side-bias and polynomial terms of the calibration; they
re-appear only where the ESF changes (wire, defocus, matte vs polished).
Repeatability per frame: §9.


### 7.1 The same test on TLS-2e

`calib_frozen_b1_tls2.png`, `out/calib_b1_tls2.json`. Build 1, set A, degree 5, all ten pins
kept (the Ø100 master too). D error in µm, one edge, `fit`:

| Condition | TLS-1 | TLS-2e |
|---|---|---|
| Ø0.5–80 | ≤ 0.43 | ≤ 0.32 |
| Ø90 / Ø100 | +10.4 / +62 (outside the field) | **0.00 / +0.18** |
| Ø0.1 wire, `fit` / `tpl` | −6.3 / +0.7 | −5.2 / −1.6 |
| axis at Y −0.5 / +0.5 mm | +1.9 / −1.7 | +2.3 / −2.5 |
| axis at Y −2 / +2 mm | +7.2 / −7.0 | +9.1 / −9.2 |
| head +1 K / +3 K, one edge | −6.3 / −19.6 | −6.2 / −18.6 |
| head +3 K, two edges | +0.01 | −0.04 |
| aluminium / matte steel, Ø20 | +0.2 / −3.2 | +0.3 / −1.7 |
| turned Ra 1.6, Ø20 | −8.7 | −8.7 |
| 100 µm speck, in the flat / after it | +0.2 / +5.1 | +0.3 / +3.8 |

## 8. Datum analysis (task 8)

`datum.png`, `sim/e2e/out/datum.json`. D = 2·(X_edge − X_c); 1 µm of X_c error is
2 µm of D.

**What moves X_c (predictions with the assumed machine/head values):**

| Source | Size | Effect on a one-edge D |
|---|---|---|
| Head temperature (optics traced −2.7…−2.9 µm/K, sensor mount +1.0, bracket −1.4) | −3.2 µm/K on X (also measured in the rendered MC: −3.2 to −3.4) | **−6.4 µm/K**; at the assumed 1 K/h ambient drift: −6.4 µm after 1 h |
| Headstock warm-up (10 µm, τ 30 min) | calibrated cold: −24 µm after 1 h; after 30 min: −13; after 4 h: residual creep | as listed, frozen X_c |
| Carriage straightness 10 µm/300 mm | X_c(z) | up to 20 µm (95th percentile of 20 random machines) |
| Spindle synchronous error motion 1 µm (1×) | θ-periodic | averages out in the θ-mean; enters single frames |
| Asynchronous error motion 0.05 µm, vibration 0.02 µm (assumed) | random | ≤ 0.1 µm on D per frame |

Two-edge measurement (both edges in view) is immune to all of these to first order:
the thermal D change of a 4.5 mm part is 0.08 µm/K (scale only), and the rendered
temperature test (§7) confirms < 0.9 µm at +3 K.

**Strategies (kinematic model, head follows ambient 1 K/h, 2 h after calibration):**

| Strategy | Max \|ΔD\| in 2 h | Notes |
|---|---|---|
| frozen X_c, calibrated cold | 32 µm | headstock warm-up dominates |
| frozen X_c, calibrated after 4 h warm-up | 12.7 µm | head thermal drift dominates |
| re-zero X_c on a datum pin (both edges visible, e.g. Ø4.5 ground pin in a fixed holder at the chuck end, or a small section of the part) every 15 min | **1.5 µm** | costs ≈ 1 s per re-zero (one revolution at 60 r/min) |
| proposed fixed reference blade on the receiver (tracks optics + sensor, not bracket/headstock) | 5.6 µm | needs runtime support (§12) |
| centre temperature coefficient from a 2-K step on the datum pin (rendered MC, improvement C, §9) | see §9 | removes optics + sensor + bracket if the head temperature sensor tracks them |

**Opposite-angle pairs** at the same Z (X_top(θ) + X_top(θ+π))/2 remove eccentricity
and the 1× spindle motion but **not** X_c. They also cancel odd lobing: a 3-lobe part
of ±3 µm reads as a perfect circle with pairs or with two simultaneous opposing edges
(constant-width property, ISO 12181-1 two-point), but the one-edge head with a stable
X_c sees the full 6 µm radial variation (it is a radial, roundness-type measurement).
Rendered: 3-lobe D 20 → θ-mean D error 0.2–0.5 µm, single-frame std 5 µm (§7).

**Simultaneous opposing edges** (second head, or both edges of parts ≤ ~5.5 mm in one
field) make D independent of X_c and of spindle motion, at the price of a second
calibrated scale; the two heads' relative drift replaces the X_c drift. The two-edge
field limit is build-dependent: for build 1 the field starts at X = −3.0 mm (nominal
−4.4), so only D ≤ ~5.5 mm show a clean bottom edge (6 mm: bottom edge at the field end,
flagged; two-edge error −1.9 µm tpl / −6 µm thr).

**Half-revolution pairing in a moving scan**: Z mismatch Δz = v_z·T_rev/2 = 10 µm at
300 r/min and 0.1 mm/s, 50 µm at 0.5 mm/s, 100 µm at 600 r/min and 2 mm/s. On a
cylinder the pair error is the taper slope × Δz (2° taper, Δz 50 µm: 1.7 µm radius);
at a shoulder of height h the pair straddling it is wrong by h, so the excluded zone is
|z − z_s| < Δz/2 + slice/2 (90 µm) + Z blur (~90 µm) ≈ 0.2–0.25 mm. The runtime's
θ-harmonic fit over ≥ ¾ revolution per Z bin is the general form of this (it needs
Δz_bin ≥ 0.75·v_z·T_rev, §10).

**Establishing and monitoring X_c along Z.** Mapping with a rotating ground rod whose
two edges are both in view (Ø4.5, 20 µm bow, 8 stations from z = −150 to −10, one
revolution each, Rust `tpl`): X_c(z) recovered with **0.27 µm rms** (0.54 µm on D);
the rod's own bow is a 1× term and averages out. With the map applied the
straightness term drops from 20 µm to ≈ 0.5 µm (plus the non-repeatable part of the
carriage straightness, not modelled). Monitoring: re-zero on the datum pin (above).
**Fallback**: stop at each Z, one full revolution (stop-and-rotate) — removes pairing
mismatch and runout fit gaps; costs ≈ 0.2–1 s per station.

**What the head measures.** The optical edge is the support function of the section
in the Z slice (projected width, silhouette), i.e. the radial envelope for a round
part; on turned surfaces it sits ≈ 2.6·Ra below the peak envelope (§4.4), so a
micrometer (peak envelope) reads ≈ 5.2·Ra larger on D. On non-round parts the one-edge
θ-mean is the mean support radius, the two-point width is different (odd lobes
invisible). **Unreliable regions** (to be flagged, profile-v1): shoulders and groove
flanks ±0.25 mm (§10), edges within 8 px of the field ends, outside the calibrated u
range (D > 86 mm for calibration set A), contamination, bins with < ¾ revolution.

### 8.1 TLS-2e: centerline from the chuck band

`datum_tls2.png`, `out/datum_tls2.json`: the drift terms are the same as for TLS-1 (head
−6.2 µm/K on D, 12.5 µm in two hours with a frozen centerline, 1.5 µm with a datum pin every
15 min, up to 20 µm from an unmapped carriage; mapping with the rod leaves 0.10 µm rms on D).

TLS-2e does not need the pin: it reads a band on the chuck rim before and after every scan
(`docs/optics/reference-ring.md`, issue #143). A rendered run through the actual runtime
(`study_reference.py`, `out/reference_tls2.json`): the head warms by 3 K in two hours, the
headstock rises, and after 70 min the chuck is taken off and put back.

![Chuck band](../figures/sim/reference_band_tls2.png)

- With the band, the Ø40 rod is within **0.16–0.28 µm** for the whole two hours. With the centerline
  frozen, the error grows to 15.9 µm.
- The old band table on the moved chuck is refused (runout 43 µm off, limit 2 µm). The new table comes from
  the flange, without a gauge pin, and the error does not jump.
- Not in this scene: axis tilt and chuck growth. The kinematic study with both gives
  1.35 µm p95 on a warm machine and 12.5 µm from a cold start.

## 9. Monte Carlo (task 7)

This part is the TLS-1 record; the adopted TLS-2e design is in §9.1.

`mc.png`, `sim/e2e/out/mc.json`. **5 builds (quick level)**, seeds 1–5 of the optics
`cheap_k9` tolerance set; per build: conversion gain 4.1–11.2 µV/e⁻ (full well 54 k–148 k
e⁻), auto exposure 124–364 µs, NA from the stop tolerance, LED/opal spread, falloff,
stray light, PRNU/DSNU maps. Calibrations A (10 pins) and B (20 pins) fitted by the
Rust runtime on the same captures and frozen. Unseen sizes 2, 8, 12.7, 35.5, 50, 75 mm
measured 0, 30 and 60 min after calibration (machine warm 4 h; head follows ambient
1 K/h + N(0, 0.1 K)); one revolution at 120 r/min per reading (63 frames, θ-mean).
90 readings per configuration. 5 builds give pass fractions to about ±20 %
(binomial, 95 %); `--full` runs 30.

| Config | pass \|ΔD\| ≤ 3 µm | rms | p95 \|ΔD\| | build-to-build std (t = 0) | within-build drift rms (60 min) |
|---|---|---|---|---|---|
| A, fit | 48 % | 4.1 µm | 6.9 µm | 0.76 µm | 6.5 µm |
| A, tpl | 46 % | 4.1 µm | 7.0 µm | 0.81 µm (3.8 before #42) | 6.4 µm |
| B (dense), fit | 47 % | 4.1 µm | 7.0 µm | 0.68 µm | 6.5 µm |
| B (dense), tpl | 44 % | 4.1 µm | 7.0 µm | 0.70 µm (1.5 before #42) | 6.4 µm |
| **C = B + centre tempco, fit** | **100 %** | **0.32 µm** | **0.67 µm** | 0.28 µm | 0.37 µm |
| C, tpl | 100 % | 0.32 µm | 0.56 µm | 0.27 µm | 0.38 µm |

**Dominant error: head temperature on the one-edge datum** (−6.4 µm/K on D; drift
−2.5 µm at 30 min, −6 µm at 60 min). Build-to-build spread after calibration is small
(0.7 µm with `fit`); the denser calibration set B changes nothing for `fit` (the
optics' 1.1 % distortion is well inside a degree-5…8 polynomial on 10 points), and
`tpl` is now on a par with it (0.82 / 0.70 µm, issue #42; it was 3.8 / 1.5 µm). **Improvement implemented and re-run (before → after):** a centre
temperature coefficient measured once per build from a 2-K step on a Ø4.5 datum pin
(midpoint of its two edges; −2.8…−3.5 µm/K measured, model −3.2) and applied with the
head temperature in `aux.csv`: pass fraction 48 % → 100 %, rms 4.1 → 0.32 µm (fit).
This is optimistic: in the model the head temperature sensor reads exactly the
temperature that drives the optics; a 0.1 K sensor lag or gradient leaves 0.6 µm.
Robust alternative with no thermal model: re-zero on the datum pin every 15 min
(§8, ≤ 1.5 µm). **`tpl` hardened (issue #42), before → after:** build-to-build
3.8 → 0.82 µm (A), Ø20 repeatability max 2.4 → 0.50 µm, C p95 2.8 → 0.56 µm. Three
causes, all fixed in the runtime: (1) the calibration's degree choice scored
leave-one-out folds that extrapolate past the end captures, so on two builds it fell
to degree 3 with 4.5 µm residuals; (2) the template was a 0.1-px bin average, and the
uneven subpixel-phase cover of 10 captures (≈ 0.15 px each) left a ripple of ±0.1 in
dE/dd that made the fit lock to phases and fail to converge (it is now a P-spline);
(3) one template for ESF widths of 2.1–2.6 px across the field (samples are now
rescaled to the median width and a per-position width table stretches the template
in use). A focused 11-build study with calibration-condition tests
(`study_tpl.py`, `tpl_builds.png`) gave 3.17 → 0.73 µm for `tpl` (0.48 µm `fit`), the
rest being two builds at Ø75, in the gap after the Ø60 master. **Issue #60:** where the
widest gap between calibration edges is next to an end edge, CV cannot score it, and a
degree-6 map swung by up to 3.8 µm there; the degree is now capped at the smallest one
whose χ²_red is consistent with the observation σ. Focused study: `tpl` 0.73 → 0.48 µm
(max 3.8 → 1.2 µm), `fit` 0.48 → 0.51 µm (max 1.5 → 1.35 µm); this table: A 0.81 / 0.76
µm, B and C unchanged (the cap does not apply to the dense set; applying it everywhere
held B at degree 5 and raised C's p95 to 1.0–1.2 µm, so it was narrowed). `tpl` and
`fit` are now on a par; `fit` stays the default, `tpl` is preferable for sub-resolution
features (§7).

**Static repeatability** (std of independent, unaveraged, stationary diameter
readings; 100 consecutive frames, spindle stopped, warm machine and head, 20 °C, auto
exposure 124–364 µs at 60–80 % of full well, bandwidth = one 8 ms frame; includes
vibration 0.02 µm and asynchronous error motion 0.05 µm):

| Reading | median over builds | max | pass ≤ 0.5 µm |
|---|---|---|---|
| D = 2·X_top, Ø20, `fit` | 0.50 µm | 0.66 µm | 3 of 5 builds |
| D = 2·X_top, Ø20, `tpl` (A) | 0.45 µm | 0.50 µm | 5 of 5 (before #42: 0.31 / 2.4 µm, 3 of 5) |
| D = X_top − X_bot, Ø4.5 two edges, `tpl` (A) | 0.30 µm | 0.34 µm | 5 of 5 (before #42: max 1.39 µm) |
| D = X_top − X_bot, Ø4.5 two edges, `fit` | 0.31 µm | 0.38 µm | 5 of 5 |

The one-edge repeatability scales with 1/√(full well): builds with 54 k and 66 k e⁻
(conversion gain 11.2 and 9.1 µV/e⁻) fail, those with ≥ 100 k e⁻ pass. **Averaged
performance** (`tpl`, B, Ø20, median build): 0.47 µm single frame → 0.22 µm (5 frames,
40 ms) → 0.12 µm (25 frames, 0.2 s) → 0.07 µm (50 frames, 0.4 s), close to 1/√N.

### 9.1 TLS-2e, 30 builds

`mc_tls2.png`, `sim/e2e/out/mc_tls2.json`; same method with `params/tls2.yaml`, seeds 1–30,
540 readings per configuration. All numbers are simulation (prediction).

| Config | pass \|ΔD\| ≤ 3 µm | rms | p95 \|ΔD\| | build-to-build std (t = 0) | within-build drift rms (60 min) |
|---|---|---|---|---|---|
| A, fit | 49 % | 4.04 µm | 6.94 µm | 0.55 µm | 6.12 µm |
| A, tpl | 50 % | 4.03 µm | 6.92 µm | 0.54 µm | 6.11 µm |
| B (dense), fit | 50 % | 4.04 µm | 6.94 µm | 0.54 µm | 6.12 µm |
| B (dense), tpl | 50 % | 4.03 µm | 6.95 µm | 0.53 µm | 6.11 µm |
| **C = B + centre tempco, fit** | **100 %** | **0.18 µm** | **0.38 µm** | 0.14 µm | 0.19 µm |
| C, tpl | 100 % | 0.14 µm | 0.29 µm | 0.09 µm | 0.16 µm |

| Single-frame repeatability | median over builds | max | pass ≤ 0.5 µm |
|---|---|---|---|
| D = 2·X_top, Ø20, `fit` (A) | 0.41 µm | 0.60 µm | 27 of 30 builds |
| D = 2·X_top, Ø20, `tpl` (A) | 0.38 µm | 0.49 µm | 30 of 30 |
| D = X_top − X_bot, Ø4.5, `fit` (A) | 0.27 µm | 0.37 µm | 30 of 30 |
| D = X_top − X_bot, Ø4.5, `tpl` (A) | 0.26 µm | 0.35 µm | 30 of 30 |

Run again on 2026-12-26 with parameters 1.2.0 (issue #169). With the lenses of 1.1.0
(`out/mc_tls2_v1.1.0.json`) C, fit was 0.15 µm rms and 0.30 µm p95, C, tpl 0.10 and 0.19 µm, and 27 of 30 builds
repeated within 0.5 µm. The exposure is 0.17–0.84 ms. An earlier run of 12 builds with 1.2.0
(`docs/optics/cheap-lenses.md`) gave 0.19 µm rms and 0.40 µm p95: the same optics, but other random noise.

The conclusion of TLS-1 stands: without thermal compensation the head temperature moves the
one-edge datum by about 6 µm on D in an hour and the target is missed; the measured centre
coefficient (−2.86…−3.11 µm/K) removes it. Limits of this run:

- 30 of 30 good builds show that at least 90 % of builds pass (one-sided 95 % binomial
  bound), within this model.
- C is optimistic, as for TLS-1: the simulated sensor reads exactly the temperature that
  drives the optics (0.1 K of lag or gradient leaves 0.6 µm on D), and calibration pins
  carry no certificate error.
- L1 ripple and wavy windows or mirrors are not in the model (§4.6, §4.7, §6); ghosts
  are not either, but add under 0.5 µm (§4.6).
- The run uses the exact thick-cylinder bias of §4.3. The first 12-build run with the old
  extrapolation gave the same picture (C: 0.15 µm rms, p95 0.28 µm).

## 10. Speed (task 9)

`profiles.png`, `speed.png`, `sim/e2e/out/profile.json`. Z traverses rendered with the
X-coherent / Z-incoherent silhouette model (§2), Rust `replay` → `profile` (Δz bins,
θ-harmonic fit per bin, shoulder detection), compared with the true radius per bin.
300 r/min, 0.5 mm/s, Δz = 0.1 mm unless stated.

| Part | D error rms / max, unflagged bins ≥ 0.25 mm from features | Unflagged bins | Feature result |
|---|---|---|---|
| stepped shaft Ø20 → Ø14 at z = −8 | 1.26 / 2.0 µm | 92 % | shoulder found at z = −8.05/−7.95 and flagged; no unflagged bin wrong by > 3 µm |
| narrow groove 0.3 × 0.3 mm | 0.61 / 1.0 µm | 85 % | floor read 299.7 µm deep (true 300); flanks flagged |
| groove 1.0 × 0.3 mm | 0.57 / 1.0 µm | 80 % | floor 299.7 µm; flanks flagged |
| taper 2° half angle | 0.51 / 1.1 µm | 97 % | — |

(The stepped shaft's Ø14 section uses the ESF defocus of the Ø20 section — a sim
shortcut worth ≈ 1 µm.)

**Optical axial resolution and Z spacing.** Z response = field-mask slice 180 µm (90 µm
slot / |m| 0.50) ⊗ incoherent Z line spread of the pupil (FWHM 0.886·λ/(2·NA) =
78 µm) ≈ 0.19 mm FWHM. Frame spacing v_z/125 Hz = 8 µm at 1 mm/s: sampling is never
the limit below 11 mm/s (Nyquist of the slice). **Minimum groove width with a fully
resolved floor ≈ slice + blur ≈ 0.26 mm** (0.3 mm resolved in the scan; narrower
grooves read shallow, as a contact stylus of 0.26 mm width would). With the 50 µm
razor-blade / Edmund slit option the slice is 100 µm and the limit ≈ 0.18 mm.
**Shoulder error**: bins within ≈ ±0.15 mm of a shoulder (half slice + half blur +
bin) mix both radii and are flagged by the runtime; the excluded zone used here is
±0.25 mm. The pairing mismatch (§8) adds v_z·T_rev/2 (50 µm at the operating point).

**Speed vs accuracy** (groove 1.0 × 0.3 on Ø20; bin Δz grown to keep ≥ ¾ revolution
per bin, the runtime's run-out fit condition):

| v_z (mm/s) | 300 r/min: Δz, D rms, unflagged | 600 r/min: Δz, D rms, unflagged |
|---|---|---|
| 0.25 | 0.1 mm, 0.54 µm, 85 % | 0.1 mm, 0.57 µm, 85 % |
| 1.0 | 0.3 mm, 0.63 µm, 50 % | 0.2 mm, 0.51 µm, 81 % |
| 3.0 | 0.8 mm, — (all bins flagged), 0 % | 0.4 mm, 0.71 µm, 36 % |

Accuracy per unflagged bin stays ≈ 0.5–0.7 µm (it is set by calibration and drift,
not by frame noise once ≥ 20 frames fall in a bin); what speed costs is Z resolution of
the profile (Δz ≥ 0.75·v_z·60/rpm) and the fraction of usable bins near features.

**Worked operating point (prediction):** 600 r/min (the part must allow it), v_z =
1 mm/s, Δz = 0.2 mm (≥ ¾ rev per bin = 25 frames at 125 Hz → σ_bin ≈ 0.4/√25 ≈
0.1 µm from frame noise), pairing mismatch 50 µm. A 100 mm long part takes 100 s;
at 1 K/h ambient drift the head moves ≈ 0.03 K during the scan → 0.2 µm on a
one-edge D (re-zero before the scan). For profiles that must resolve 0.3 mm grooves
use 0.25 mm/s at Δz = 0.1 mm (400 s per 100 mm) or stop-and-rotate at the features.

### 10.1 TLS-2e

`profiles_tls2.png`, `speed_tls2.png`, `out/profile_tls2.json`; same parts and speeds.
D error rms / max on unflagged bins: stepped shaft 0.11 / 0.25 µm, 0.3 mm groove
0.11 / 0.21, 1 mm groove 0.10 / 0.22, 2° taper 0.14 / 0.31. The share of unflagged bins and
the speed limits are as above, the error at every speed is 0.07–0.12 µm rms.

### 10.2 Two scans of a long shaft (issue #191)

`join_tls2.png`, `out/join_tls2.json`, `python3 -m sim.e2e.study_join` (2 min). A 171 mm shaft
(Ø14, Ø20, Ø16, shoulders at 40 and 121 mm) is scanned to 151 mm from the jaws, turned around,
clamped 25 µm off centre with a tilt of 0.1 µm/mm, scanned again and joined by `intuiscan join`.
TLS-2e build 1, 1 mm/s, 604 rpm.

| Slide | Offset error | D error rms / max, unflagged | Second minus first scan: mean / max |
|---|---|---|---|
| mapped (perfectly, *assumed*) | 1.5 µm | 0.13 / 0.40 µm | −0.04 / −0.56 µm |
| 10 µm/300 mm, not mapped | 3.7 µm | **4.9 / 7.4 µm** | −0.02 / −3.8 µm |

With a mapped slide the joined profile is as good as a single scan (§10.1: 0.10–0.14 µm rms) and
within the 3 µm target. Without the map it is not, and the mean difference of the two scans does
not show it: the slide error that is symmetric about the middle of the shared stretch is in both
scans. The slope and the largest difference show the rest. One build, one shaft; the tilt and
the eccentricity are recovered (9.9 µm per 100 mm, 49 µm run-out at the free end, which includes
the spindle's own error).

### 10.3 A 200 mm shaft from two places of the scanner (IntuiLATHE issue #164)

`extend_tls2.png`, `out/extend_tls2.json`, `python3 -m sim.e2e.study_extend` (4 min). A shaft that
stands 200 mm out of the jaws (Ø14, Ø20, Ø24) stays clamped. The scanner sees 150.5 mm from its
normal place, is pushed 49.5 mm and sees the rest, 40 mm of it for the second time; at its second
stop it sits 30 µm higher and 50 µm off (*assumed*). Joined by `intuiscan extend`, same build and
speed as in §10.2.

| Slide | Stop error | D error rms / max, unflagged |
|---|---|---|
| mapped (perfectly, *assumed*) | 5 µm | 0.13 / 0.44 µm |
| 10 µm/300 mm, not mapped | 5 µm | 2.5 / **4.9 µm** |

The 30 µm are found to 0.03 µm with a mapped slide, to 0.4 µm without. Without the map the largest
error is over the 3 µm target.

### 10.4 Positions of faces along Z (issue #212)

`sim/e2e/study_faces.py`, three builds, five shoulders and one part end each, at 0.5 mm/s (a frame every 4 µm).
The faces come out within 6 µm of the true ones, at steps from 0.05 to 15 mm of radius and with a
0.5 mm chamfer. The stated uncertainty is ±52 µm (k = 2), because it also allows for a slice that is not lit
evenly. The simulation lights it evenly and has an exact Z axis and a square beam, so it does not test
those bounds. The part's end was 35 µm off at first: the edge is lost at a contrast of 0.64, before the middle of
the slice. Now the contrast is drawn on to one half.

![found faces against true faces](../figures/sim/faces_tls2.png)

### 10.5 Roundness without the spindle's error (issue #213)

`sim/e2e/study_roundness.py`, one build, one section Ø20 read three times with the part turned in the chuck. Given: a part
with 4.45 µm and a spindle with 2.75 µm of repeating error (peak to valley). Single readings show 3.6 to 5.6 µm,
depending on how the two add up. Turned by 0°, 20° and 320° the part comes out at 4.51 µm and the spindle at 2.85 µm; the
part's curve is right within 0.11 µm. Turned by 180° only, every even undulation is lost, the oval included.

![part and spindle separated](../figures/sim/roundness_tls2.png)

### 10.6 Against a published test of a laser micrometer (issue #211)

Valiño, Wdowik, Misiura and Zapico measured a smooth steel shaft of 4 mm with a Keyence LS-7070 on the turret of a CNC lathe
(Procedia Manufacturing 13 (2017) 534–541, [doi](https://doi.org/10.1016/j.promfg.2017.09.080)). `sim/e2e/study_micrometer.py`
simulates our scanner on a perfectly round Ø4 shaft, three builds, with their number of readings: one per degree, 2.28 turns, 5 repeats.

| Ø4 shaft, two edges | Laser micrometer, **measured** | Our scanner, **predicted** |
|---|---|---|
| Spread of one reading of D (1 σ) | ±0.1 µm (maker: ±0.2 µm at 2 σ, Table 1) | 0.25 to 0.35 µm |
| Spread of D over 5 repeats, 95 % of the places | at most 0.9 µm, turned by the spindle (§3.1) | 0.37 to 0.52 µm |
| (Dmax − Dmin)/2, 95 % of their places | at most 0.4 µm (§3.2) | 0.77 to 1.11 µm |
| Error of size | not given for the shaft; U = 3.17 µm (k = 2) after calibration (§2.2) | −0.09 to +0.36 µm |

**One frame of ours is 2.5 to 3.5 times noisier than one reading of theirs.** So a round shaft looks about twice as unround
as theirs did. Averaging helps: with groups of 8 frames the value falls to 0.21 to 0.35 µm. That is slightly flattering,
because a range over 103 groups is smaller than one over 821 readings. With 8 frames at each of the 821 angles it should be
0.27 to 0.39 µm (one-frame value divided by √8, not simulated) and take 53 s per place, against their 0.8 s.

![apparent roundness against frames averaged](../figures/sim/micrometer_tls2.png)

**This is not a proof of our accuracy.** The two differ in principle and in what the numbers hold:

- They have a parallel beam from a green LED, a telecentric receiver and up to 2400 readings per second. We have 125 frames per second.
- They always see both edges. We do so only on thin parts. On thicker ones we see one edge and need the spindle axis, so its error enters D.
- Their numbers are measured and hold the real shaft's form, the lathe's repeatability and dirt. Ours hold only the errors that the simulation knows.
  The smaller spread over repeats is therefore not an advantage of our scanner.
- (Dmax − Dmin)/2 of a diameter over two edges does not see shapes with an odd number of lobes.
- The paper gives no reference diameter for the shaft, so its test says nothing about our error of size.
- The Ø6 grinding zone was not simulated. Its readings (2.1 to 11 µm of spread) come from the grains, which our model does not have.

## 11. Targets

| Target (spec §1) | Predicted | Evidence | Uncertainty of the prediction | Remaining physical test | Status |
|---|---|---|---|---|---|
| Absolute D error ≤ 3 µm, bench, polished steel, calibrated range | TLS-2e: 0.18 µm rms, p95 0.38 µm, 100 % of 540 readings **with** the centre tempco (C); **49 % pass, rms 4.0 µm without** thermal compensation over 1 h (TLS-1: 0.32, 0.67, 48 %) | §9.1, mc_tls2.json (30 builds); §9, mc.json (5 builds) | 30 builds: at least 90 % of builds pass (95 %); thermal model linear, ideal temperature sensor; L1 mid-spatial error not included (+0.6 µm rms radius per 5 nm rms, §6) | T1 thermal step test of the head; T3 L1 field scan | TLS-2e: pass with the chuck band before every scan (§8.1), thermal compensation or a re-zero every 15 min; **shortfall without** |
| Static repeatability ≤ 0.5 µm (single frame, stationary) | TLS-2e, `fit`: one edge Ø20 0.41 µm median, 0.60 max (27/30 builds pass); two edges Ø4.5 0.27 µm (30/30). TLS-1: 0.50 / 0.66 (3/5), 0.31 (5/5) | §9.1, §9, §5 | depends on the unmeasured full well (54 k–210 k e⁻); vibration and async error motion assumed | T2 photon-transfer measurement of the TCD1304 (EMVA 1288); vibration on the real lathe | **marginal / shortfall** for low-full-well sensors; averaging 5 frames (40 ms) → 0.31 µm |
| Diameter range 0.1–100 mm | 0.1 mm wire +0.7 µm (`tpl`), −6 µm (`fit`); 0.5–80 mm ≤ 0.43 µm (`fit`); 90 mm −8…+10 µm; 100 mm not calibratable on build 1 | §7 | field end is build-dependent | — | TLS-1: **shortfall above ≈ 86 mm** on builds whose field ends near X 50. **TLS-2e: pass**, 0.1 mm wire −1.6 µm (`tpl`), Ø90–98 ≤ 0.8 µm (3 builds), Ø100 master kept on 30 of 30 builds (issue #5, `study_field_end.py`) |
| Recover an unknown stock envelope in one Z traverse, no CAD | stepped shaft, 0.3 mm groove, 2° taper: TLS-2e 0.10–0.14 µm rms, TLS-1 0.5–1.3 µm rms on unflagged bins, shoulders flagged, no unflagged bin > 3 µm | §10 | Z-incoherent silhouette approximation; straightness must be mapped (else up to 20 µm) | T4 traverse on a stepped master | pass on the bench model **if X_c(z) is mapped** |
| Unseen depths | TLS-2e, worst diameter, centerline read on the band: 9.9 µm per mm on 95 % of builds (TLS-1, Ø4.5 on build 1: 3.5 µm per mm) | §4.2 | telecentricity of the traced build | T5 depth sweep | head-to-axis Y must stay within ±0.1 mm of the calibration |
| Unseen temperatures | −6.4 µm/K one edge; < 1 µm at +3 K two edges | §7, §8 | thermal model of the optics workstream | T1 | needs compensation |
| Reflective vs matte, Al vs steel, turned | Al −0.4…+0.4 µm; matte −2.9 µm; turned Ra 0.4 / 0.8 / 1.6 −2.4 / −4.6 / −8.7 µm (mean line, not envelope) | §4.3–4.4, §7 | metal constants unverified; matte = thin screen assumed | T6 matte/turned/Al samples vs CMM | systematic offsets **beyond 3 µm for matte and turned surfaces**; defined as the optical silhouette (docs/formats/edges-v1.md), offset to a micrometer reported with `--surface-ra` |
| Contamination, windows | speck in the flat ≤ 0.6 µm; speck after the flat 4–7 µm, not flagged; film: prism d(n−1)h′ (2.4 µm per 0.1 µm bump) | §4.5, §7 | | T7 dust test | **gap**: needs in-measurement contamination check; dry only |
| Light at ~125 Hz | TLS-2e 0.17–1.6 ms of 8 ms, 4.9× margin (§5.1); TLS-1 0.11–1.1 ms, ≥ 7× | §5 | diffuser and mirror transmission assumed | T2 | pass |
| 12-bit, 745 codes | no measurable loss at ≥ 50 % of full well | §5 | | T2 | pass (gain stage optional) |

## 12. Gaps and bugs found

To be filed as GitHub issues (each with the figure named):

1. **Runtime — contamination flag rejects good edges.** `CONTAMINATION_REL = 5 %` on
   the flat's deviation from a 31-px median fires on PRNU (3 % rms → ~10 % of pixels);
   calibration keeps only `flags == 0` edges, so with PRNU 3 % only 3 of 10 pins
   survived and the map fell to degree 1 (±100 µm). The flat-field already corrects
   PRNU; flag only spatially extended dips (≥ 3 px) or deviations far beyond the
   measured PRNU, and let calibration accept bit-6 edges with a warning. (The sim runs
   at PRNU 1 % as a workaround.)
2. **Runtime — no-flat path finds spurious edges** (flags 20, contrast > 1) at
   u ≈ 3370–3460 on a uniform simulated frame (`study_sensor.py`, PRNU part). Fixed for lit frames (issue #8) and
   for frames that are partly or wholly dark (issue #204: over 100 false edges in a frame, now only the
   real one, 0.01 px from its place with a flat; `runtime/no_flat.png`).
3. **Runtime — reported `sigma_um` ≈ 2× the observed frame-to-frame std** (`fit`,
   χ² scaling with ESF model mismatch).
4. **Runtime — field-end rejection loses the upper calibration master.** Edges within
   8 px of the field end (bit 3) are dropped; the Ø100 master (X = 50) is lost on
   builds whose field ends at X ≈ 50, leaving the calibrated range at D ≤ 86 mm and
   D = 90 mm wrong by 8–10 µm (flag bit 5 is set but the profile still uses it).
   Solved by the TLS-2e field (issue #5, `field_end.png`, `out/field_end.json`): the Ø100
   edge lies 65 px or more inside the field on 30 toleranced builds (median 195 px; 41 and 175 with the lenses of 1.1.0),
   against 25 of 30 builds beyond the 8 px limit for TLS-1. The runtime rule stays.
5. **Runtime — no thermal compensation in calib-v1.** Temperatures are recorded but not
   used; one-edge D drifts −6.4 µm/K. Add the centre temperature coefficient (§9, C)
   and/or a scheduled re-zero on a datum pin.
6. **Runtime — speck arriving after the flat is not detected** (4–7 µm bias, no flag);
   compare the open-beam pixels of each measurement frame with the flat.
7. **Runtime — `tpl` template robustness** (fixed, issue #42): build-to-build spread was
   3.8 µm (A) vs 0.7 µm for `fit`, repeatability up to 2.4 µm on one build; now 0.82 µm
   and ≤ 0.50 µm (§9). The Ø75 gap of set A that remained is fixed too (issue #60).
8. **Runtime/CLI — no `--max-edges` option**: a fixed reference blade in the field
   (proposed) adds an edge and trips bit 4 on small pins; the flat must also mask pixels
   that are dark in the flat.
9. **Optics — field curvature**: traced `defocus_obj_mm` runs from −12 to +25 mm
   across the field (0.2 waves); harmless for the edge position (≤ 0.05 µm) but the ESF
   width varies across the field (2.1–2.6 px); the template now carries a per-position
   width table for it (issue #42).
10. **Optics/spec — two-edge range is build-dependent**: build 1's field starts at
    X = −3.0 mm (nominal −4.4), so only D ≤ ~5.5 mm show a clean bottom edge, not 8.8.
11. **Optics — L1 / window mid-spatial-frequency form** (0.5–5 mm periods) is a
    first-order error term (0.7 µm rms radius per 5 nm rms and surface, §6.1); needs a measurement (T3)
    and possibly a dense field calibration (knife edge stepped across the field).
12. **Sim — 2-D Abbe image cannot converge** with affordable source sampling (8 per
    axis gave a 4 µm bias); replaced by the separable X-coherent/Z-incoherent model;
    corner diffraction at shoulders is approximate.
13. **Sim — thick-object bias above D = 3 mm was extrapolated** (fixed, issue #16: exact up to
    100 mm, §4.3).
14. **Sim — the stepped-shaft table uses one defocus for both diameters** (≈ 1 µm).
15. **Machine — carriage straightness** (10 µm/300 mm assumed) gives 20 µm on D unless
    X_c(z) is mapped (rod mapping: 0.27 µm rms demonstrated in simulation).
16. **Sensor — full well / conversion gain unknown**; repeatability depends on it
    (photon-transfer test T2).

**Remaining physical tests** (none done; no hardware exists): T1 head thermal step
(±2 K) with a datum pin; T2 TCD1304 photon transfer + dark (EMVA 1288); T3 L1 and window
form in the 0.5–5 mm band (Foucault/Ronchi or a stepped knife-edge field scan); T4
stepped master traverse; T5 depth sweep of a pin ±2 mm; T6 matte / turned / aluminium
samples against a CMM or micrometer; T7 dust on the window before and after the flat.

**Proposed parameter changes** (optics owns `params/tls1.yaml`; only the
`simulation:` section was added by this workstream):
- `receiver.field_X_mm`: extend the top end to ≥ 52 mm (or the optical axis by +1 mm)
  so that a Ø100 master stays > 8 px from the field end on all builds; trade-off: the
  two-edge range shrinks by the same amount.
- `sensor.conversion_uV_per_e` (new): 5 [2.9, 12] calculated, full well 50 k–210 k e⁻;
  replace by the measured value (T2).
- `source.radiant_flux_mW` is ample: exposure 0.11–1.1 ms; the LED can run at lower
  current (less heat in the head).
- `mechanics`: add `head_temperature_coefficient_um_per_K` = −3.2 (calculated, one edge,
  X) and a head temperature control or compensation requirement.
- `machine`: add `spindle_async_error_motion_um` (0.05 assumed) — unverified, a hobby
  spindle may be 10× worse, which would dominate single-frame repeatability.
- `receiver.field_mask_slot_um` 90: Z slice 180 µm resolves 0.26 mm grooves; keep.

## 13. Files

- Code: `sim/e2e/` — `imaging.py` (edge optics), `sensor.py`, `scenes.py` (parts, machine,
  builds, raw-v1 writer), `optics_model.py` (adapter to `sim/optics`), `campaign.py`
  (calibration sets, scoring), `pipeline.py` (Rust CLI / bridge), `study_*.py`,
  `run_all.py`, `rust_bridge/` (fallback driver over intuiscan-core), `ref_estimator.py`
  (Python cross-check only), `tests/`.
- Numbers: `sim/e2e/out/{imaging,thick_bias,l1,sensor,calib_b1,datum,profile,mc,stray,ptc,surface,field_end,transfer}.json`,
  TLS-2e: `*_tls2.json`.
- Figures: `docs/figures/sim/*.png` (all labelled "simulation (prediction)").
- Example captures (raw-v1, 448 kB): `sim/e2e/examples/build1/` — dark/flat (8 frames
  each), `pin20` and `wire0.1` (16 frames, 120 r/min, with `truth.json`) and the frozen
  `calib.json` of build 1. `intuiscan replay sim/e2e/examples/build1/pin20 --out e.csv
  --calib sim/e2e/examples/build1/calib.json` reproduces D = 20 mm within 2 µm (16
  frames cover only a quarter revolution, so the 1 µm run-out is not averaged out).
