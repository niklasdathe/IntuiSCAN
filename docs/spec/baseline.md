# IntuiSCAN TLS-1 — working baseline for all workstreams (v0.1, 2026-12-20)

This file is the shared starting point for the optics, simulation, runtime, CAD and
sourcing work. The single source of numbers is `params/tls1.yaml`; this text explains
them. When a workstream changes a number, it changes it in `params/tls1.yaml`
(bump `version`) and says why in its report.

## 1. Task (owner's governing spec, summarised)

- Measure the visible external profile of turned parts between cuts. First a clean, dry
  bench setup; lathe effects assessed separately. Tool inspection and automatic
  compensation are future work.
- Preferred: a head on the Z carriage (saddle) that measures ONE radial edge,
  independently of the X cross-slide, and recovers an unknown stock envelope in one Z
  traverse without nominal CAD.
- Workpiece diameter range 0.1–100 mm. Targets (engineering goals): absolute diameter
  error ≤ 3 µm; static repeatability ≤ 0.5 µm = standard deviation of independent,
  unaveraged, stationary diameter readings (document sample count, warm-up,
  temperature, exposure, bandwidth). Averaged performance reported separately with
  its latency.
- Compare (same clearance, field, speed, error assumptions):
  1. LED + stencil slit + collimator + bare line sensor (low-cost control),
  2. same source + affordable non-telecentric imaging receiver with calibrated
     perspective correction,
  3. object-space telecentric receiver from accessible / home-made optics.
  Choose an imaging receiver for the main build.
- Source slit = laser-cut stainless solder-paste stencil (supplier limits verified).
- Lowest one-off cost delivered to Germany. No orders placed.
- Simulate the whole chain: synthetic raw sensor readings from known geometry → the
  actual edge estimator and calibration pipeline (no ground truth exposed) → errors.
  Calibration fitted on one set of sizes/positions, frozen, tested on unseen sizes,
  depths, positions, temperatures, geometries (round pin, stepped shaft, narrow groove,
  taper, eccentric shaft). Reflective surfaces, contamination, windows. Monte Carlo
  separating build-to-build variation, drift within one build, frame-to-frame noise.
  Convergence checks and at least one independent analytic check.

## 2. Coordinates (owner's definitions)

- `X` = physical radial displacement of the measured edge from the spindle axis
  (radius, mm, + away from the axis). The lathe's diameter-mode X (G7) is `2·X`.
- `Z` = along the spindle (ISO 841: + away from the chuck, towards the tailstock).
- `Y` = along the optical path, from transmitter to receiver. The object plane `Y = 0`
  contains the spindle axis; the silhouette edge of a round part under collimated
  light lies in this plane whatever its diameter.
- `θ` = spindle angle from the spindle encoder.
- The head looks along machine X (front → back, horizontal beam); the measured edge is
  the TOP silhouette edge, physical radial direction = machine vertical. (CAD
  workstream may propose another orientation; justify it.)

## 3. Working architecture (to be confirmed or replaced by the comparison)

Bi-telecentric (object- and image-space telecentric) receiver, demagnifying onto a
3648-pixel TCD1304DG line CCD. Collimated LED transmitter with a stencil source
aperture. One edge, field crossing the spindle axis by a few mm so that small parts
(≤ ~8 mm) show both edges and give the centerline directly.

```
LED → diffuser → stencil source aperture (at f_T) → collimator CL → | object plane Y=0 | →
window → L1 (f1) → stencil stop at common focus (aperture stop, Fourier plane) →
L2 (f2) → field-mask slot (stencil) → TCD1304 at back focus of L2
```

- magnification m = −f2/f1 = −0.5 (f1 = 150, f2 = 75; catalog-type focal lengths)
- field on the object: 3648 × 8 µm / 0.5 = 58.4 mm, placed X ∈ [−4.2, +54.2] mm
  (optical axis at X = 25.0); object pixel 16 µm
- NA_obj = 0.003 (stop 0.9 mm square at f1 = 150) — to be optimised in 0.0015–0.006
- illumination fill σ = NA_ill/NA_obj ≈ 1.5 (source aperture ≈ 2·σ·NA·f_T)
- field-mask slot over the pixel row 50 µm tall → object Z slice ≈ 0.1 mm
- receiver lenses: cheap commodity K9 (BK7-equivalent) singlets are the baseline
  candidate because PMMA/epoxy focal length moves ~ +290 ppm/K (dn/dT ≈ −1.1e-4/K,
  α ≈ 70e-6/K) — verify this claim and quantify; cast / SLA / PMMA lenses stay as
  options with their penalty and process coupon.
- Key insight to verify: the stop sits in the Fourier plane of L1, so surface ripple
  of L1 with spatial period p diffracts by λ/p; ripple with λ/p ≫ NA is filtered out
  (light loss only), low-order form error is static distortion (calibrated), and only a
  mid-frequency band (λ/p ≲ NA, footprint-size) blurs or biases edges. This decides
  whether a printed/cast L1 is acceptable.

## 4. Datum problem (one-edge head)

`D = 2·(X_edge − X_c)` with `X_c(z, t)` the spindle centerline in head coordinates.
1.5 µm centerline error uses the entire 3 µm budget. Workstreams must quantify:
calibrated centerline (gauge pin, both edges visible near the axis), opposite-angle
readings at the same Z (removes eccentricity/runout, NOT the centerline), simultaneous
opposing edges (second head or two-edge field), carriage straightness along Z,
headstock thermal drift, pairing samples half a revolution apart in a moving scan
(Z mismatch = v_z·T_rev/2, error at a shoulder), and the fallback (stop-and-rotate).

## 5. Machine (what actually exists)

The owner has no physical lathe yet. The reference machine is the virtual ModuLathe v2
(github.com/niklasdathe/linuxcnc-lathe-sim, `configs/modulathe_v2`): X −5..67, Z
−120..280, Ø125 chuck, spindle encoder simulated (STEP model shows a 38 mm encoder on
a GT3 belt, resolution unknown), no Z glass scale (stepper + ball screw). Encoder and
Z-scale capabilities are therefore ASSUMED and must be listed as such; the BOM proposes
real parts.

## 6. Interfaces between workstreams

- Parameters: `params/tls1.yaml` (one versioned set; each value tagged
  measured / sourced / calculated / assumed, uncertain ones with a range).
- Raw capture format v1 (`docs/formats/raw-v1.md`): a directory with `meta.json`,
  `frames.u16` (N × 3694 little-endian u16, TCD1304 incl. dummy pixels) and
  `aux.csv` (frame, t_us, z_counts, theta_counts, exposure_us, led_mA, temp_*).
  The simulation writes it; the Rust runtime reads it.
- Edge output v1 (`docs/formats/edges-v1.md`): CSV/JSON rows
  `frame, z_mm, theta_rad, x_edge_mm, sigma_um, flags`; profile output for IntuiCAM:
  `profile-v1.json` (z, r_mean, r_min, r_max, runout, n, flags).

## 7. Rules (from the owner's repos)

- Every test names an outside reference (`# Reference: …`): standards, closed-form
  results (e.g. Fresnel knife-edge diffraction, incoherent edge-spread of a 1-D pupil,
  paraxial ABCD, Cramér–Rao bound), known implementations, trusted published data.
  Expected values come from the reference, not from running the code. Where none
  exists, say so and keep it a regression test.
- Follow ISO/DIN wherever possible (ISO 841 axes, ISO 10110 optics drawings,
  ISO 3274/21920 roughness, ISO 286 / DIN 2269 gauge pins…); mark unverified values.
- No GPL code copied. No licensed standard text committed. No third-party models or
  photos committed.
- Label every prediction as prediction; never present a simulated number as measured.
