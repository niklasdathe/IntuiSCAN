# IntuiSCAN TLS-mini — optics design (mini-0.1.0, 2026-12-21, issue #18)

All numbers in this document are **predictions** from the models in `sim/optics/`
(real ray trace, closed-form checks) unless labelled otherwise. Labels: **[calc]**
calculated here, **[src]** sourced (catalogue, datasheet; page and date given), **[asm]**
assumed. Nothing here is measured; no TLS-mini hardware exists. Parameter set:
`params/tlsmini.yaml` (mini-0.1.0). TLS-1 (`params/tls1.yaml` 0.2.0, `docs/optics/design.md`)
is unchanged and still reproduces. End-to-end results: `docs/sim/mini-report.md`.

Reproduce:

```
INTUISCAN_PARAMS=params/tlsmini.yaml python3 -m sim.optics.studies.mini all   # sec. 2-5 (10 s)
INTUISCAN_PARAMS=params/tlsmini.yaml python3 -m sim.optics.mc_mini --n 100    # sec. 6 (4 min)
```

## 1. Summary

**One lens type, three pieces: a 1:1 symmetric bi-telecentric 4f relay of N-BK7/K9
double-convex singlets Ø40 f80 (Edmund #33-419 prescription [src]; commodity K9 of the
same prescription [asm]), L2 the mirror image of L1 about a 0.64 mm square stop, the
collimator the same lens.**

```
LED SST-10-G -> ground glass -> stencil source 1.9 (X) x 1.4 (Z) mm at Y = -121.6
 -> collimator DCX D40 f80 (vertex Y = -40) -> window Y = -35..-33
 | object plane Y = 0 (spindle axis) |  window Y = 33..35
 -> L1 DCX D40 f80, vertex Y = 76.87 (= front focal distance)
 -> stop 0.64 x 0.64 mm stencil square at Y = 158.44 (3.30 mm inside the L1 paraxial focus)
 -> L2 DCX D40 f80, mirror of L1 about the stop (vertex Y = 232.01)
 -> field-mask slot 90 um -> TCD1304DG at Y = 317.57 (mirror position of the object)
```

![ray paths](../figures/optics/mini_raypaths.png)

| Quantity | TLS-1 (v0.2) | TLS-mini | Label |
|---|---|---|---|
| lenses | collimator + L1 Ø75 f150, L2 = 2 × Ø50 f150 (4 lenses, 3 types) | 3 × Ø40 f80 DCX (one type) | src / calc |
| lens cost (catalogue, qty 1) | Edmund: 2 × €103 + 2 × ~€60 ≈ €326 | Edmund #33-419: 3 × USD 51 = USD 153; commodity K9 Ø40 ≈ €5–15 each | src (Edmund pages, read 2026-12-20/21) / asm (listings, not checked) |
| magnification | −0.501 | −1.0007 (axis), −0.9973 (field end) | calc |
| object pixel | 16 µm | 8 µm | calc |
| field on the 3648 px | X −4.4 … 51.4 (55.8 mm) | X −3.09 … 26.09 (29.2 mm), axis at X = 11.5 | calc |
| parts | Ø0.1–100, two edges ≤ Ø8.8 | Ø0.1–50 one edge (R25 + 1 mm margin), two edges ≤ Ø6 nominal (Ø5 on the p95 build) | calc |
| receiver length object → sensor, unfolded | 444 mm | 318 mm | calc |
| transmitter length source → object | 220 mm | 122 mm | calc |
| total unfolded span | 664 mm | 439 mm | calc |
| folded (one 45° mirror per arm, sec. 5) | — (two mirrors, CAD) | 205 mm across the bed × ~215 mm along Z | calc |
| distortion (static, calibrated) | 4.4 % pincushion | **14 µm = 0.10 %** at the field end (symmetry) | calc |
| object-space telecentricity | ≤ 2.38 mrad | ≤ 2.72 mrad (pupil SA of the DCX; minimax stop) | calc |
| depth sensitivity (X error per mm of edge depth Y) | ≤ 2.4 µm/mm | ≤ 2.7 µm/mm nominal; p50 4.2 / p95 6.4 µm/mm over cheap builds | calc |
| image-space telecentricity | ≤ 3.6 mrad | ≤ 2.72 mrad (mirror symmetry) | calc |
| NA (object) | 0.003 | 0.004 | calc |
| field curvature vs DOF | 38.6 mm P-V vs ±29 mm | 15.0 mm P-V vs ±16.5 mm; max W020 0.27 wave at the field ends | calc |
| coma (centroid − chief, object space) | — | ≤ 0.11 µm | calc |
| vignetting | none | none (transmission 1.00 over the field, CA 38) | calc |
| thermal scale (uniform, K9, Al rail) | +2.6 ppm/K | −3.0 ppm/K | calc |
| thermal scale (1 K gradient along the arm) | — | −1.8 ppm/K | calc |
| datum (X = 0) drift, PETG holders | −2.7 µm/K (40 mm holders) | −1.7 µm/K (25 mm holders) | calc |
| PMMA lenses instead | +293 ppm/K focal drift | +298 ppm/K scale per K of gradient: rejected | calc |
| calibrated mapping, cheap K9 builds | p95 0.55 µm (X) | p95 0.87 µm (X) with G10 balls (sec. 6) | calc |
| light margin at 125 Hz | ≥ 7× | 3.3× nominal (exposure 0.66 ms of 8 ms) | calc (sim/e2e) |

**What gets cheaper and simpler:** one lens part number for all three positions, no
orientation to get wrong (equiconvex), Ø40 instead of Ø75/Ø50 holders, total optical
span 439 instead of 664 mm, distortion almost gone (the calibration has less to do),
calibration artifacts are bearing balls plus one gauge pin instead of ten certified pins
and masters up to Ø100.

**What is worse (shortfalls):** field 29 mm, so parts above Ø50 are out of range and
two-edge measurement stops at ≈ Ø5 (TLS-1: Ø8.8); depth sensitivity slightly higher
(2.7 vs 2.4 µm/mm nominal); the ±5 % EFL spread of commodity lenses changes the
magnification by up to ±8.6 % when L1 and L2 are bought separately, which moves the
field ends (sec. 6) — **L1 and L2 must come from one batch or be paired by a measured
EFL**; light margin 3.3× instead of 7×.

## 2. Lens choice (task 1)

Candidates, all Ø40 (field 29.2 mm + stop footprint + mount margin; CA 38–39). Edmund
TECHSPEC N-BK7 uncoated double-convex lenses [src, Edmund product pages read
2026-12-21]: #45-167 f60 (R ±60.56, CT 8.80, BFL 57.10), #33-419 f80 (R ±81.3, CT 8.00,
BFL 77.32), #33-406 f100 (R ±101.98, CT 8.00, BFL 97.33); EFL ±1 % at 587.6 nm, centring
< 1′, CA 39, USD 51 (qty 1–9). Edmund lists no Ø40 plano-convex; the PCX candidates are
generic K9 Ø40 lenses [asm]: R = f(n_d − 1), CT = sag at r = 20 + 2.5 mm edge.
Commodity tolerances (owner): EFL ±5 %, centring 5′ [asm].

All at NA 0.004, stop at the minimax-telecentric position, L2 mirrored, sensor at the
mirror position (data `sim/optics/out/mini_lens_study.json`):

| lens (L1 = L2 = collimator) | object→sensor (mm) | max chief angle (mrad) | distortion (µm) | max W020 (waves) | field curv. P-V (mm) | coma (µm) | scale (ppm/K) | datum (µm/K) |
|---|---|---|---|---|---|---|---|---|
| K9 PCX f60, convex out | 240 | 5.16 | 25 | 1.00 | 48.5 | 2.0 | −3.2 | −1.7 |
| K9 PCX f60, convex in | — | rays miss the stop at the field end | | | | | | |
| K9 PCX f75, convex out | 300 | 2.37 | 12 | 0.69 | 35.3 | 0.8 | −3.0 | −1.7 |
| K9 PCX f75, convex in | 283 | 11.9 | 55 | 0.92 | 46.5 | 2.2 | −3.1 | −1.7 |
| K9 PCX f100, convex out | 399 | 0.93 | 5 | 0.46 | 25.6 | 0.3 | −2.9 | −1.7 |
| K9 PCX f100, convex in | 388 | 4.11 | 21 | 0.56 | 26.7 | 0.5 | −2.9 | −1.7 |
| Edmund #45-167 DCX f60 | 236 | 7.11 | 35 | 0.43 | 21.7 | 0.3 | −3.1 | −1.7 |
| **Edmund #33-419 DCX f80** | **318** | **2.72** | **14** | **0.27** | **15.0** | **0.11** | **−3.0** | **−1.7** |
| Edmund #33-406 DCX f100 | 399 | 1.33 | 7 | 0.20 | 11.7 | 0.06 | −2.9 | −1.7 |

![lens choice](../figures/optics/mini_lens_choice.png)

Two aberrations decide it (both calculated):
- **Pupil spherical aberration** sets the object-space telecentricity (and through it
  the X error per mm of depth). It grows as (h/f)², h = 14.6 mm, so short focal lengths
  pay: f60 has 5–7 mrad. Plano-convex with the convex side toward the collimated chief
  bundle (outward) is best (2.37 mrad at f75); convex inward is 4–5× worse.
- **Field curvature / astigmatism** of the imaging bundles: the PCX pair has
  2–3× the field curvature of the DCX pair (35 vs 15 mm P-V at f75/f80), i.e. 0.69
  vs 0.27 wave at the field ends at the symmetric sensor position.

**Choice: DCX f80.** It is the shortest candidate whose field-end defocus stays near the
quarter-wave DOF (0.27 wave) and whose telecentricity (2.7 mrad) matches TLS-1; it is a
sourced catalogue part with a cheap commodity equivalent, and as an equiconvex lens it
cannot be mounted the wrong way round. PCX f75 (convex out) would be 18 mm shorter but
needs the sensor focus-balanced (sec. 3) and must be oriented correctly in all three
positions. f100 halves the depth sensitivity at +81 mm of length; it is the fallback if
the depth test T5 shows the head-to-axis Y error is larger than ±0.3 mm.

## 3. The chosen design over the field (task 2)

![field](../figures/optics/mini_field.png)

- **Distortion (verified to nearly vanish by symmetry):** with the sensor at the mirror
  position, the traced image height differs from −h by at most **14 µm (0.10 %)** at
  the field end [calc]; residual from the pupil aberration (chief rays do not pass
  exactly through the stop centre's conjugate). Moving the sensor 8.1 mm toward L2 to
  balance the field curvature (W020 0.27 → 0.12 wave) would break the symmetry and give
  70 µm (0.48 %) of static distortion; both are calibrated, the symmetric position is
  kept because it is the natural alignment target (best axial focus) and keeps the field
  ends at nominal.
- **Magnification:** −1.0007 at the axis, −0.9973 at the field end [calc].
- **Telecentricity:** object space ≤ 2.72 mrad, image space ≤ 2.72 mrad (equal by
  symmetry) [calc]. X error per mm of edge depth ≤ 2.71 µm/mm nominal.
- **Field curvature vs DOF:** tangential focus −15.0 mm (object space) at the field ends
  vs DOF ±16.5 mm (|W020| ≤ 0.25 wave at NA 0.004); max |W020| 0.27 wave [calc]. The
  50 % edge point is even in defocus (TLS-1 report §4.2: −0.002 µm at ±10 mm), so this
  widens the ESF at the field ends but does not move the edge.
- **Coma:** centroid − chief ray ≤ 0.11 µm [calc] (cancelled by symmetry).
- **Vignetting:** none; all rays of the 0.64 mm stop pass CA 38 over the field
  (transmission 1.00) [calc]. Highest ray at L1/L2 15.2 mm from the axis of the 19 mm CA radius.
- **Lengths:** object → L1 vertex 76.9 mm, L1 → stop 73.6 mm, stop → L2 73.6 mm, L2 →
  sensor 77.6 mm; 318 mm unfolded [calc]. Transmitter: source plane at −121.6 mm.

## 4. NA, source aperture and light (task 1)

| NA | stop (mm) | DOF ±(mm) | max W020 at the field end | relative light | CRLB of the edge (rel.) |
|---|---|---|---|---|---|
| 0.002 | 0.32 | 65.9 | 0.07 | 0.44 | — |
| 0.003 | 0.48 | 29.3 | 0.15 | 1.0 | 1.00 (σ 2) |
| **0.004** | **0.64** | **16.5** | **0.27** | **1.78** | **0.87 (σ 2)** |
| 0.005 | 0.80 | 10.5 | 0.43 | 2.78 | 0.78 (σ 2) |

CRLB = Cramér-Rao bound of the edge position for shot-noise-limited 8 µm pixels on the
partially coherent ESF (`sim/e2e/imaging.knife_esf`), relative to NA 0.003 [calc]. With
8 µm object pixels the ESF (≈ 70 µm 10–90 % at NA 0.004) spans ≈ 9 pixels, so higher NA
helps (σ_x ∝ √(ESF width × pitch)); NA 0.004 is the largest value that keeps the field
ends within ≈ a quarter wave. Edge 50 % offset into the bright side 2.25 µm at σ 2.97
(calibrated, `sim/e2e/out/mini/imaging.json`).

**Source aperture:** identical mirrored lenses give a beam-to-receiver chief-angle
mismatch of 2θ = 5.36 mrad at the field end (as in TLS-1), so the stop is fully lit only
for σ ≥ 1 + 5.36/4 = 2.34 [calc]. Chosen stencil 1.9 (X) × 1.4 (Z) mm → σ_x = 2.97,
σ_z = 2.19, leaving full stop fill for a ±0.2 mm (X) / ±0.3 mm (Z) source decentre
[calc]; plane 3.25 mm inside the collimator back focus (minimax match), signal uniformity
over the field 0.987 [calc]. The source must be centred within ±0.2 mm (beam-angle
nulling with a pin moved in Y, as TLS-1).

**Light:** per pixel 2.2× less than TLS-1 (8 × 200 µm object pixel instead of 16 × 400,
NA² 1.78×): nominal exposure 0.66 ms of the 8 ms frame, 3.3× margin (`sim/e2e/out/mini/sensor.json`) [calc].

## 5. Folds and fit on a desktop lathe

One 45° first-surface mirror per arm, verified in the trace not to change the mapping
(difference < 1e-8 µm, `designs` fold support):
- receiver: mirror 20 mm behind L1 (Y = 105), then stop, L2 and sensor run 213 mm
  parallel to the spindle (Z); mirror ≈ 30 × 42 mm [calc];
- transmitter: mirror between the collimator and the source (Y ≈ −60), source 62 mm along Z.

Head envelope ≈ 205 mm across the bed (Y −80 … +125 incl. the mirrors) × ≈ 215 mm
along Z × ≈ 60 mm in X (Ø40 lenses in holders) [calc, mounts assumed]; TLS-1 needed two
mirrors per arm and a 821 mm long assembly (docs/cad/interference.md). Whether the Z legs
point to the headstock or the tailstock, and the clearance on the virtual ModuLathe v2,
is for the CAD workstream (not checked here).

## 6. Tolerances, Monte Carlo and the cheap calibration set (task 2)

Tolerance set `cheap_k9` (sim/optics/receiver.py, unchanged from TLS-1): EFL ±5 %
uniform per lens (L1 and L2 independent), index ±2e-3, CT ±0.1 mm, centring 5′
(modelled for the DCX as a tilt of the second surface), λ/1–λ/2 low-order form, printed
holder decentre 0.1 mm / tilt 2 mrad, stop and sensor placement; build-time compensators
as TLS-1 (stop at the actual L1 focus, L2 at its actual focal distance from the stop,
sensor focused). 100 builds per case (`sim/optics/out/mini_mc_summary.json`):

**Calibration set** (all positions in the fit are nuisance parameters except the datum):
- datum: one DIN 2269 gauge pin Ø3 with certificate on the spindle axis, both edges in
  view, read 20× (σ_D 0.25 µm [asm]);
- scale and distortion: G10 steel balls Ø3, Ø6, Ø12.7, Ø25.4 carried across the field
  on a strip on the cross-slide (20/20/10/3 positions), both edges of each ball in view,
  only `g(u_top) − g(u_bottom) = D_ball` used. Under collimated light a ball's silhouette
  is its equator; it is found by a Z search (R − √(R² − dz²) < 0.05 µm for dz ≤ 20 µm).
- **Ball grade values [src, transcription UNVERIFIED]:** kugelpompel "Data sheet –
  Dimensional shape accuracy and roughness, DIN 5401", V1.03 (Nov 2021), which restates
  DIN 5401:2002-08 / ISO 3290-1 grades: G10 — diameter variation of a ball 0.25 µm,
  sphericity 0.25 µm, Ra 0.020 µm, lot diameter variation 0.5 µm, sub-gauge interval
  1 µm, sorting gauges −9 … +9 µm. The extracted text lost its column alignment; check
  against ISO 3290-1:2014 Table 1 before relying on it.
- Two cases of ball knowledge: **sub-gauge known** (marked on the box): lot mean within
  ±0.5 µm of nominal + sub-gauge, σ_D ≈ 0.40 µm [calc]; **sub-gauge unknown**: uniform
  ±9 µm, σ_D 5.2 µm [calc].

| case | builds with 2·max|ε| ≤ 1 µm | max |ε| X p50 / p95 (µm) | |ΔD| one edge at R25 p50 / p95 (µm) | field top ≥ 25.2 | field both ends OK (−3.0, 25.2) | m − 1 (std, range) |
|---|---|---|---|---|---|---|
| balls, sub-gauge known | 64 % | 0.43 / 0.87 | 0.42 / 1.55 | 91 % | 56 % | 3.9 %, −8.6 … +8.5 % |
| balls, sub-gauge unknown | 0 % | 4.0 / 9.2 | 5.2 / 17.2 | 91 % | 56 % | same |
| sub-gauge known + L1/L2 EFL matched to 0.5 % | 66 % | 0.41 / 0.87 | 0.43 / 1.44 | **100 %** | 61 % (low end: p50 −3.07, p95 −2.76) | 0.48 %, −1.4 … +1.2 % |

Unseen two-edge pins Ø0.5–5 (sub-gauge known): |ΔD| p50 0.05, p95 0.28 µm [calc].
X error 1 mm off the calibration plane: p50 4.1, p95 6.2 µm (telecentricity of real
builds, 1.5–2.3× nominal) [calc].

![MC](../figures/optics/mini_mc_mapping.png)

Findings:
1. **The EFL mismatch is absorbed by the calibration** (the mapping is a fitted
   polynomial; m enters as its linear term) — but it moves the field: with
   independent ±5 % lenses 9 % of builds lose the top of the R25 range. Buying the three
   lenses from one batch or pairing L1/L2 by a measured EFL (a 5-minute focal-length
   check on the bench) fixes the top end in 100 % of builds.
2. **The two-edge range is the weak end**: the nominal field starts at −3.09, so a
   ±0.3 mm lower edge (8 px margin plus build scatter) limits two-edge parts to Ø5
   (p95 build). Moving the optical axis up by 0.3 mm would trade 0.3 mm of the R25
   margin for it.
3. **Balls are good enough only with a known sub-gauge.** Without it the scale is
   uncertain by 5 µm / 25 mm → 17 µm on a Ø50 part (p95). With it the mapping share is
   p95 1.5 µm on D at R25 — inside the 3 µm absolute budget, but it misses the TLS-1
   allocation of 1 µm in 36 % of builds. The dominating term is the Ø25.4 ball's
   σ_D 0.4 µm (16 ppm of scale). A certified Ø25 ball or a calibrated ring/pin for the
   scale would bring it to the TLS-1 level.

## 7. Thermal (task 2)

Same thermal model as TLS-1 (`designs.build_receiver`: glass CTE and dn/dT, Al 6060
spacings, PETG holders lifting every element; sensor not refocused) [calc]:

| case | scale (ppm/K) | datum X = 0 (µm/K) |
|---|---|---|
| K9, uniform 1 K | −3.0 | −1.67 |
| K9, 1 K gradient L1 → L2/sensor | −1.8 | +0.005 |
| PMMA lenses, uniform 1 K | +2.2 | −1.73 |
| PMMA lenses, 1 K gradient | **+298** | −3.4 |

At R25 the K9 scale term is 0.075 µm/K on the radius; the datum term (holders rising,
−1.7 µm/K, ×2 on a one-edge diameter) dominates, as in TLS-1: the end-to-end report
quantifies it with and without the thermal compensation. PMMA is rejected (as for TLS-1).

## 8. Prescription (ISO 10110 style)

Codes per ISO 10110-1 (3/ form in fringes at 546 nm, 4/ centring, 5/ surface
imperfections); syntax from memory of ISO 10110 and **unverified** against the text.

| element | material | R1 (mm) | R2 (mm) | CT (mm) | Ø / CA (mm) | EFL (mm) | 3/ | 4/ | position (first vertex, Y mm) | label |
|---|---|---|---|---|---|---|---|---|---|---|
| collimator | N-BK7 / H-K9L | 81.3 CX | −81.3 CX | 8.0 ± 0.1 | 40 / 38 | 80 ± 1 % (Edmund), ± 5 % (K9); 79.55 at 527 nm | 3/10(2) | 4/5′ | −40 (any) | src part |
| windows (2) | float glass / K9 | ∞ | ∞ | 2.0 | 38 × 16 | — | 3/5(2) | — | ±33 | asm |
| L1 | as collimator | 81.3 CX | −81.3 CX | 8.0 | 40 / 38 | 80 | 3/10(2) | 4/5′ | 76.87 | src part, calc position |
| stop | stencil | — | — | — | 0.64 × 0.64 ± 0.01 | — | — | — | 158.44 | calc |
| L2 | as collimator | 81.3 CX | −81.3 CX | 8.0 | 40 / 38 | 80, matched to L1 within 0.5 % | 3/10(2) | 4/5′ | 232.01 | calc |
| field mask | stencil slot | — | — | — | 90 µm (Z) × 30 mm | — | — | — | ≈ 317 | src (JLCPCB minimum) |
| sensor | TCD1304DG | — | — | — | 29.2 active | — | — | — | 317.57 (focus compensator) | src part |
| source aperture | stencil | — | — | — | 1.9 × 1.4 | — | — | — | −121.6 | calc |

Optical axis X = 11.5 mm; field X −3.09 … 26.09 mm.

## 9. Must be verified physically

T-mini-1 EFL of the bought lenses (all three, one batch) and the pairing rule; T-mini-2
ball sub-gauge marking actually supplied by the vendor and the G10 table values
(ISO 3290-1:2014 Table 1); T-mini-3 depth sweep ±2 mm (telecentricity of the real
build, 4–6 µm/mm predicted p50–p95); T-mini-4 field-end ESF width (0.27 wave);
T-mini-5 thermal step ±2 K with the datum pin; plus the TLS-1 tests T1–T7 that apply
unchanged (sensor photon transfer, dust, matte/turned surfaces).

## 10. Gaps (for GitHub issues)

1. **Runtime — calibration with translated balls**: calib-v1 only accepts artifacts with
   a known centre (`center_x_mm`); the cheap ball calibration of sec. 6 needs per-capture
   nuisance centres (`g(u_top) − g(u_bot) = D`). Until then the end-to-end run uses balls
   on the spindle axis in a conical seat (mini-report).
2. **Optics — two-edge range at the low field end** (Ø5 at p95 instead of Ø6).
3. **Optics — commodity lens EFL spread**: field ends move ±1.2 mm unless L1/L2 are
   paired; add a pairing step to the build doc.
4. **Sourcing — ball grade table** transcribed from a dealer data sheet with lost column
   alignment (unverified); Ø40 commodity K9 DCX f80 availability, CT and price not checked.
5. **Model — DCX centring** is modelled as a tilt of the second surface (a PCX wedge
   analogue); a proper decentred-sphere model is missing.
