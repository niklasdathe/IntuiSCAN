# IntuiSCAN TLS-1 — optics design (v0.2, 2026-12-20)

All numbers in this document are **predictions** from the models in `sim/optics/`
(real ray trace, closed-form checks) unless labelled otherwise. Labels:
**[calc]** calculated here (simulation or closed form), **[src]** sourced (datasheet,
catalogue, docs/bom), **[asm]** assumed. Nothing here is measured. Figures:
`docs/figures/optics/`; data: `sim/optics/out/`; reproduce with
`python3 -m sim.optics.run_all`. Parameter set: `params/tls1.yaml` v0.2.0.

## 1. Summary and recommendation

**Build the bi-telecentric 4f receiver from two catalogue-type singlet prescriptions,
with the object at the front focal plane of L1:**

```
LED SST-10-G -> ground glass -> stencil source 3.2 (X) x 2.7 (Z) mm at Y=-219.5
 -> collimator D75 f150 PCX (vertex Y=-70, convex to object) -> window Y=-64..-62
 | object plane Y=0 |  window Y=62..64
 -> L1 D75 f150 PCX (convex vertex Y=149.1 = front focal distance, convex to object)
 -> stop 0.90 x 0.90 mm stencil square at Y=297.6 (4.98 mm inside the L1 paraxial focus)
 -> L2 = 2 x D50 f150 PCX, convex sides facing, 1 mm gap (first vertex Y=367.6)
 -> field-mask slot 90 um (stencil) -> TCD1304DG at Y=443.6 (unfolded length 444 mm)
```

| Quantity | Value | Label |
|---|---|---|
| magnification at the axis | −0.501 (paraxial −0.500) | calc |
| field on the 3648 pixels | X = −4.4 … 51.4 mm with the optical axis at X = 23.5 | calc |
| distortion (static, calibrated) | 4.4 % pincushion at the field edge | calc |
| object-space telecentricity | ≤ 2.38 mrad (pupil spherical aberration of the PCX L1, minimax stop position) | calc |
| depth sensitivity | ≤ 2.4 µm of X per mm of edge depth Y; scale dm/m = 67 ppm per mm of Y | calc |
| image-space telecentricity | ≤ 3.6 mrad (sensor axial error 0.1 mm → ≤ 0.6 µm in X) | calc |
| field curvature | 38.6 mm in object space (P-V, tang.) vs DOF ±29.3 mm (W020 within ±0.25 wave); max W020 0.22 wave | calc |
| edge width (ESF 10–90 %) | 92 µm on axis, 136 µm at the field edge | calc |
| thermal scale drift | +2.6 ppm/K (K9, Al rail); rigid X offset −2.7 µm/K with 40 mm PETG holders | calc |
| calibrated mapping residual | see sec. 7 (p95 ≈ 0.55 µm in X) | calc |

Why: the bare shadow (option 1) fails on residual collimation and needs a 52 mm
TCD1703C; the non-telecentric lens (option 2) has 187 µm of X error per mm of depth and
needs the edge depth known to ~3 µm; the object-only-telecentric receiver (3b) is 85 mm
shorter but has 182 mrad image-space chief angles (41 µm X per 0.1 mm sensor despace)
and 19 ppm/K thermal scale drift. Bi-telecentric (3a) wins on every robustness number;
its cost is length (folds needed in the head) and one more lens pair (EUR ~124 Edmund, or
commodity K9).

**Low cost:** the design does not need precision lenses. EFL errors of ±5 % are
absorbed by the build-time alignment (stop to the actual L1 focus; sensor focus) and
the calibration; centring 5′ and λ/1–λ/2 low-order irregularity are calibrated out
(sec. 7–8). What it does need: (a) the stop axially at the real L1 focus within
±0.1 mm (alignment procedure, sec. 7), (b) low **mid-spatial-frequency** surface ripple
on L1 (periods 1–10 mm, ≲ 2–10 nm amplitude, sec. 9) — expected [asm] for polished glass,
not for cast/printed lenses, (c) glass (K9/N-BK7), not PMMA or epoxy, for L1 and L2
(thermal, sec. 6), (d) an EFL band that keeps the field ≥ [−4, 50] mm (sec. 7:
met by only 62 % of ±5 % builds without selection, 77 % for [−3.5, 49.5]) —
measure the bought lenses and choose the pair, or relax the field.

## 2. Common conditions of the comparison

Same for every option [asm unless noted]: object plane Y = 0 contains the spindle axis;
windows (2 mm K9 plates) at Y = ±62…64 (R50 part + 12 mm); wavelength 527 nm
(SST-10-G, [src]); object field X ≈ −4…54 mm; sensor TCD1304DG 3648 × 8 µm [src]
(option 1 needs the TCD1703C, 7500 × 7 µm, 52.5 mm [src] because it is 1:1);
object-space NA 0.003; K9 modelled as N-BK7 (SCHOTT Sellmeier and dn/dT, [src];
equivalence of CDGM H-K9L: same nd/vd code 517642 [src], thermal data **unverified**).

## 3. Receiver options (task 2)

Ray paths (chief solid, marginal dashed, three field points; transmitter on the left):

![shadow](../figures/optics/raypaths_shadow.png)
![non-telecentric](../figures/optics/raypaths_nontelecentric.png)
![object telecentric](../figures/optics/raypaths_objtelecentric.png)
![bi-telecentric](../figures/optics/raypaths_bitelecentric.png)
![comparison](../figures/optics/options_comparison.png)

| | 1 bare shadow | 2 non-telecentric | 3b object-telecentric | **3a bi-telecentric** |
|---|---|---|---|---|
| optics after the object | none; TCD1703C at Y = 66 | ideal f 50 lens + stop at Y = 150 (idealised: real lens adds distortion) | L1 PCX D75 f150 + stop + L2 PCX f60 at the stop | L1 + stop + L2 pair (4f) |
| working distance to first glass | 62 mm (window) | 62 / 150 mm | 62 / 149 mm | 62 / 149 mm |
| magnification | 1.013 | 0.503 | 0.367 | 0.501 |
| field on sensor (X) | −2.8 … 49.8 | −5.5 … 52.5 | ≈ −16 … 63 (m = 0.367, f2 = 60; sampled only to −7.4 … 54.4) | −4.4 … 51.4 |
| max chief / beam angle | 2.0 mrad | 187 mrad | 2.38 mrad | 2.38 mrad |
| X error per mm of depth | 2.0 µm | 187 µm | 2.4 µm | 2.4 µm |
| dm/m per mm of depth | 62 ppm | 6699 ppm (= 1/149.3 mm, closed form) | 68 ppm | 67 ppm |
| distortion (edge) | 1.5 % | 0.01 % (ideal lens) | 6.2 % | 4.4 % |
| image-space chief angle | — | 187 mrad | 182 mrad | 3.6 mrad |
| X error per 0.1 mm sensor despace | — | 37 µm | 41 µm | 0.6 µm |
| max field defocus W020 | Fresnel scale √(λL) = 0.19 mm | 0.0002 wave | 0.30 wave | 0.22 wave |
| field curvature (object, P-V) vs DOF ±29 mm | — | 0.04 mm | 55 mm | 39 mm |
| vignetting (min transmission of the stop) | — | 1.00 | 1.00 | 1.00 |
| clear apertures used (max ray radius) | — | — | L1 28.6 mm | L1 28.6 / L2 15.2 mm (CA 36 / 23 radius) |
| thermal scale drift (sec. 6) | 0.29 µm/K beam walk at L = 66 mm | — | 19 ppm/K | 2.6 ppm/K |
| unfolded length object→sensor | 66 mm | 225 mm | 359 mm | 444 mm |
| verdict | control experiment only | needs depth to ±3 µm: rejected | fallback | **chosen** |

All values [calc], `sim/optics/out/options.json`. Edge blur of option 1: Fresnel
knife-edge scale √(λL) = 0.19 mm at L = 66 mm (Born & Wolf 8.7.3) plus L × source
angle; its beam angle (2.0 mrad, collimator spherical aberration) is the same order as
the telecentric receivers', but every frame has it uncalibratable against beam
pointing changes (0.29 µm/K at the sensor, sec. 5) and it needs the 52 mm sensor.

**L2 choice [calc]** (v0.2 layout, best L2 position each):

| L2 | max field W020 | ESF 10–90 at the edge | distortion | field | cost (Edmund, incl. VAT) [src] |
|---|---|---|---|---|---|
| **2 × D50 f150 PCX, convex facing** | **0.22 wave** | **138 µm** | 3.6 % | −4.4 … 51.4 | 2 × ~60 |
| 1 × D50 f75 PCX #45-245 (availability "Contact Us") | 0.51 | 266 µm | 0.8 % | −5.6 … 52.6 | ~62 |
| 1 × D40 f80 PCX #33-382 (m = −0.53) | 0.49 | ~260 µm | 0.7 % | −3.8 … 50.8 | ~56 |

A single singlet with the stop at its front focus has a strongly curved tangential field
(best focus 33 mm behind the axial focus at the field edge in the v0.1 layout); the pair
halves it. The pair doubles the edge sharpness at the field edge for ~EUR 60 more (or
~EUR 10–20 with commodity K9, prices **not verified**). The single f75 remains the
cost-down alternative (edge precision ~√2 worse at the field edge).

**Object at the L1 front focal plane** (L1 vertex at Y = 149.1 instead of 70, +79 mm
length): with the object at the front focus the 4f system is afocal for every object
point, so the magnification does not depend on the L1–L2 spacing. With L1 at Y = 70 the
aluminium spacing growth (225 mm × 23.4 ppm/K) changes the scale by Δ/(s₂ − f₂) =
−19 ppm/K [closed form, s₂ = 356 mm distance of the L1 image from L2; trace −16.6, paraxial
model −17.6 ppm/K]; at the front focus 2.6 ppm/K (trace) / −0.2 ppm/K (paraxial). This is
the single largest thermal improvement found (sec. 6). L2 is placed with its front focal point
6.0 mm before the L1 paraxial focus (1.0 mm before the stop, toward L1), which minimises
the image-space chief angle (21.8 → 3.6 mrad).

## 4. NA trade study (task 4)

![NA](../figures/optics/na_tradeoff.png)

| NA | stop (mm) | ESF 10–90 axis / field edge (µm) | max field W020 | DOF ±(mm) | light (rel.) | edge noise, same well fill (rel.) | 50 µm dust on window: dip |
|---|---|---|---|---|---|---|---|
| 0.0015 | 0.45 | 185 / 188 | 0.05 | 117 | 0.25 | 1.41 | 7.2 % |
| 0.002 | 0.60 | 138 / 147 | 0.09 | 66 | 0.44 | 1.22 | 4.1 % |
| **0.003** | **0.90** | **92 / 136** | **0.21** | **29** | **1** | **1.00** | **1.8 %** |
| 0.004 | 1.19 | 69 / 168 | 0.38 | 16 | 1.78 | 0.87 | 1.0 % |
| 0.005 | 1.49 | 55 / 189 | 0.59 | 11 | 2.78 | 0.77 | 0.7 % |
| 0.006 | 1.79 | 46 / 219 | 0.85 | 7 | 4.00 | 0.71 | 0.5 % |

[calc] (`na_study.json`; incoherent 1-D slit-pupil ESF, Goodman sec. 6.3, checked against
the closed-form Si-function ESF in `test_esf_incoherent_slit_closed_form`; noise scaling
∝ √width at fixed well fill is a Cramér–Rao-type argument, relative only). **Choice:
NA = 0.003** — it gives the narrowest edge at the field edge (field curvature makes
higher NA worse there), keeps the stop ≥ 0.9 mm (stencil tolerance ±10 µm = ±1 % of NA)
and filters L1 ripple with periods < λ/NA = 176 µm. Low-NA side: dust on the window
shadows grow as (d/(2·NA·62))².

## 5. Transmitter (task 3)

![transmitter](../figures/optics/transmitter.png)

- **Collimator**: same part as L1 (D75 f150 PCX, convex toward the object = the
  collimated side, minimum spherical aberration). Residual beam angle over the field
  ±2.0 mrad with the source 4.45 mm inside the paraxial focus (minimax) [calc].
  A PMMA Fresnel f150 (0.5 mm pitch) gives ±1.0 mrad mean but a facet sawtooth and
  25 µrad/K thermal beam walk (vs 4.3 µrad/K for K9; bare shadow at 66 mm: 1.7 vs
  0.29 µm/K) [calc] — rejected for the imaging build; acceptable for option 1 only if
  the facet pattern is calibrated.
- **Match to the receiver**: by reciprocity, an identical lens mirrored about Y = 0 gives
  α_T(X) = −θ_R(X) exactly (`test_transmitter_mirror_symmetry`), so the illumination
  axis and the receiver chief ray differ by 2θ_R ≈ 4–5 mrad at the field edge whatever
  the source position. With the collimator at Y = −70 and the source 3.96 mm inside the
  focus (minimax mismatch) the worst mismatch is 4.0 mrad → the source must over-fill the
  stop by σ ≥ 1 + 4.0/3.0 = 2.34 in X [calc].
- **Source aperture (stencil)**: rectangle 3.2 mm (X) × 2.7 mm (Z), sides along X and Z,
  centred on the collimator axis (X = 23.5), plane at Y = −219.5 (3.96 mm inside the
  collimator paraxial back focus) [calc]. σ_x = 3.2/(2·0.003·150) = 3.6: the stop stays
  fully lit at every field point for a stencil decentre up to ±0.45 mm in X
  (2.7 mm, σ = 3, only to ±0.3 mm) and ±0.9 mm in Z [calc, `transmitter.json`
  `fill_margin`]. Stencil cutting tolerance ±10 µm [asm] is irrelevant at this size.
- **Uniformity**: relative signal min/max 0.98 over the field with the ground-glass
  diffuser 5 mm in front of a 1 mm² LED (Lambertian point model [asm]); σ = 1.5 (v0.1)
  dropped to 0.52 at the field edge (under-filled stop) — the main reason for the change.
- **Effective telecentricity from the illumination**: the radiance-weighted centroid of
  the lit stop moves by ≤ 35 µrad (nominal), 66 µrad with the LED 0.5 mm off-centre
  [calc] — small against the geometric 2.4 mrad, and calibrated.
- **Radial vs axial**: in X (radial) the field is 56 mm wide, so the pupil aberrations
  set σ_x; in Z the slice is only 0.18 mm, so σ_z is set by alignment margin alone. Axial
  side effect: near a shoulder of radius r, Z-inclined illumination and acceptance blur
  the profile in Z by ≈ (σ_z + 1)·NA·r = 0.6 mm at r = 50 mm [calc, geometric]; shorter
  Z apertures (down to 1.8 mm) sharpen shoulders at the cost of alignment margin (open
  item for the e2e workstream). A source decentre of 0.1 mm tilts the beam by 0.7 mrad
  in X and Z (irrelevant to the receiver geometry; matters for option 1 only).

## 6. Thermal (task 5)

![thermal](../figures/optics/thermal.png)

Thin-lens focal coefficient df/(f·dT) = α − (dn/dT)/(n − 1) (Jamieson, Opt. Eng. 20,
156 (1981)), verified against the ray trace (`test_traced_efl_thermal_matches_formula`):

| lens material | n(527) | α (1/K) | dn/dT (1/K) | df/f (ppm/K) | range | source |
|---|---|---|---|---|---|---|
| K9 / N-BK7 | 1.5198 | 7.1e-6 | +2.97e-6 (rel. air) | **+1.4** | — | SCHOTT N-BK7 data [src]; K9 thermal **unverified** |
| PMMA | 1.4940 | 70e-6 | −1.1e-4 | **+293** | +242 … +343 | Sultanova 2009 (n), Waxler et al. Appl. Opt. 18, 101 (1979) (dn/dT ≈ −1.05e-4), Evonik PLEXIGLAS (α 70e-6) [src, ranged] |
| cast epoxy | 1.545 | 60e-6 | −1.0e-4 | **+243** | +197 … +345 | no single datasheet: ranged [asm] |

The owner's "~+290 ppm/K for PMMA" is confirmed (+293 ppm/K nominal).

Receiver drift per +1 K (uniform), apparent X in µm, read in pixels (includes silicon
2.6 ppm/K) [calc, `thermal.json`]; the edge at X = 54 is extrapolated beyond the v0.2
field (−4.4…51.4) to keep the requested comparison point:

| configuration | rigid offset | scale (ppm/K) | δX at X = 54 | δX at the datum X = 0 | δD, stale datum (2·δX₅₄) | δD, datum re-measured | chief-angle drift at the edge | focus drift (object) | scale per K of L1→L2 gradient |
|---|---|---|---|---|---|---|---|---|---|
| **K9, v0.2, Al rail, PETG holders** | −2.72 | **+2.6** | −2.58 | −2.75 | −5.2 | **+0.35** | 2.4 µrad | −9 µm | +3.8 |
| K9, v0.2, Al holders | −0.94 | +2.6 | −0.80 | −0.97 | −1.6 | +0.35 | 4.3 µrad | −9 µm | +2.9 |
| K9, v0.2, holders referenced at the axis height | 0.00 | +2.6 | +0.14 | −0.03 | +0.3 | +0.35 | 5.4 µrad | −9 µm | +2.5 |
| K9, v0.2, PETG rail (all printed) | −2.72 | +13.9 | −2.11 | −2.96 | −4.2 | +1.7 | 14 µrad | −27 µm | +10.6 |
| K9, v0.1 layout (L1 at Y = 70) | −2.72 | −16.6 | −3.20 | −2.32 | −6.4 | −1.8 | 2.2 µrad | −10 µm | −9.8 |
| PMMA L1, v0.2 | −2.72 | **−328** (thin-lens −291) | −13.4 | +4.7 | −26.8 | **−36.2** | −80 µrad | +50 µm | +4.5 |
| PMMA L1, v0.1 layout | −2.72 | −181 | −8.6 | +1.4 | −17.1 | −19.9 | −72 µrad | +4 µm | −9.5 |
| epoxy L1, v0.2 | −2.72 | −268 | −11.3 | +3.4 | −22.7 | −29.4 | −61 µrad | +38 µm | +3.5 |
| object-telecentric K9 | −2.72 | +19.1 | −2.10 | −3.15 | −4.2 | +2.1 | 2.4 µrad | −14 µm | +19.8 |

Readings: the diameter of a part seen by one edge is D = 2(X_edge − X_c).
- The **rigid offset** (all elements lifted by their holders: 40 mm × 68e-6 = 2.72 µm/K
  for PETG, closed form) does not change the scale but moves the apparent centerline:
  with a stale datum a 1 K change costs 5 µm of diameter. Fix: reference every holder at
  the optical-axis height (rail beside the beam, clamping in Z), or aluminium holders,
  and re-measure the datum (small pin with both edges, or both edges of the part ≤ 8 mm)
  whenever the temperature has moved by more than ~0.1 K (headstock drift, 10 µm [asm],
  needs this anyway).
- The **scale** drift is what survives a re-measured datum. K9 in the v0.2 layout:
  0.35 µm of diameter per K at D = 108 mm → ≤ 0.35 µm for ±1 K. PMMA L1: 36 µm per K →
  the 3 µm budget allows ±0.008 K: **PMMA and epoxy L1/L2 are rejected** (no practical
  temperature control holds 0.01 K). Telecentricity drift is negligible for all glass
  options (≤ 14 µrad/K); focus drift (≤ 50 µm/K object-side) is negligible against the
  ±29 mm DOF.
- Gradient: 0.1 K between L1 and L2 [asm, params] → 0.4 ppm, 0.06 µm in D.

## 7. Tolerances, Monte Carlo and simulated calibration (task 6)

![MC](../figures/optics/mc_mapping.png)
![sensitivity](../figures/optics/tolerance_sensitivity.png)

**Tolerance sets** (`sim/optics/receiver.py` `TOLERANCE_SETS`; distributions and why):

| item | `edmund` | `cheap_k9` | distribution, justification |
|---|---|---|---|
| EFL (each lens) | ±1 % | ±5 % | uniform: vendors sort into a band [src Edmund; owner's ±2–5 % for K9] |
| index of the melt | ±5e-4 | ±2e-3 | uniform (unknown melt) [asm] |
| centre thickness | σ 0.05 mm | σ 0.10 mm | normal [asm] |
| centring (beam deviation) | ≤ 3′ | ≤ 5′ | wedge w = δ/(n−1), magnitude uniform, azimuth uniform [src Edmund 3–5′; owner] |
| surface irregularity (low order) | 0–0.5 fringe P-V | 1–2 fringes P-V (λ/2–λ/1) | uniform P-V, random mix of astigmatism/coma/trefoil/spherical Zernikes, ISO 10110-5 fringe = λ/2 at 546 nm [asm] |
| element decentre / despace / tilt (printed holders) | σ 0.10 / 0.20 mm / 2 mrad | same | normal (machine-placement scatter) [asm] |
| stop axial (after alignment) / lateral | σ 0.10 / 0.05 mm | same | normal; alignment by telecentricity nulling (below) [asm] |
| sensor focus / lateral / tilt / rotation | σ 0.5 mm / 0.1 mm / 5 mrad / 3 mrad | same | normal (focus by edge slope) [asm] |
| `cheap_k9_unaligned` | — | stop at the NOMINAL BFL, σ 0.5 mm | shows why the alignment step matters |

Compensators (build steps): (1) the stop is moved along Y until a pin moved ±5 mm in Y
at the field edge no longer moves its image (1.3 mrad of chief angle per mm of stop
error at h = 29 mm → 6.5 µm image motion per mm: σ ≈ 0.1 mm reachable [calc/asm]);
the same pin test nulls the uniform tilt from a lateral L1–stop offset (0.67 mrad per
0.1 mm); (2) L2 at its own front focal distance from the stop (same method, image side);
(3) sensor focus by maximum edge slope.

**Simulated calibration** (no ground truth used by the fit, `mc_builds.py`): datum =
D1 pin between centres, both edges, 20 readings → X = 0; scale and distortion from
certified pins D5, D10, D16 (20 unknown positions each, moved across the field, both edges
in view) and a 50 mm gauge block seen edge-on (6 positions): only g(u_top) − g(u_bottom) =
D_certified is used, so the positions need not be known (the cross-slide can move the
pin automatically). Model g(u) = Legendre polynomial, degree 7 (degree 5: 0.6–1.3 µm
residual; 9–13: no gain, more noise; cubic B-spline with 6 knots: p95 0.68 µm vs
0.53 µm). Errors [asm]: edge reading σ 0.20 µm (averaged reading), certificate σ 0.25 µm
(pins) / 0.15 µm (block, class limits **unverified**), pin depth jitter σ 0.05 mm; test
edges at Y ∈ ±0.05 mm (runout).

**Results** (200 builds per set, seeds 0–199; `sim/optics/out/mc_summary.json`) [calc]:

| | edmund | cheap_k9 | cheap_k9 unaligned |
|---|---|---|---|
| max \|ε\| over the field after calibration: p50 / p95 / p99 | 0.34 / 0.54 / 0.77 µm | 0.34 / 0.56 / 0.83 µm | 0.67 / 1.25 / 1.68 µm |
| rms ε: p50 / p95 | 0.13 / 0.27 µm | 0.13 / 0.27 µm | 0.22 / 0.43 µm |
| unseen pins D0.5–8 on axis, max \|ΔD\| p50 / p95 | 0.11 / 0.32 µm | 0.09 / 0.36 µm | 0.14 / 0.52 µm |
| ε if the edge is 1 mm off the calibration plane, p50 / p95 | 3.0 / 4.1 µm | 3.1 / 4.4 µm | 7.3 / 12.5 µm |
| uncalibrated: max chief angle p50 / p95 | 2.9 / 3.9 mrad | 3.0 / 4.3 mrad | 7.2 / 12.3 mrad |
| uncalibrated: distortion p50 / p95 | 4.4 / 4.6 % | 4.4 / 5.0 % | 4.4 / 6.3 % |
| uncalibrated: dm/m per mm of depth p50 / p95 | 77 / 87 ppm | 76 / 104 ppm | 212 / 397 ppm |
| max field W020 p95 | 0.25 wave | 0.25 wave | 0.30 wave |
| **pass: 2·max\|ε\| ≤ 1.0 µm** (mapping share, [asm] allocation) | **91 %** | **88 %** | 34 % |
| field covers [−4, 50] mm / [−3.5, 49.5] mm | 79 % / 99.5 % | 62 % / 77 % | 59 % / 72 % |
| pass incl. field [−4, 50] | 74 % | 56 % | 22 % |
| convergence: p95 of max\|ε\| at N = 25/50/100/200 | 0.51/0.50/0.53/0.54 | 0.53/0.53/0.55/0.56 | 1.25/1.27/1.25/1.25 |

Findings:
- After alignment and calibration, **cheap K9 lenses are as good as Edmund lenses for the
  mapping** (p95 0.56 vs 0.54 µm). The residual is set by the calibration noise
  (pin certificates, reading noise): noise-free the same fit leaves 0.11 µm (from the
  ±0.05 mm depth spread alone). To pass more often: more readings, a longer certified
  reference, or a smaller certificate uncertainty — not better lenses.
- **The alignment step is required**: without it ±5 % EFL leaves the stop up to 7.5 mm
  from the focus, chief angles reach 12 mrad and the depth sensitivity 12 µm/mm.
- **Depth must be controlled**: the calibration cannot remove the chief angle; an edge
  1 mm off the calibration plane is wrong by 3–4 µm. Calibrate in the plane of the
  spindle axis (pins between centres); runout/eccentricity e moves the silhouette by
  ≤ e in Y → 2.4 µm/mm × e (0.12 µm for e = 50 µm).
- **Field coverage is the real cost of ±5 % EFL**: the field scales with f1/f2. Measure
  the EFL of the lenses bought (bench: collimated beam + scale) and pick L1/L2 so that
  f1/f2 ≥ 1.99, or use the L2 pair gap as a magnification trim (thin-lens closed form
  f_pair = f²/(2f − g): ±2.6 % for g = 8 ± 8 mm; **not traced yet**), or accept
  [−3.5, 49.5].
- One-at-a-time sensitivity (cheap set at its limits, figure above): EFL, index, L1/L2
  decentre, tilt and sensor lateral position produce large but smooth (offset, scale,
  low-order) changes that the calibration removes (residual ≤ 0.23 µm noise-free);
  wedge (5′), CT, L2 tilt about X and stop width are negligible; low-order irregularity
  of 2 fringes changes the mapping by 0.76 µm nonlinearly but calibrates out. The only
  tolerances that change the *calibrated* result are those that add chief angle: L1 or
  stop lateral offset (1.7 mrad for 0.2 mm L1 decentre, 0.79 mrad per 0.1 mm stop) and
  stop axial error (0.31 mrad per 0.2 mm) → covered by the alignment step.

The MC gives the e2e workstream 20 dumped builds (`builds_seed0000…0019.json`) and
`build_system(params, seed=s)` for any other seed.

## 8. Low-cost lens options: what the design really needs

| requirement | value the design needs | Edmund N-BK7 | commodity K9 | why |
|---|---|---|---|---|
| material | glass with \|df/f\| ≲ 5 ppm/K | 1.4 ppm/K | 1.4 ppm/K (if BK7-equivalent; **unverified**) | PMMA/epoxy 243–293 ppm/K (sec. 6) |
| EFL tolerance | any, with alignment; ±2 % for the field band without selection | ±1 % | ±2–5 % | sec. 7 field coverage |
| centring | ≤ 5′ (calibrated) | 3′ | 3–5′ | sensitivity: negligible |
| low-order irregularity | ≤ 2 fringes (calibrated) | λ/4 | λ/2–λ/1 | calibrated, 0.76 µm nonlinear before calibration |
| mid-spatial slope error (periods 1–20 mm), L1 and L2 | ≲ 2.5 µrad rms for ≤ 0.25 µm mapping ripple with the degree-7 calibration (sec. 9) | not specified (polished, expected small) | not specified — **must be measured** | uncalibratable ripple |
| surface quality (scratch/dig) | 5/5 × 0.16 (ISO 10110-7) is enough | 40-20 | 60-40 typical | a 0.1 mm dig blocks 1.2 % of one 0.9 mm footprint: flat-field |
| coating | none needed | uncoated | uncoated | ghost: 4 % per surface, out of focus, flat-field |
| price | | EUR 102.94 (D75), ~60 (D50) [src] | not found for D75 f150 with stated EFL on eBay.de [src docs/bom]; AliExpress listings **not checked** | |

So the low-cost route is: commodity K9 D75 f150 PCX ×2 (collimator, L1) + D50 f150 PCX ×2
(L2), measured on arrival (EFL, and a dense calibration run to check the mid-spatial
ripple), with Edmund #45-369 as the fallback for L1 only if the ripple check fails.
PMMA (injection-moulded or cast) lenses are rejected for L1/L2 by the thermal result,
not by the geometry; a PMMA Fresnel is usable only as the option-1 collimator.

## 9. Cast / SLA / PMMA L1 option (geometric part)

![cast L1](../figures/optics/cast_l1_ripple.png)

Beam footprint of one object point on L1 (stop-limited bundle, NA 0.003) [calc,
`options.json` `footprints_bitelecentric`]:

| X (mm) | −4.4 | 0 | 10 | 23.5 (axis) | 40 | 51.4 |
|---|---|---|---|---|---|---|
| footprint centre on L1 (radial, mm) | −28.1 | −23.3 | −13.2 | 0 | +16.1 | +28.1 |
| footprint size X × Z on the convex surface (mm) | 1.09 × 0.98 | 1.01 × 0.95 | 0.93 × 0.91 | 0.90 × 0.90 | 0.95 × 0.92 | 1.09 × 0.98 |
| footprint size on L2 (first surface, mm) | 0.78 × 0.87 | 0.83 × 0.88 | 0.88 × 0.90 | 0.90 × 0.90 | 0.87 × 0.89 | 0.78 × 0.87 |

Each field point uses a ~1 mm patch of L1, at a radius equal to its distance from the
axis. Surface ripple of period p on L1 (amplitude A, sag) acts in three bands
(4f mapping X = f1 · angle):
- p < λ/NA = 0.18 mm: diffracted out of the stop → light loss only (≈ 2(π(n−1)A/λ)²).
- 0.18 mm < p ≲ 2 mm (≈ footprint): diffraction orders pass the stop → ghost edges at
  ±f1·λ/p (0.04–0.16 mm) and local blur; the geometric trace (figure) over-states this
  band — use `pupil_phase` (wave optics) in the e2e simulation.
- p ≳ 2 mm: local slope → mapping ripple ΔX ≈ f1(n−1)·2πA/p (closed form; trace
  1.1–1.4× higher at p = 10–5 mm, oblique incidence on the curved surface). With
  A = 10 nm: 1.3 µm at p = 5 mm, 0.55 µm at p = 10 mm; the degree-7 calibration does not
  remove periods ≲ 15 mm (residual 1.7 / 0.7 µm). A = 50 nm: 6.6 / 2.8 µm.

Requirement for any L1 (and, with the same lever, L2): slope error ≲ 2.5 µrad rms in
the 1–20 mm band, i.e. ≲ 2 nm amplitude at p = 5 mm. Cast epoxy, SLA (JLC3DP 8001,
±0.2 mm form [src]) or diamond-free PMMA surfaces typically have 0.1–1 µm of ripple at
these periods [asm, not measured] — 2–3 orders of magnitude too much. A dense calibration
(pin moved by the cross-slide in 0.25 mm steps, B-spline with ~1 mm knots) could follow
p ≳ 4 mm; it does not rescue p ≲ 2 mm. Together with the thermal result (−328 ppm/K) a
cast/SLA/PMMA L1 is **not recommended**; if tried anyway, the process coupon must show
slope error ≲ 2.5 µrad (measure with the scanner itself: dense calibration residual
spectrum) and the head needs ±0.01 K temperature control. The window (float glass) sees
the same mechanism with a lever of 62 mm instead of 149 mm: its waviness must be checked
in the same dense calibration (open item).

## 10. Prescription (ISO 10110 style) and definitions

Codes per ISO 10110-1 (0/ stress birefringence, 1/ bubbles, 2/ inhomogeneity,
3/ surface form A(B) in fringes at 546 nm, 4/ centring, 5/ surface imperfections);
the code syntax is from memory of ISO 10110 and **unverified** against the text.
Wavelength for the radii: d-line 587.6 nm (catalogue convention [asm]); design 527 nm.

| element | material | R1 (mm) | R2 (mm) | CT (mm) | Ø / CA (mm) | EFL (mm) | 3/ | 4/ | 5/ | position (vertex, Y mm) | label |
|---|---|---|---|---|---|---|---|---|---|---|---|
| windows (2) | K9 or float glass | ∞ | ∞ | 2.0 ± 0.2 | 76 × 20 | — | 3/5(2) over 20 × 20 | — | 5/5×0.25 | ±62 | asm |
| collimator CL | N-BK7 / H-K9L | 77.52 CX (object side) | ∞ | 12.7 ± 0.2 | 75 / 72 | 150 ± 5 % (149.1 at 527 nm) | 3/10(2) | 4/5′ | 5/5×0.16 | −70 (convex), flat −82.7 | src part, calc position |
| L1 | N-BK7 / H-K9L | 77.52 CX (object side) | ∞ | 12.7 ± 0.2 | 75 / 72 | 150 ± 5 % | 3/10(2) + mid-spatial slope ≤ 2.5 µrad rms (1–20 mm) | 4/5′ | 5/5×0.16 | 149.1 (convex), flat 161.8 | src part, calc position |
| L2a | N-BK7 / H-K9L | ∞ | −77.52 CX (stop side flat) | 5.0 ± 0.2 [asm] | 50 / 46 | 150 ± 5 % | 3/10(2) + slope as L1 | 4/5′ | 5/5×0.16 | 367.6, curved 372.6 | calc |
| L2b | same | 77.52 CX | ∞ | 5.0 ± 0.2 | 50 / 46 | 150 ± 5 % | same | 4/5′ | 5/5×0.16 | 373.6 (air gap 1.0 to L2a), flat 378.6 | calc |
| sensor | TCD1304DG window | — | — | — | 29.2 active | — | — | — | — | 443.6 (focus compensator) | src part |

**Aperture stop** (receiver): stencil square 0.90 × 0.90 mm (±10 µm [asm]) in the plane
Y = 297.6, i.e. 4.98 mm inside the paraxial back focus of L1 (minimax object-space
telecentricity), centred on the L1 axis within ±0.05 mm; it defines NA_obj = 0.003 in X
and Z. Its axial position is set at build by telecentricity nulling (sec. 7).

**Field stop / mask**: slot 90 µm (Z) × 30 mm (X) stencil [src JLCPCB minimum
aperture > 0.08 mm] directly in front of the pixel row (window side), giving an object
Z slice of 180 µm; razor-blade pair for 50 µm (100 µm slice).

**Source aperture** (transmitter): stencil rectangle 3.2 mm (X) × 2.7 mm (Z), centred on
the collimator axis (X = 23.5) within ±0.45 mm (X) / ±0.9 mm (Z), plane Y = −219.5
(3.96 mm inside the collimator back focus), illuminated by the Edmund #45-655 ground glass
5 mm in front of the SST-10-G emitter.

Optical axis at X = 23.5 mm (sensor field X = −4.4 … 51.4 mm). Head length (unfolded,
object → sensor) 444 mm, transmitter 220 mm: two fold mirrors (bom: Edmund #48-451, 50 × 75 mm) are
needed to fit a lathe head (CAD workstream).

**params/tls1.yaml 0.1.0 → 0.2.0** (source / collimator / receiver sections, tags in the
file): wavelength 527 nm, FWHM 33 nm, flux 270 mW (sourced, SST-10-G); source aperture
1.35 × 1.35 → 3.2 × 2.7 mm and its plane −219.5 mm (σ = 1.5 under-filled the stop at
the field edge); collimator = Edmund #45-369, CT 12.7; L1 at Y = 149.1 instead of 70
(object at the front focus: thermal scale −17 → +2.6 ppm/K); L2 = 2 × D50 f150 pair
(CA 46, CT 5.0, shift −6 mm); stop shift −4.975 mm; optical axis X 25 → 23.5 and field
[−4.4, 51.4] (traced, 4.4 % distortion); field-mask slot 50 → 90 µm (stencil limit);
NA 0.003 confirmed.

## 11. Must be verified physically

1. EFL, BFL and CT of the lenses actually bought (Edmund CT for #45-369 not read; D50
   f150 CT assumed 5.0 mm) — decides the field band (sec. 7) and the stop position.
2. K9 thermal data (dn/dT, α): modelled as N-BK7; a 1 K test on the assembled head
   (scale drift ≤ 3 ppm/K predicted) checks it.
3. Mid-spatial surface slope of L1/L2 and window waviness: dense calibration with a pin
   moved by the cross-slide in 0.25 mm steps; residual spectrum ≤ 0.25 µm predicted for
   polished glass (not for cast/SLA).
4. Stop alignment by telecentricity nulling reaches σ ≤ 0.1 mm (assumed).
5. Pupil fill and uniformity with the real LED/diffuser (radiance model assumed);
   stencil cut size and edge quality (±10 µm assumed).
6. Field-mask slot width/straightness (90 µm stencil) and its rotation vs the pixel row.
7. Holder thermal lift (PETG 40 mm → 2.7 µm/K predicted) — measure the datum drift vs
   temperature, or build axis-height-referenced holders.
8. Calibration-reference uncertainties (DAkkS pin certificates, gauge block class limits
   **unverified**) and the edge-reading noise (e2e workstream).
9. Ghosts from uncoated surfaces (4 % per surface) and stray light from the 3.6× over-
   filled source — not modelled here.

## 12. Gaps and bugs found (to file as issues)

- Fixed in this work: sensor was re-focused automatically at every temperature
  (designs.build_receiver); alignment/focus used near-paraxial rays on perturbed lenses,
  so any L1 ripple corrupted the stop position; seeded builds whose field shrank put the
  datum pin and unseen pins outside the sensor; tx source shifts were not cached.
- Open: L2 pair gap as magnification trim not traced; field-curvature/stop optimisation
  (`DESIGN.field_h`) still uses the paraxial 29.2 mm half field instead of the traced 27.9;
  `NOMINAL_CACHE` must be regenerated by hand when the prescription changes (no check);
  diffraction band of L1 ripple (0.18–2 mm) needs the wave-optics model; option 2 uses an
  ideal lens (real lens distortion not modelled); ghosts and stray light not modelled;
  window waviness not modelled; head folds not modelled (mirror tilt keys exist);
  shoulder blur from the Z illumination angles needs an e2e geometry check.
