# TLS-2e with cheaper receiver lenses

Status 2026-12-23: **design study, simulated only.** Every performance number is a prediction of
the ray-trace model (`python3 -m sim.optics.studies.cheap_lenses`, results in
`sim/optics/out/cheap_lenses.json`, 240 toleranced cheap-K9 builds per option, calibration set B).
Nothing was bought or measured. **Option 2 is adopted: `params/tls2.yaml` 1.2.0 (issue #167).**
"Today" below means the receiver of version 1.1.0, two plano-convex lenses in L1.

## Answer

**One of the two large lenses can be the double-convex D75 f200 lens that the collimator already
uses. The accuracy stays the same, the field gets safer and the length does not change (option 2).
Using it twice, or using one small lens instead of two, does not hold up.**

![Options to scale and their simulated error](../figures/optics/cheap_lenses.png)

| Option | D error after calibration, p50 / p95 (µm) | Traced field (mm) | Builds that see −4 … 51 | Defocus (waves) | Object → sensor (mm) | Result |
|---|---|---|---|---|---|---|
| 0 today: L1 plano f200 + f150, L2 2 × plano f80 | 0.83 / 1.30 | −5.75 … 52.75 | 89 % | 0.07 | 274.3 | reference |
| 1 L1 = 2 × double-convex f200 | 1.04 / 1.53 | −5.0 … 52.0 | 79 % | 0.04 | 305.2 | less accurate, 26 mm longer arm |
| **2 L1 = double-convex f200 + plano f150** | **0.84 / 1.35** | **−6.25 … 53.25** | **97 %** | **0.05** | **273.6** | **holds up** |
| 3a L2 = one plano-convex f50 | – | – | – | 2.1 | – | no usable focus |
| 3b L2 = one double-convex f50 | 9.0 / 14.7 | −3.25 … 50.25 | 21 % | 0.66 | 269.1 | blurred |
| 3c L2 = 2 × double-convex f80 | 0.84 / 1.41 | −6.0 … 53.0 | 96 % | 0.15 | 272.5 | holds up, just |
| 1 + 3c | 1.03 / 1.55 | −5.5 … 52.5 | 85 % | 0.11 | 304.2 | less accurate |
| 2 + 3c (L1 gap 20) | 1.00 / 1.58 | −6.5 … 53.5 | 100 % | 0.11 | 275.9 | less accurate |

"Holds up" means a defocus below Rayleigh's quarter wave and a p95 error within 10 % of today's.
The 10 % is chosen here; no standard sets it. All builds of options 0, 1, 2 and 3c stay below 3 µm.

- **Option 1** bends the light by 5.4 mrad instead of 3.2 at the field edge, so the error grows
  with the depth of the edge. Its longer focal length also needs a 3.4 mm slit; the part has 3.1 mm.
- **One small lens** (3a, 3b) has too much field curvature: the middle and the edge of the sensor
  are not sharp together.
- **Light** is the same in options 0, 1, 2 and 3c: four uncoated lenses, 0.71 transmission of the
  lens faces, same aperture. One L2 lens would give 9 % more, but fails on sharpness.
- **Slit:** option 2 needs 2.20 × 0.67 mm plus 0.45 mm centring allowance on each side, which is
  3.10 × 1.57 mm. The slit of 3.10 × 1.60 mm stays.

## Does every scanner see the whole field? (issue #148)

Yes, enough of it, once its sensor is centred as the alignment procedure asks. The 3 % above are 7 of 240 builds with the
sensor where the drawing puts it. All of them have a strong L1 and a weak L2 pair, each 3 to 5 % off, so the picture is up to
0.4 mm too large for the sensor (`python3 -m sim.optics.studies.field_fit`, same builds, prediction):

| 240 builds | sensor as drawn | sensor centred (at most 0.51 of the 1.5 mm slot) |
|---|---|---|
| see −4 … 51 mm | 97.1 % | 97.9 % (235) |
| see −3.5 … 50.5 mm | – | **100 %** |

![Field of every build](../figures/optics/field_fit.png)

The narrowest one sees 54.56 mm, −3.78 … 50.78 when centred. That still holds the edge of a D100 part with 0.78 mm to spare
and both edges of a D7 pin. So a module is accepted from **−3.5 … 50.5 mm**, checked in step 4 of
`docs/cad/tls2v3_alignment.md`, and no shim is needed. Its error on D stays at 0.6 to 1.1 µm. Should a batch of lenses
be further off, an L2 gap of 15 or 16 instead of 17 mm brings back −4 … 51 (all five cases, error 0.7 to 1.2 µm); the focal
lengths are measured before the slots are cut anyway (issue #165).

## Lens positions (distance from the spindle axis along the light path, mm)

| Surface | today | option 2 | option 3c |
|---|---|---|---|
| L1 first lens, front / rear | 78.39 / 87.13 | **76.86 / 85.36** | 78.39 / 87.13 |
| L1 second lens, front / rear | 101.13 / 113.83 | **99.36 / 112.06** | 101.13 / 113.83 |
| Stop (0.60 mm) | 184.36 | **183.18** | 184.36 |
| L2 first lens, front / rear | 213.75 / 220.75 | **213.20 / 220.20** | 217.26 / 223.76 |
| L2 second lens, front / rear | 238.75 / 245.75 | **237.20 / 244.20** | 235.76 / 242.26 |
| Sensor | 274.34 | **273.65** | 272.48 |

Option 2: the double-convex lens comes first, then the f150 with its curved side to the part.
L1 gap 14, L2 gap 17 (today 18). The reversed order is worse (8 mrad).

## Check before buying

The listing of the double-convex lens (eBay 173875481691) states f200, centre 8.5 mm and edge
2.5 mm. These do not fit together: 3.0 mm sagitta per face at radius 37.5 mm is f = 228 mm. If the
lens really is f228, option 2 still works (0.78 / 1.26 µm, 96 % of builds) but only with other
spacers: L2 gap 24 and 285.2 mm to the sensor. The collimator uses the same lens, so the focal
length has to be measured before the spacers are made.

## Adopted: check with the real calibration software (issue #167)

The distortion rises from 0.23 to 1.34 % (static). To see whether the runtime's calibration map
follows it, 12 toleranced builds (seeds 1–12) ran through rendered captures and the Rust
calibration (`sim/e2e/study_mc.py`, 20 calibration pins, 6 unseen diameters 2–75 mm at 0, 30 and
60 min, 216 readings; `sim/e2e/out/mc_tls2_v1.2.0.json`, `docs/figures/sim/mc_tls2_v1.2.0.png`). Predictions, with the head
temperature compensated:

| Receiver | D error rms / p95, `fit` (µm) | rms / p95, `tpl` (µm) | within 3 µm | one edge Ø20, single frame (µm, median) |
|---|---|---|---|---|
| 1.1.0, two plano-convex lenses (same seeds of `mc_tls2.json`) | 0.14 / 0.25 | 0.09 / 0.18 | 100 % | 0.41 |
| **1.2.0, double-convex first** | 0.19 / 0.40 | 0.15 / 0.31 | 100 % | 0.39 |

The error p95 grows by about 0.15 µm and stays far below the 3 µm target. Without temperature
compensation both receivers miss the target (46 and 51 % of readings within 3 µm). The full
campaign with 30 builds was repeated for 1.2.0 on 2026-12-26 (issue #169): `docs/sim/report.md`.

**CAD changes:** the window slot is 64.5 instead of 63.5 mm high, because the lit field is 1 mm
taller, and the thin rib between the two collimator seats is open in the middle. The fold mirror
stays where it was, so the housing keeps its size.
