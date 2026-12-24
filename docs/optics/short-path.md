# TLS-2: how short can the receiver path be?

Status 2026-12-21: **design study, simulated only.** Every performance number is a
prediction of the ray-trace model (`sim/optics/studies/short_path.py`, results in
`sim/optics/out/short_path.json`); prices are from `docs/bom/tls2_bom.csv` and keep its
verified / uncertain labels. Nothing was bought or built.

Owner's question: does the optical path (object → sensor 303 mm) need to be this long, or
can it be shorter at the same cost or cheaper? And could cylindrical lenses be used, since
only one axis is measured?

## 1. Answer

**Yes, about 30 mm shorter at the same cost, with almost the same accuracy (candidate 2e).
Going shorter than that costs accuracy, and cylinder lenses do not help.**

| | 2d (current) | **2e (proposed)** | 2f | 2g |
|---|---|---|---|---|
| Receiver L1 (D75 PCX) | 2 × f200, gap 8 | **f200 + f150, gap 14** | 2 × f150, gap 20 | 2 × f100 |
| Receiver L2 (D40 PCX) | 2 × f80, gap 30 | **2 × f80, gap 18** | 2 × f80, gap 2 | – |
| Object → sensor | 303 mm | **274 mm (−29)** | 250 mm (−53) | ~200 mm |
| Source → sensor, unfolded | 481 mm | **452 mm** | 428 mm | – |
| L1 front vertex (window back face at 64) | Y 95.9 | **Y 78.4** (14 mm clear) | Y 66.7 (2.7 mm clear) | **Y 44: inside the D100 part** |
| Receiver arm after the 45° fold | 167 mm | **146 mm** | 123 mm | – |
| Traced field (nominal) | −6.75 … 53.75 | **−5.75 … 52.75** | −6.0 … 53.0 | 3.5 … 43.5 |
| Distortion at the field edge | 1.14 % | **0.23 %** | 0.81 % | – |
| Max object-space chief angle | 3.4 mrad | **3.2 mrad** | 5.6 mrad | 21 mrad |
| Calibrated D error, set B, p50 / p95 (60 builds) | 0.70 / 1.19 µm | **0.78 / 1.31 µm** | 1.14 / 1.65 µm | – |
| Builds ≤ 1 µm calibration share | 90 % | **78 %** | 30 % | – |
| Builds whose field covers −4 … 51 (nominal spacers) | 100 % | **92 %** | 95 % | – |
| L1 lens cost, delivered | 2 × €30 (K9, estimate) | **2 × €30 (K9, estimate)** | same | same |

![Receiver trains to scale](../figures/optics/short_path_trains.png)

![Calibrated accuracy](../figures/optics/short_path_mc.png)

- **2e** swaps the second D75 f200 for a D75 f150. Both are the same kind of part: the
  Edmund catalogue prices #45-369 (f150) and #45-371 (f200) are the same (€86.50 net), and
  the cheap K9 listings come in the same family at the same price (estimate, not read). The
  L2 lenses are unchanged; only the printed spacers change (L1 gap 14, L2 gap 18). The
  calibration-share p95 rises from 1.19 to 1.31 µm, so the error budget at p95 goes from
  1.35 + 1.19 = 2.5 µm to 1.35 + 1.31 = 2.7 µm, still under 3 µm.
- 8 % of the 2e builds miss the −4 … 51 field with the nominal spacers. In 2d the L2 gap
  trims the magnification (26 mm → m −0.46, 34 mm → m −0.49, `compact.md` §2), so such a
  build should be corrected with a different L2 spacer. Simulated in
  `sim/optics/studies/short_path_spacer.py` (`sim/optics/out/short_path_spacer.json`): every
  one of the 5 failing builds of 60 covers −4 … 51 again with a 12, 14 or 16 mm L2 spacer
  (refocused sensor, same lens and mount errors), so 100 % of builds cover the field; the
  calibrated D error stays p50 0.78 / p95 1.31 µm and 78 % ≤ 1 µm (predictions).
- Since params 1.2.0 (double-convex f200 first) all simulated builds see enough field once centred, without another
  spacer: [cheap-lenses.md](cheap-lenses.md) (issue #148).
- The order matters: f200 toward the object, f150 behind it. The reverse order traced at
  2.1–2.4 % distortion and 4.6–10.7 mrad chief angle.
- **2f** (two f150) saves 53 mm but more than doubles the share of builds above 1 µm and
  leaves only 2.7 mm between L1 and the window. Not worth it.

## 2. Why the path cannot get much shorter

A bi-telecentric relay is object –f1– L1 –f1– stop –f2– L2 –f2– sensor, so its length is
about 2 (f1 + f2) = 2 f1 (1 + |m|) (thin lenses, Hecht, *Optics*, 5th ed., §6.2). The
magnification is fixed by the sensor: 29.2 mm of TCD1304 pixels over a 55 mm field plus
margin gives |m| ≈ 0.48. So the only lever is the L1 focal length f1, and it has two floors:

1. **Clearance.** The object plane is the part's axis, so L1 must stay outside a D100 part
   plus the window: its front focal distance must be more than ~64 mm. A 2 × f100 pair
   (EFL 55) puts the L1 vertex at Y 44, inside the part (2g, checked in
   `test_short_path.py`).
2. **Pupil aberration.** A stronger L1 bends the edge chief rays more, and a chief angle of
   1 mrad costs 1 µm per mm of part depth. 2f's 5.6 mrad is what makes its calibrated
   error worse. 2e keeps the chief angle at 3.2 mrad because its L2 gap was re-tuned.

Both L1 (≥ 62 mm clear for the 55 mm field) and L2 (≥ 29 mm for the sensor) are as small as
they can be, so a smaller lens size does not help either.

## 3. Cylindrical lenses

A cylinder lens has power only in X. That is enough for the X reading, but nothing
focuses in Z, so the Z slice that one pixel sees is set by the stop slit and the field-mask
slot on a straight line (closed form, `strip_fold.cylinder_slice`):

| Receiver | object Z slice | light |
|---|---|---|
| spherical strips (2d, `strip_fold.py`) | **0.19 mm** | 1 |
| cylinders, 0.6 mm stop slit (2d / 2e) | 2.15 / 2.03 mm | ~1 |
| cylinders, 0.1 mm stop slit (2d / 2e) | 0.53 / 0.49 mm | 1/6 |

A 2 mm slice blurs every shoulder and the 0.3 mm groove targets, so cylinders still lose on
accuracy (as in `strip-lenses.md` §2). They also lose on cost: the largest catalogue
plano-convex cylinders found are 50.8 × 50.8 mm (Newport CKX200, Edmund 25.4 × 25.4 mm
f200), smaller than the 62 mm the field needs, and no commodity K9 cylinder of that size
was found. Spherical lenses cut to 16 mm strips already give the slim light curtain.

## 4. Extra fold

An extra fold does not shorten the path; it only shortens a module. 2e already makes the
receiver arm 21 mm shorter after the fold (146 instead of 167 mm) and moves L1 17.5 mm
closer to the part. A second fold in the receiver arm would cost another first-surface
mirror (about €8, estimate) and another tip/tilt adjustment; behind the stop a mirror tilt
only shifts the image (calibrated), but before the stop it moves the focus at the stop
(0.15 mm per mrad, `strip-lenses.md` §3). Not proposed: the modules already fit the 256 mm
print bed.

## 5. New positions for the CAD (2e)

Along the unfolded path Y (mm), object plane 0, from `short_path.json`:

| | 2d (v2.1 CAD) | 2e |
|---|---|---|
| L1 front vertex / rear vertex | 95.9 / 121.4 | 78.4 / 113.8 |
| rx fold (14.6 mm behind L1, as v2.1) | 136.0 | 128.4 |
| stop | 208.9 | 184.4 |
| L2 first / last vertex | 234.2 / 278.2 | 213.7 / 245.7 |
| sensor | 303.1 | 274.3 |
| source (collimator unchanged, 2 × biconvex f200) | −178.2 | −178.1 |

The transmitter is unchanged: its source distance is set by the collimator, and the
collimator-to-receiver mismatch goes from 6.9 to 7.4 mrad (corrected 2026-12-22, issue #129;
2.8 and 2.2 came from a sign error). The source slit for it is 3.10 × 1.60 mm
([compact.md](compact.md) §3).
