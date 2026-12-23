# TLS-2: slim strip lenses for a light-curtain head, and fold-mirror alignment

Status 2026-12-21: simulation and closed-form geometry only (`sim/optics/studies/strip_fold.py`,
results in `sim/optics/out/strip_fold.json`). Nothing was cut or built.

Owner's question: the head moves along the profile and only needs a sheet of light, not a full
cone. Do the lenses have to be round?

## 1. The light uses a 1 mm high band of each lens

Real rays of TLS-2d were traced from the object slice that one pixel sees (field-mask slot
90 µm / |m| 0.476 = 0.19 mm in Z) over the whole field −4 … 51 mm, through the stop:

| Surface | used half width X | used half height Z |
|---|---|---|
| window | 27.8 mm | 0.28 mm |
| L1 pair (Ø75) | 24.9–27.9 mm | 0.39–0.40 mm |
| stop | 0.30 mm | 0.30 mm |
| L2 pair (Ø40) | 7.4–14.0 mm | 0.20–0.33 mm |
| sensor | 13.2 mm | 0.05 mm |

![Footprint and fold tilt](../figures/optics/strip_fold.png)

So **a centred strip about 10 mm high works**. Only the central ±0.4 mm carries light; the
rest is mounting margin (Z misalignment ±2 mm, clamping, chipped edges).

- Strips: L1 and collimator 75 × 10 mm (the full length in X is used); L2 Ø40 → 40 × 10 mm.
  Fold mirrors become 10 mm × ~75 mm strips cut from one first-surface mirror with a glass
  cutter.
- **Only the centred strip of each lens is usable.** A strip taken off-centre is a lens plus
  a prism: 10 mm off-axis on f200 tilts the beam by 50 mrad (2.9°). So cutting does not save
  glass or money: one lens gives one strip.
- **What it does save is height.** The head body drops from about 85 mm (Ø75 cells) to
  about 25 mm. The body becomes a flat plate with pockets, which is simple to CNC from one
  aluminium bar and prints flat.
- How to cut: on a wet diamond tile saw or a diamond wire, cut off the two segments and
  keep a 15–20 mm band; grind it to 10–12 mm if wanted. The cut edges are not optical, and
  chips and stress at ±5 mm do not reach the ±0.4 mm band. Commercial rectangular spherical
  lenses exist (custom order; price not checked).
- The transmitter sheet height equals the collimator strip height. That is plenty for the
  receiver's 0.2 mm slice, and less stray light than a Ø75 beam. Paint the cut edges matte
  black, and put a 3 mm high slot baffle in each window frame so that the sheet hitting the
  part is not much taller than needed: light reflected off the part outside the slice can
  still reach the sensor after the edge glints, so less sheet means less veil.
- The v2 body (strip lenses 75 × 16 mm for L1 and the collimator, 40 × 12 mm for L2;
  mirrors 50 × 25 mm; windows 76 × 20 × 2 mm) fits these numbers. At the rx fold (Y 135)
  the beam is ±21 mm in X, so a 50 mm mirror leaves 4 mm per side.

## 2. Why not cylindrical lenses

A cylinder lens has power in X only. That is enough for the X measurement, but nothing
focuses in Z. The Z slice seen by a pixel is then set by the stop slit and the field-mask
slot on a straight line (closed form):

| Receiver | object Z slice | light |
|---|---|---|
| spherical strips (TLS-2d) | **0.19 mm** | 1 |
| cylinder lenses, 0.6 mm stop slit | 2.15 mm | ~1 |
| cylinder lenses, 0.1 mm stop slit | 0.53 mm | 1/6 |

The 0.3 mm groove and the shoulder targets need the 0.19 mm slice, so cylinders are
rejected for the receiver. Cylinder lenses with 75 mm length and f ≈ 200 mm are also not
commodity parts (catalogue cylinders found: 20 × 40 and 20 × 70 mm, f80).

## 3. Fold mirrors: what has to be adjustable

The receiver fold sits 74 mm before the stop (path Y 135, the v2 strip body; Y 148 gave
61 mm). A mirror tilt δ moves the focus at the stop by 2·δ·74 mm (law of reflection; checked in `test_compact.py`):

| Receiver fold tilt | focus shift at stop | telecentricity change, stop fixed | with stop re-centred | image shift on sensor |
|---|---|---|---|---|
| 0.5 mrad (0.03°) | 0.07 mm | 0.53–0.73 mrad | 0–0.22 mrad | 0–35 µm |
| 1 mrad | 0.15 mm | 1.06–1.45 mrad | 0–0.44 mrad | 0–70 µm |
| 2 mrad | 0.30 mm | 2.12–2.90 mrad | 0–0.88 mrad | 0–140 µm |

(1 mrad of telecentricity = 1 µm of edge error per mm of part depth; ranges = tilt in /
across the fold plane.)

- A printed seat (0.5–1° ≈ 9–17 mrad) would move the focus 1.3–2.5 mm, beyond the 0.6 mm stop.
  A machined seat (about 0.1° ≈ 1.7 mrad) still misses by 0.25 mm. **So the alignment cannot
  come from the part alone.** The body needs:
  1. **stop: X and Z adjustment ±1.5 mm** (fine screws or a slotted plate), aligned by
     nulling telecentricity with a pin moved in Y (procedure as TLS-1 `design.md` §7);
  2. **receiver fold mirror: tip/tilt ±1° on three push-pull screws**, so the stop
     adjustment stays small, and so a tilt across the fold plane can be re-centred (the stop
     only removes half of that, see table);
  3. **sensor: focus along the path ±2 mm, rotation about the path ±1°**, and X ±1 mm;
  4. **transmitter fold mirror: tip/tilt ±1°.** It only steers the illumination: the 3.10 mm
     source slit fills the stop with ±4.6 mrad margin, so ±2.3 mrad (0.13°) of tx mirror
     error costs nothing, and more dims one side of the field (corrected 2026-12-22, issue
     #129).
- The image shift from a fold tilt (70 µm per mrad on the sensor) is static, so the
  calibration removes it. A slow drift of the mirror is common to the part and the chuck
  edge, so the per-scan chuck datum (`compact.md` §5) removes it too. What is left is the
  scale change: 2.4 µm across the field per mrad, i.e. 0.02 µm for a 0.01 mrad drift.

## 4. Gaps

- Strip cutting is untested: a lens cut on the owner's tile saw should be checked for
  chipping and stress near the band (a polariscope check is enough).
- No price for commercial rectangular spherical lenses.
- The adjustments in §3 go into the machined body (body thread, issue #21 follow-up).
