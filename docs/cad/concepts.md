# Third design: the TLS-2e head in plain aluminium tube (issue #97)

Status: **concept study, modelled only**. Every number on this page is a **prediction** from
the models named beside it, or an **assumption** where it says so; nothing has been built or
measured. Study code: `cad/gen/concepts.py` (geometry, masses, pour test, clearance, FE),
`cad/gen/concept_figs.py` (renders), `cad/gen/concepts_fig.py` (comparison). Results:
`cad/reports/concepts/*.json`.

The optics are unchanged: the TLS-2e layout of `tls2v2.py` (L1 f200 + f150, L2 2 x f80,
274 mm, folds at x 128.4 / -102). Only the housing changes, and it is judged by the same
voxel FE (`sim/mech/fe.py`), pour test (`cad/gen/traps.py`) and lathe envelope as v2.5 to v2.7.

![K1: receiver and illuminator tubes, optics plate inside, end caps, v2.7 saddle brackets](../figures/concepts/K1_iso.png)

## The idea

The v2.7 head is four deep-pocketed trays and covers, each milled from a 45 mm block in two
setups, sealed by a cord gasket around a long flange with 22 cover screws. Most of that
material and machining only makes a closed box around the light path. A closed box can be
bought: an EN 755-9 rectangular aluminium tube.

- **Receiver**: 100 x 100 x 2 tube, 209 mm long. **Illuminator**: 80 x 80 x 2 tube, 148 mm (K1s,
  see below; the first study used 100 x 60 x 2, which is not a listed size).
  Listed sizes: a German eBay stockist cuts 100 x 100 x 2/3/4/5, 100 x 60 x 3/4 and 80 x 80 x 3/4
  to length; Lemu lists 80 x 80 x 2 (EN AW-6060/6063). Prices not read, so the same assumed
  EUR 12/kg as the plate.
- Inside each tube a **flat optics plate** (10 mm floor; lens seat rails left standing from
  14 mm plate), bolted through the tube floor to the saddle bracket. All optics are mounted and
  aligned on the plate on the bench, then the plate slides into the tube.
- **Two flat end caps** (4 mm plate, laser or waterjet cut) on face gaskets, clamped by four M3
  tie rods inside the tube corners. The rear cap carries the cable gland.
- The **window** sits behind a 64 x 24 slot milled in the tube side wall, sealed against the
  inside face by a clamp frame.
- **Adjustments** as in v2.7 (mirror tip/tilt, stop X/Z, sensor focus/X, slit focus), reached
  with the plate out, or from below through sealed holes in the tube floor.

To keep the tube's flat side wall clear of the spindle housing (D125) and of the lathe thread's
D110 cartridge at every Z, both windows move from |x| 60 to **66.5** (4 mm radial clearance at
any Z). The receiver window is a flat plate in the telecentric object space, so its position
along the axis does not change the imaging. The illuminator collimator moves out by 3.5 mm to
make room; the slit moves 3.5 mm along the arm so that the slit stays at the collimator focus.

Three ways to build the box were modelled:

| | K1 tube + plate (recommended) | K3 bare tube | K2 plate + U lid |
|---|---|---|---|
| box | closed tube, 2 mm | closed tube, 3 mm | 13 mm plate floor + U lid 3 mm |
| optics on | one plate per module | separate holders bolted through the tube floor | the floor plate |
| seal | 2 face gaskets per module | 2 face gaskets per module | 2 long lid seams + 2 end gaskets |

![K3](../figures/concepts/K3_iso.png)
![K2](../figures/concepts/K2_iso.png)

## K1s: the illuminator in 80 x 80 x 2 (issue #99)

The 100 mm height was set by the Ø75 lenses and the 75 x 35 sensor board standing upright.
The lenses only use the telecentric field: the receiver ray trace passes every field point down
to a 60 mm aperture and cuts the field edges at 58 mm (`sim/optics/tests/test_l1_crop.py`), so a
Ø75 strip cut to **66 mm** along the field keeps 3 mm a side. The illuminator has no sensor board,
so with its collimator strips cut to 66 mm it fits an 80 x 80 x 2 tube (76 mm inside). Its parts:
mirror (56 tall), slit carrier, diffuser and the 40 x 40 heatsink all fit.

- Result: 58 g less aluminium, the illuminator 20 mm lower and 20 mm narrower, still dry to
  60°, 4.0 mm on the ModuLathe sweep and 6.0 mm beside the D110 cartridge folded back. The
  receiver module, and with it the FE result, is K1's unchanged.
- The receiver does **not** fit 80 x 80 x 2 with the current sensor board: 35 mm wide it reaches
  x 146 against 144.5 inside, and 75 mm tall it leaves no room in 76. The TCD1304 package is
  41.6 mm long, so a board of about 50 x 25 mm would fit; a smaller SMD board exists (hackaday.io
  project 9829) but its size was not found. Until then the receiver stays 100 x 100 x 2.
- 80 x 80 x 3, the size most shops list, weighs 2.49 kg/m against 2.12 kg/m for 100 x 100 x 2,
  so it saves nothing.

![K1s](../figures/concepts/K1s_iso.png)

## Requirements and results

All designs: field -6.75 .. 53.75 mm radial (TLS-1: -4.4 .. 51.4), same optics as v2.7 except
where TLS-1 and TLS-2 v1 had their own.

K1s is K1 with the 80 x 80 x 2 illuminator: 2557 g, otherwise as K1 below.

| Requirement | TLS-1 | TLS-2 v1 (printed U) | v2.7 machined trays | **K1 tube + plate** | K3 bare tube | K2 plate + U lid |
|---|---|---|---|---|---|---|
| fits ModuLathe over the Z sweep (least gap) | 3.0 mm to the D125 chuck | modelled, 0 overlaps | 4.29 mm (exact B-rep) | **4.0 mm** (voxel, ±1 mm) | 4.0 mm | 4.0 mm |
| reference scans (plate land Z -62, chuck band Z +2) | not checked | not checked | yes | **yes** | yes | yes |
| arms folded back beside the headstock, lathe thread's D110 layout | - | - | fits, 5.5 mm | **fits, 6.0 mm** | 6.0 mm | 6.0 mm |
| sealed | printed lids, foam | printed lids, foam | cord gasket on a long flange, 22 screws | **2 flat gaskets per module** | same as K1 | 2 long seams (weakest) |
| standing water at 45° / 60° tilt | not tested | not tested | 0 / 524 mm² | **0 / 0** | 0 / 0 | 0 / 0 |
| first mode, receiver module (≥ 100 Hz) | not analysed | not analysed | 126.7 Hz | **119.7 Hz** | 107.6 Hz | not run |
| edge error at 1 g along X | not analysed | not analysed | 2.40 µm | **3.13 µm** | 3.60 µm | not run |
| aluminium, both modules + brackets | (printed head) | 667 g PETG + brackets | 2017 g | **2615 g** | 2529 g | 2895 g |
| stock at EUR 12/kg (assumed) | - | - | EUR 186 | **EUR 90** | EUR 87 | EUR 93 |
| made parts | many printed | 3 printed + 2 brackets | 14 | **17** | 18 | 17 |
| deepest pocket / machining | printed | printed | 41 mm pockets, L/D to 8, 2 setups per tray and cover | **none: sawn tube, 1 slot, 2-D cut caps, plate seats ≤ 4 mm** | as K1 | 13 mm plate, 2-D lid |
| largest part vs 256 mm print bed | - | 324 mm (over) | 233 mm | **209 mm** | 209 mm | 221 mm |

![Comparison](../figures/concepts/compare.png)

Notes on the numbers:

- **Stiffness** is the same FE as `docs/cad/stiffness.md`: receiver module and its bracket,
  base clamped, optics as lumped masses at their seats, holders and screwed joints taken as
  bonded (an assumption). The 2 mm tube wall is one voxel thick at h = 2 mm, which makes it too
  stiff in the model. To test whether that matters, K1 was rerun with a 4 mm wall: f1 *falls*
  to 106.5 Hz (heavier, same bracket). So the bracket post sets f1, as found in v2.5, and the
  tube is not the weak part. With the pad moved to 6..30 mm from the beam plane (a lathe-thread
  question), K1 gives 112.8 Hz and 2.8 µm per g.
- **Mass**: K1 is about 600 g heavier than v2.7. The v2.7 shells follow the pockets with 3 mm
  walls; a tube is a full 100 x 100 box. The extra mass is why f1 is 7 Hz lower.
- **Stock** counts the tubes per metre, the plates and caps as cut blanks, and carries the v2.7
  stock for the brackets (EUR 53), mirror mounts and carriers unchanged. The brackets are now
  more than half the stock cost. Machining time, the larger saving, is not priced.
- **Clearance** of the concepts is from voxel surface points (h = 2 mm) against the ModuLathe
  envelope boxes. v2.7's 4.29 mm is SolidCraft's exact check. On ModuLathe the bracket touching
  the saddle (0.5 mm) is the mounting face.
- **Pour test**: flat tube faces and flush caps leave no step corner. That holds to 60°, where
  v2.7 still holds 2 mm of water behind its chamfers. Holes are not seen by the test (#85).

## Arms folded back beside the headstock

Folding both arms toward the headstock (y -> -y) puts the receiver 188 to 196 mm behind the
beam plane.

- **ModuLathe:** this collides with the headstock block (|X| ≤ 80) and the X drive at every
  scan pose before Z +80, so both reference scans are lost.
- **Lathe thread's single-plate layout** (round D110 cartridge, belt guard ±45 at Z -215..-184,
  cradle below; provisional data, 2026-12-21): both modules stay outside radius 66. The least
  gap is 6.0 mm to the belt guard at the master-land scan and 8.2 mm to the cradle.

![Folded back beside the D110 cartridge, end view](../figures/concepts/K1_folded_cartridge_end.png)
![Folded back, iso](../figures/concepts/K1_folded_cartridge.png)

## Verdict

**K1** meets every requirement that v2.7 meets.

What it gains:
- It halves the stock cost.
- It removes every deep pocket and the long gasket flange.
- It stays dry to 60°.
- It fits beside a slim cartridge headstock with the arms folded back.

What it costs:
- About 600 g of mass.
- 7 Hz of first mode.
- 0.7 µm per g of edge error, still inside the ≥ 100 Hz target.
- Three more (simple) made parts.

K3 saves the plate but loses 12 Hz and makes alignment awkward inside a closed tube. K2 is
heaviest and has the longest seams.

Next steps, if K1 is adopted:
1. Full CAD with fasteners, gaskets and the window clamp (as `tls2v2.py`), with the exact
   SolidCraft interference sweep.
2. Carriers and mirror mounts cut from extruded angle.
3. A bracket that suits the lathe thread's saddle tongue and bridge instead of the ModuLathe
   bracket.
