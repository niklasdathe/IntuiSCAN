# TLS-mini CAD (issue #18): compact 1:1 bi-telecentric head, P1-mini bench and P2-mini on the ModuLathe v2

Modelled, fit-checked geometry only: nothing is printed, built or measured. All mechanical dimensions are the generator's own
and **assumed** until a part is in hand. Optics (lens, positions, field) are read from `params/tlsmini.yaml` 0.1.0 at every build:
three identical N-BK7/K9 double-convex lenses D40, EFL 80, R 81.3, CT 8 (Edmund #33-419 prescription), L1 vertex at Y 76.87,
stop at Y 158.44, sensor at Y 317.57, collimator vertex at 40, source plane at -121.6, optical axis 11.5 mm above the spindle
axis (field X -3.1 .. 26.1), windows at +-33. Prices and parts: `docs/bom/mini/bom-mini.md`.

## Regenerate

```
# solidcraft-cli 0.68.0 on PATH or SOLIDCRAFT_CLI=...   (see docs/cad/README.md); needs numpy pyyaml matplotlib Pillow
python3 cad/gen/build.py mini --no-render   # 10 STL, 2 assemblies (.sc, STEP), interference + clearance reports, about 4 min
python3 cad/gen/build.py mini               # the same plus the 8 renders, about 8 min
python3 cad/gen/build.py mini-stl           # printable parts and docs/cad/mini-printed-parts.md only
python3 cad/gen/build.py mini-render        # renders only
python3 docs/bom/mini/bom_mini_totals.py    # BOM totals; python3 docs/bom/mini/stencil_mini.py: stop table for f = 80
```

Code: `cad/gen/mini.py` (separate module; the TLS-1 builds `p1 p1c p2 mould` are untouched: `build.py` only gained a `mini*`
branch). Outputs: `cad/mini/*.stl` (10 printable parts), `cad/step/mini_p1_bench.step`, `cad/step/mini_p2_lathe.step`,
`cad/sc/mini_*.sc`, `cad/reports/interference_mini_*.json`, `cad/reports/mini_printed_parts.json`,
`docs/cad/mini-printed-parts.md`, `docs/figures/cad/mini_*.png`. The ModuLathe is read as bounding boxes from
`cad/gen/lathe_envelope.json` (no third-party model).

## Design

Each arm is **one printed L-shaped housing** (square 56 x 56 mm section, 4 mm walls, cavity 44 x 44) with fixed lens seats:
the lens drops in from the cavity side, its curved rim (r = 18.5 mm) rests on a printed lip, a 4 mm ring through 1 mm foam
clamps it, three radial M3 set screws lock the ring. Window frame (25 x 50 x 1 mm slide glass), baffle pockets in the
corridors, one 45 deg first-surface mirror (40 x 30 x 2) glued on a printed 45 deg wall. Light path (arm frame, mm from the
object plane): window 33 | receiver: L1 76.9..84.9, mirror at 124.9, stop 33.6 above the fold (path 158.4), L2 107.1..115.1
above the fold, sensor 192.7 above the fold | transmitter: collimator 40..48, mirror at 70, source stencil 51.6 above the fold.
The receiver vertical leg is a second printed tube (joint ears, 2 x M3). Adjustable: the stop holder (X/Z by two M3 in 7 mm
holes, +-1.8 mm; Y by sliding the stencil strip and one lock screw; focus by shims) and the sensor carrier (3 push-pull M3
points: focus and tilt). The source stencil, lenses and mirrors are fixed. Both arms are tied by one 10 mm aluminium bridge plate
under the part (U-frame), legs on 4 x M4 each.

P1-mini: the head stands on its bridge (rubber feet, 4 x M4 to be added) with two printed 90 deg V-blocks 30 mm apart (the
measured slice stays free); nominal pin D10 sits on the beam axis, pins D4..D16 move the pin axis by up to +-3.6 mm
(field 29 mm). P2-mini: the same head on two saddle brackets (TLS-1 geometry) at the ModuLathe v2 carriage.

## Envelope vs TLS-1 (modelled)

| | TLS-mini | TLS-1 (`interference.md`) |
|---|---|---|
| P1 bench, x (beam) x y (spindle) x z (up) | **283.9 x 110.0 x 287.2** mm | 816 mm rail, 144 mm high |
| P2 on the lathe, incl. brackets | **283.9 x 110.0 x 375.2** mm = 11.7 L bounding box | 485.0 x 110.5 x 507.1 mm = 27.2 L |
| beam plane to chuck face (Y 3.0) | **33 mm** (beam plane Y 36) | 49 mm |

The target "much smaller" is met in x and z (59 % / 74 % of TLS-1, box 43 %), but the head is **still 375 mm tall** on the
lathe because the receiver leg is 4f long. A second fold or a lens of EFL 60 (BOM and optics permitting) would shorten it.

## Lathe clearances (ModuLathe v2 boxes + D125 chuck, `inspect.clearance`, rest pose)

0 overlaps. Nearest lathe parts: all saddle-bracket contacts as in TLS-1 (MiddlePlate 0.0 and HGH20CA 0.5 are the intended
bolt-on faces, TopPlateGuard 2.0, HGW15CC 3.0, HM10_57 4.5, MiddlePlateBellow 5.5, TopPlate 5.5); **chuck face to the nearest head
part (nose, window frames, bridge): 5.0 mm**; window frames to a D50 test part (Y 3 .. 153): 5.0 mm; the bridge (z -72..-62) is 8 mm
above the cross-slide TopPlate (z -80) and stays behind the tool post (Y < -19.5). Windows 66 mm apart: parts up to D50 leave 8 mm
each side. Not checked: the moving carriage and cross slide sweep, tailstock near the stop of Z travel, the D125 chuck jaws
open beyond D125.

## Interference (generated, `cad/reports/interference_mini_*.json`)

P1-mini and P2-mini: solid vs solid **0** overlaps (more than 1 mm3; 29 and 28 solids), the 3 mm thick imaging slab (field
+-16 mm x b +-3 mm, mirror-clipped) against everything: **0 unintended** contacts, 12 intended (lenses, windows, mirrors, stop,
mask, sensor, stencil, diffuser, pin or D50 part). Two real bugs were found and fixed on the way: the lens dome cut into the
seat wall (dome recess added), and the CDIP-22 package overlapped the sensor tube (wider last 8 mm).

## Renders

`mini_p1_iso`, `mini_p1_side` (bench with V-blocks and pin), `mini_exploded` (fully exploded), `mini_beam` (printed parts ghosted
over the field envelope), `mini_p2_iso`, `mini_p2_end`, `mini_p2_top`, `mini_p2_chuck` (on the lathe, lathe boxes ghosted).
![iso](../figures/cad/mini_p1_iso.png) ![lathe](../figures/cad/mini_p2_iso.png) ![exploded](../figures/cad/mini_exploded.png)

## Assembly steps

1. Print the 10 parts (`mini-printed-parts.md`; black PETG/ASA, 25 % infill, supports in bores); ream the lens seats with the
   lens as gauge; fit M3 heat-set inserts.
2. Receiver nose: slide window glass into the frame, screw the frame on (4 x M3); drop L1 through the cavity onto the lip, foam
   ring + retainer, 3 set screws; glue the mirror on the 45 deg wall; fit the stop holder (strip with the f = 80 stop aperture).
3. Tube on the nose (2 x M3 ears); L2 from below onto its lip, retainer; mask clip and TCD1304 board on the sensor carrier
   (4 inserts), carrier on the three push-pull screws with springs.
4. Transmitter nose: window, collimator, mirror; source stencil strip on the top face, LED cap with diffuser, LED star and
   heatsink.
5. Legs onto the bridge plate (4 x M4 each); P1: V-blocks on the bridge, pin on the V; P2: brackets on the carriage, bridge on the
   brackets (2 x M5 each).
6. Focus: the sensor carrier for sharp edges (pin on the V), the stop holder for telecentricity (equal edge position when the
   pin is moved along the beam, 2 mm steps). Procedure not tested.

## Unverified / gaps

- Every mechanical dimension (wall 4, lip radius 18.5, set-screw ring, mirror 40 x 30, insert holes 4.0 x 6, carrier sizes) is
  `assumed`; lens CT and diameter tolerances (D 40 +0/-0.2, CT +-0.1) are not modelled; the seats were not printed.
- Lens: commodity K9 D40 f80 listing not found, so price/EFL tolerance (+-5 %) are assumed; DCX #33-419 EU price not read.
- Stray light: baffles are geometric pockets, not simulated; the printed walls must be matt black and tested for transmission.
- Mirror clear size vs the beam bundle at the transmitter fold (about 27 mm cone) is paraxial only; mirror flatness unspecified.
- Thermal and stiffness of the PETG housing and a 285 mm bridge are not analysed; the sensor tube is 190 mm of cantilever above the
  fold.
- Beam plane is 33 mm from the chuck face: stick-out of parts is short (TLS-1: 49 mm).
- Part up to D50 gives one visible edge only (field to X 26.1); bench V-blocks give both edges up to about D29.
- Saddle bracket M5 holes in the MiddlePlate are to be drilled (unverified); TLS-1 bracket reused.
- No section view of the lens seats is rendered; STEP/STL files were not opened in another CAD system.
