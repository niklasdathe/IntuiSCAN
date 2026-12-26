# IntuiSCAN CAD: P1 bench prototype, P2 lathe head, cast-lens mould

Everything here is **modelled, fit-checked geometry**, not a built or measured device. Every dimension that is not
sourced is tagged `assumed` in `cad/gen/cad_params.yaml` and listed under "Unverified" below. The optical
prescription (positions, focal lengths, apertures, stop, field) is read from `params/tls1.yaml` at every build
(this build: version 0.2.0).

Tool: SolidCraft CLI 0.68.0 or 0.69.0 (`solidcraft-cli run` for geometry, STEP and STL, `inspect.interference` for the fit checks,
`snapshot` for the renders). Generator: Python in `cad/gen/`.

## Regenerate

```
# solidcraft-cli on PATH, or: export SOLIDCRAFT_CLI=/path/to/solidcraft-cli
# tarball: github.com/tangency-labs/solidcraft releases, solidcraft-cli-<ver>-linux-x86_64.tar.gz
git clone --depth 1 https://github.com/niklasdathe/linuxcnc-lathe-sim /tmp/lsim   # only for the lathe envelope (optional: cached)
python3 cad/gen/build.py all            # about 12 min: STL, 4 assemblies, checks, drawings, renders
python3 cad/gen/build.py stl            # printable parts only (+ docs/cad/printed-parts.md)
python3 cad/gen/build.py p1 p1c p2 mould --no-render   # assemblies + interference, no renders
python3 cad/gen/build.py p2             # one assembly with its renders
python3 cad/gen/tls2_layout.py          # TLS-2: trace the lens positions (needs the sim deps, ~1 min)
python3 cad/gen/tls2.py                 # TLS-2 one-piece printed body: STEP, STL, checks, renders (~1 min)
```

TLS-2 (the compact study design, docs/optics/compact.md) has its own generator and report: `docs/cad/tls2.md` (v1, one
printed U body) and `docs/cad/tls2v2.md` (v2: two machinable modules with strip lenses and adjustments,
`python3 cad/gen/tls2v2.py`, ~3 min). `python3 cad/gen/cutaway.py` (~2.5 min) renders the README cutaways
`docs/figures/cad/tls2v2_cutaway.png` and `tls2v2_cutaway_rx.png` from the same modules and beam envelopes.
A third design, the head housed in plain aluminium tube, is compared with TLS-1, v1 and v2.7 in
`docs/cad/concepts.md` (`python3 cad/gen/concepts.py --fe`, ~8 min per FE run; `concept_figs.py`, `concepts_fig.py`).
- **Bench alignment of v3** (issue #123): `docs/cad/tls2v3_alignment.md` (`python3 cad/gen/bench_v3.py` after `tls2v3.py`, ~1 min): fixture copying the tube floor, gauge pin on the spindle axis, lock, slide-in check.
- **Electronics box** (issue #128): `python3 cad/gen/saddle_box.py` (~10 s), described in `docs/electronics/saddle-box.md`.
- **Cables in the lathe** (issue #126): `INTUILATHE=/path/to/intuilathe python3 cad/gen/cable_lathe.py` (~1 min, needs `gmsh`): head, glands, cable runs and electronics box against the IntuiLATHE model in six poses.
- **Stiffness of the v3 receiver** (issue #139): `python3 cad/gen/tls2v3.py --fe-only` (~3 min with `pyamg`, 8 GB).
- **TLS-2 v3** (issue #102): both modules in 80 × 80 × 2 tube, detailed for cost: `docs/cad/tls2v3.md` (`python3 cad/gen/tls2v3.py`, ~1 min without the FE, ~9 min with it; `tls2v3_fig.py`).

Python packages: `pip install -r cad/requirements.txt` (numpy, scipy, shapely, matplotlib, pyyaml, Pillow). The lathe is read as **bounding boxes only** from the
`linuxcnc-lathe-sim` manifest and cached in `cad/gen/lathe_envelope.json` (instance names and boxes, no third-party
geometry); the 125 mm chuck in it belongs to the ModuLathe only (TLS-1 and the first TLS-2 design). The present head is checked with
the owner's Paulimot 4031, 100 mm in diameter, body 55 mm deep, 74.5 mm with jaws (IntuiLATHE `mechanics/params/spindle.yaml`). No lathe or chuck model is committed.

Outputs: `cad/sc/*.sc` (SolidCraft sources, replayable), `cad/step/*.step` (assemblies, mm; beams and lathe boxes
excluded), `cad/stl/*.stl` (one per printable part), `cad/reports/*.json`, `docs/cad/interference.md`,
`docs/cad/printed-parts.md`, `docs/figures/cad/*.png`.

## Layout used (tls1.yaml 0.2.0, path Y in mm, object plane Y = 0 holds the spindle axis)

| Station | Y | Note |
|---|---|---|
| source stencil 3.2 x 2.7 (LED + diffuser behind it) | -219.5 | collimator focus, set by tls1 `aperture_y_mm` (paraxial focus moved toward the lens) |
| collimator D75 f150 (Edmund #45-369) | -70 | convex side to the object, window frame on its front, window at -62 |
| receiver window | +62 | own holder (L1 is 87 mm behind it now) |
| L1 D75 f150 | +149.1 | object at its front focal plane (4f), cell on the rail |
| aperture stop 0.9 x 0.9 | 298.5 | derived: L1 flat vertex + BFL 141.6 - 4.975 (tls1 `stop_shift`) |
| L2 pair 2 x D50 f150, convex facing, 1 mm gap | 372.95 / 373.95 | EFL 75; centre at stop + 75 |
| field mask + TCD1304 pixel plane | 448.5 | derived paraxially: L2 centre + 75. `baseline.md` said about 350 (L1 at 70 then). The optics workstream owns the final value; a `sensor.y_mm` entry in tls1 overrides it |

P1 rail: 2040 profile, **816 mm** envelope (-288 .. 528), height 144 mm above the rail underside. Optical axis 60 mm above the rail top.

## P1 bench prototype (figures: `p1_iso`, `p1_iso_tx`, `p1_iso_rx`, `p1_exploded`, `p1_side`, `p1_top`, `p1_covered`)

![P1](../figures/cad/p1_iso.png)

Parts (all printed in black PETG/ASA unless noted, list with infill and orientation in `printed-parts.md`):
LED housing (starboard on a bought 40 x 40 x 20 heatsink, 5 mm to the opal diffuser, diffuser 5 mm in front of the stencil);
stencil carrier + plate + clamp for the source stencil and again for the aperture stop (X/Z by four M3 in 8 mm holes
on the plate, Y by foot slots with a focus stop and M3 push screw); collimator cell and L1 cell (D75, takes centre thickness
12.6 to 13.1 mm, seat bore D75.6, lip ID 73) with retainer/front frame and foam ring; window frame with four clips
(tx on the collimator front, rx on its own holder); L2 pair cell with retainer; sensor carrier + rotation ring (tilt of
the pixel line, +-6 deg) + X/Z plate + mask clip; V-block stage with two 90 deg V at y = +-15 for pins D0.5 to D20
(measured slice y = 0 stays free), or the between-centres option (two M6 cone-point uprights and a stepped test shaft);
two temperature-sensor clips (TMP117 breakout pressed on the collimator and L1 cells); light-tight covers in four segments
(felt seals at the rail notches). Fasteners: M3 heat-set inserts (hole 4.0 x 6.5 mm), M4 T-nuts in the 2040 slots.

### Assembly (P1)
1. Cut the 2040 rail to 816 mm (or two 400 mm pieces joined); mark the stations above on the rail from the object plane.
2. Press the M3 inserts into every part with a soldering iron (holes are modelled; see the part notes).
3. Slide a T-nut pair into each foot position, mount feet loosely (M4, slots give +-5 mm of Y focus).
4. Seat the lenses: foam ring, lens, retainer; flat side of the collimator on the lip, convex side of L1 toward the object.
5. LED: star onto the heatsink with thermal paste, heatsink on the housing plate, diffuser into the tube end.
6. Stencils: source and stop strips on the two dowel pins of the plate, clamp with four M3.
7. Sensor: board on the four standoff bosses of the X/Z plate, ring in the carrier, field-mask stencil under the clip.
8. Covers last; the sample hood lifts off for changing the pin.

### Mechanical alignment (figure `p1_alignment`)
Order matters; each step uses the previous one as the reference. Tolerances are targets, not measured.
1. Rail straight and level (spirit level on the profile, shim feet if needed).
2. Laser (or pinhole + LED) along the rail axis through the centre of the **collimator and L1 seats**: the beam must pass
   the lip centres within 0.5 mm in Y and Z (printed seats are centred on the foot, so check the foot tongues sit in the slots).
3. Source stencil at the collimator focus: Y by the focus stop until the beam, viewed on a screen 3 m away, stays the same
   size (collimation); X/Z until the spot is centred on the optical axis.
4. Window and object plane: set the V-block so the pin axis lies at Y = 0, height z = axis - 25 (tls1 `optical_axis_X_mm`
   gives the pin height under the axis).
5. L1: Y to the tls1 position (149.1) with the object at the front focal plane; check telecentricity on the stop later.
6. Stop stencil to the common focus (Y by the focus stop, X/Z centred; the optics workstream gives the shift of -4.975 mm from the
   paraxial back focus).
7. L2 pair, then the sensor: Y until the edge image of a pin of known diameter is sharpest; X/Z centred on the field;
   tilt ring until the pixel line is parallel to the image of the pin axis (the shadow edge is straight and parallel to the pixels).
8. Lock all screws, repeat steps 6 and 7 once, then close the covers.

## P2 lathe concept (figures: `p2_iso`, `p2_iso_back`, `p2_head_only`, `p2_end_view`, `p2_top`, `p2_exploded`, drawing `p2_integration`)

![P2](../figures/cad/p2_iso.png)
![P2 integration](../figures/cad/p2_integration.png)

Folded head on the **saddle** (carriage), independent of the cross slide: two aluminium head plates (10 mm) bolted to two
L-brackets that replace the bellows guards on both side faces of the middle plate (X = +-90, 8 mm spacers); the arms
run horizontally at the optical axis height (25 mm above the spindle axis, tls1 23.5 to 25), tx fold at Y = -115 and rx fold
at Y = +200 turn the beams up into two 2040 columns (source and stencil on the tx column, L2 pair and sensor on the rx column).
Windows sit at Y = +-62 in front of the Ø125 chuck radius. Shutter frames with an air knife and a servo blade protect each
window from chips and coolant. The two covers (ASA or 1 mm aluminium, printed in segments of at most 250 mm) are light-tight
shells that lift off upward for cleaning; the cover screws and their access are **not modelled** yet.

Key numbers (all from `interference.md`, ModuLathe v2 at its rest pose):
- head envelope X -200 .. +285 (485 mm), Z -0.5 .. 110 (110 mm along the spindle), from -160 (bracket foot) to +347 mm above the spindle axis;
- beam plane at Z = 52 (chuck face at Z = 3.0, so the measured plane is 49 mm from the chuck face; **the first 49 mm of a bar
  next to the chuck cannot be measured**; turn the bar around, or narrow the window frames, see gaps);
- clearance to the chuck 3 mm (window frames and shutter frames), 5.5 mm (covers); the saddle brackets touch the middle plate
  (intended, 8 mm spacer) and sit 0.5 to 5.5 mm from the carriage blocks, guards and top plate they bolt beside; no other head part
  is closer than 3 mm to any lathe box;
  to the tailstock (Z 344.5): 234 mm of free carriage travel in +Z from the rest pose;
- arms and columns are clear of the cross slide's swept volume because the head is carried at X = +-98..108 beside it
  (not checked over the cross slide travel, only at its rest pose: see gaps).

## Cast-lens mould (figures `mould_assembled`, `mould_exploded`)

![mould](../figures/cad/mould_exploded.png)

Epoxy plano-convex strip lens 75 x 20 mm, R = f(n-1) with n = 1.55 (assumed; measure on a coupon) cast between a replaceable
concave master (D90, any glass or polished-metal master of the right R, or a silicone replica) and a float-glass plate (flat side).
The dam insert follows the master sphere and forms the strip window with two vent grooves; three shims set the centre
thickness; two spring clamps hold the glass. Release agent on the glass and master; cure in the closed mould, level.
The R and thickness in `mould_*` come from `cad_params.yaml` (`mould:`) and `tls1.yaml` (f). A cast epoxy lens has +250 to +293
ppm/K focal drift (tls1 note): it is for the alignment and bench experiments, not for the final receiver.

## Unverified / gaps
- Every `assumed` entry in `cad_params.yaml`: 2040 slot undercut (modelled as a plain groove), heatsink 40 x 40 x 20, the TCD1304 board
  (75 x 35 x 1.6, holes 69 x 29) and the DIP package outline, TMP117 breakout (13 x 13 mm), window 80 x 80 x 2, M3 insert hole 4.0 x 6.5.
  Catalogue edge and centre thickness of the Edmund D50 f150 lenses (CT 5 mm taken from tls1) and of #45-369 (CT 12.7 mm from tls1,
  Thorlabs/Newport equivalents) are not read from the Edmund page.
- **Fold mirrors**: a 45 deg fold needs mirror length >= 1.414 x beam: the transmitter beam is 50 mm at the fold (needs 72 mm) and
  the receiver field beam 40 mm at Y = 200 (needs 57 mm). This design uses 50 x 75 x 3 mm, now the BOM item (Edmund #48-451,
  issue #9; the earlier #48-450 35 x 50 mm was too small). The transmitter fold has about 2 mm margin per end (70.7 mm footprint); #48-453 (75 x 100)
  is the next size up.
- Beam envelopes are full clear-aperture cones, not ray traces; the checks show geometric fit only.
- The window frames are 92 mm square because the cell/window family is shared with P1; the real beam is a thin sheet in Z, so a slot
  window (80 x 40) would let the beam plane move from Z 52 to about 26.
- Print orientation, infill and print times are settings to try; nothing was printed. STL files are as modelled (feet at z = 0).
- P2 was checked at the rest pose of the lathe and only against bounding boxes (not the real Z sweep of the carriage or the cross slide
  travel; `inspect.sweep_clearance` is the next step).
- The saddle bracket needs tapped M5 holes in the middle plate side faces (not in the ModuLathe model).
- STEP exports omit the lathe envelope and the beam bodies; the `.sc` files contain both.
