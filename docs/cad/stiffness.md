# TLS-2 v2.5: stiffness, weight and cost (issue #76)

All numbers here are **predictions** from a finite-element model, not measurements. Nothing has
been built or tested yet.

## Question

The owner asked to optimise the stiffness, the weight and the cost of the scanner body, by the
wall thicknesses and by its geometry, and to make sure by simulation that the optical
performance is only minimally affected.

## Model

- **Geometry.** The receiver module (tray and cover) and its saddle bracket. Both are voxelised at
  h = 2 mm from the same prisms the CAD generator (`cad/gen/tls2v2.py`) sends to SolidCraft. The
  bracket comes from one function, `bracket_shapes()`, used by the CAD and by the model.
  - Holes, fillets and threads are left out.
  - Tray and cover are bonded across the flange: the 13 cover screws are taken as a rigid joint
    (an assumption).
- **Material.** 6082-T6, with E 70 GPa, ν 0.33 and ρ 2.70 g/cm³ (class values, assumed).
- **Supports and masses.**
  - The bracket base is clamped, with the carriage saddle taken as rigid (an assumption).
  - Lenses, mirror, stop carrier, sensor board and window are lumped masses (0.215 kg) on their
    seats.
- **Solver.** Our own hex8 voxel elements (`sim/mech/fe.py`).
  - The static solve uses conjugate gradients with an algebraic multigrid preconditioner.
  - The modes use a shift-invert Lanczos eigensolver.
- **Solver check.** The solver is checked against beam theory (`sim/mech/tests/test_fe.py`):
  - The tip deflection of a cantilever is about 4 % too stiff with four elements through the
    thickness, and about 13 % with two.
  - The first bending frequency is within 1–4 % of the textbook value (Blevins, table 8-1).
  - The 3 mm walls are only one or two voxels thick, so the module's own bending is
    underestimated by up to about 13 %. That bending is below 1 µm/g (see below).
- **From deformation to edge error.**
  1. Each optic's rigid motion (shift and tilt) is fitted to the nodes of its seat.
  2. Elements behind the fold are unfolded through the moved mirror.
  3. The motions go into the real-ray receiver model (`TracedReceiver`) as a perturbation.
  4. The change of the traced image is turned into an edge error dX in object space over the
     whole field.
- **Load.** 1 g along each axis. This stands for vibration and carriage acceleration.
  - The static sag under gravity is the same at calibration and at every scan, so it calibrates
    out.
  - A uniform dX is a shift of the whole head. The chuck datum band, read on every scan, takes
    out the slow part of it.
  - The span of dX across the field is a scale error, which no datum removes.

## Finding: the bracket post, not the walls

![deflection](../figures/stiffness/deflection_x.png)

The module itself is stiff: it bends less than about 1 µm/g at the optics. The 10 mm bracket post
of v2.4 tilts the whole receiver, so the first mode is at **39 Hz**. That is inside the spindle
speed range: 2340 rpm. Under 1 g across the bed the edge moves by 113 µm, with a 1.0 µm span
across the field.

![modes before](../figures/stiffness/modes_before.png)

## Variants

![variants](../figures/stiffness/variants.png)

![edge error](../figures/stiffness/edge_error_field.png)

| variant | Al mass (kg) | f1 / f2 / f3 (Hz) | dX max per g, x / y / z (µm) | span per g, x / y / z (µm) |
|---|---|---|---|---|
| v2.4: 10 mm post, walls 4, flange 8 | 1.406 | 39 / 67 / 90 | 113 / 9.2 / 16.3 | 1.04 / 0.024 / 0.17 |
| walls 3, flange 6 only | 1.250 | 42 / 71 / 95 | 101 / 8.2 / 14.2 | 0.93 / 0.022 / 0.17 |
| 20 mm post | 1.541 | 104 / 117 / 157 | 16.6 / 5.1 / 3.1 | 0.149 / 0.007 / 0.050 |
| 20 mm post, taper 15 | 1.684 | 137 / 167 / 215 | 6.9 / 3.8 / 2.1 | 0.054 / 0.006 / 0.043 |
| 30 mm post, taper 20, walls 3, flange 6 | 1.722 | 180 / 259 / 357 | 2.1 / 2.1 / 1.0 | 0.013 / 0.005 / 0.051 |
| same, two windows, 6 mm ribs | 1.608 | 117 / 148 / 295 | 2.6 / 5.1 / 1.4 | 0.015 / 0.005 / 0.051 |
| **v2.5: 8 mm ribs, base slimmed to the post** | **1.447** | **128 / 171 / 311** | **2.3 / 4.1 / 1.2** | **0.015 / 0.005 / 0.051** |

Masses count the receiver module and its bracket in aluminium. The tx module was not modelled:
it carries no imaging optics, so its motion only moves the illumination.

## Adopted (v2.5)

| | v2.4 | v2.5 |
|---|---|---|
| Module walls / flange band (mm) | 4 / 8 | 3 / 6 |
| Bracket post | 10 mm straight | 30 mm at the top, 50 mm at the foot, two windows with 8 mm ribs and a diagonal |
| Bracket base | 10 × 75 mm | 10 × 75 mm, plus a foot under the post only |
| tx (source) bracket | 10 mm straight | 20 mm straight: it carries no imaging optics, so its motion only moves the illumination |

- **Geometry.** The post is a triangulated frame, milled as a 2.5-D profile from one side. The
  window corners are R3, for a Ø6 cutter.
- **Stiffness.** f1 goes from 39 to 128 Hz, which is above 6000 rpm (100 Hz). The x edge error
  goes from 113 to 2.3 µm/g (49 times smaller), and the span from 1.04 to 0.015 µm/g. The worst
  axis is now y, along the spindle, at 4.1 µm/g.
- **Weight.** The receiver module is 156 g lighter. Its bracket is 197 g heavier. Together that
  is +41 g (+3 %).
- **Optics.** The optics are not moved: the pockets that hold them are unchanged, and the walls
  are grown outwards from them. The nominal optical performance is therefore unchanged.
- **Cost.** The full CAD run (docs/cad/tls2v2.md) puts the machined and printed parts at 1987 g of
  aluminium, down from 2242 g, and 736 cm³, down from 830 cm³. The module stock blocks are
  unchanged, because the outline stays the same: the thinner walls save cutting volume, not bar
  stock. The rx bracket block grows from 146 × 81 × 35 to 146 × 81 × 80 mm. In total the bar
  stock goes from €169 to €186 (+€17, at an assumed €12/kg; machining is not priced).
- **CAD checks.** 0 solid overlaps and 0 unintended beam contacts. The Z sweep is clean, with
  4.29 mm to the spindle housing (v2.4: 4.16). The least thread engagement is 4.12 mm (unchanged).

## v2.6 re-check (issue #79)

v2.6 changes the covers: they are no longer cored from the outside, and their top steps down with
the pocket roofs. The model gives f1 128.1 Hz (v2.5: 128.3), an edge shift of 2.33 µm/g across the
bed (2.32) and a structure mass of 1.452 kg (1.447). No inside ribs are needed. The results are in
`cad/reports/stiffness/v2.6.json`.

## v2.7 re-check (issue #81)

v2.7 adds drain chamfers for the slant bed and moves five cover screws to go in from below. The
model gives f1 126.7 Hz, 2.40 µm/g across the bed and a structure mass of 1.482 kg. The results are
in `cad/reports/stiffness/v2.7.json`.

The head tilts with the bed, but the loads stay in the head frame. Steady gravity at any angle
calibrates out, and the 1 g results along x, y and z combine linearly for any direction.

## Shortfalls and assumptions

- The rigid saddle and the bonded flange make the model too stiff. The real f1 will be lower.
  Measure it with a tap test once the head is built.
- The y load (carriage feed) is now the largest edge error, at 4.1 µm/g. At a typical feed
  acceleration of 0.05 g (assumed), that is 0.2 µm. At resonance it is amplified by the damping
  factor, which is not known.
- The tx module and its bracket use the same bracket function. Only their mass and their
  collisions are checked, not their modes.
- Machining cost was not priced. Only the stock sizes are reported.

Reproduce:

```
python3 cad/gen/stiffness.py --label proposed --out cad/reports/stiffness/proposed.json --fields /tmp/proposed.npz
python3 cad/gen/stiffness_figs.py DIR    # DIR holds <label>.json, <label>.npz and figs.json
```

About 5 minutes and 8 GB of memory per variant. The figures need the `.npz` field files of the
base and proposed variants (not committed, about 20 MB each).
