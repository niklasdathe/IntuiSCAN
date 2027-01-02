# A bench that sets the receiver by itself

Setting a receiver by hand is the largest block of hand work in the scanner (issue #222). This page says how a bench
with motors could do it, how well that works in the simulation, and what a gripper needs at each screw and slot.

Every result here is a **prediction** of the ray-trace model. Nothing has been built.

## How it works

The receiver plate lies open on the bench of [`tls2v3_alignment.md`](../cad/tls2v3_alignment.md). Its sensor is read live.
The bench reads six signals, works out from the design alone how far each part is off, moves the parts, and reads again.
Two to three corrections are enough.

| motor | signal that shows its error |
|---|---|
| mirror, turn | where the middle of the field lands on the sensor |
| mirror, tip | the height at which the pixels look, found with the end face of the pin |
| stop, across the beam (X) | both edges move alike when the pins move ±5 mm along the beam |
| stop, along the beam | the two edges move by different amounts in the same test |
| stop, up and down (Z) | the middle of the range over which the light stays constant |
| sensor, focus | the edge moves when the stop moves ±0.3 mm across; a sharp edge stays (as in the autofocus of a camera) |

Two pins make the edges. A Ø10 pin sits with its centre 2 mm above the spindle axis, so its lower edge is at X −3. On the
axis its edge would be at X −5, and lenses that enlarge too much put that beside the sensor. After two corrections a
second pin comes in, with its edge at X 45. If it is there from the start, some receivers never show both edges
and stay badly set.

## Result

120 receivers with cheap lenses (focal lengths ±5 %) and parts screwed on by hand
(`python -m sim.optics.studies.bench_align --n 120`, 5 minutes on 4 cores):

![simulated receivers set by the bench](../figures/optics/bench_align.png)

| median / 95 % of the receivers | stop fixed along the beam (for comparison) | stop also moves along the beam, one pin | the same, two pins |
|---|---|---|---|
| largest slant of the light in the field, mrad | 13.0 / 26.1 | 4.2 / 6.9 | 3.6 / 4.2 |
| largest blur, waves (limit 0.25) | 0.048 / 0.058 | 0.049 / 0.059 | 0.049 / 0.065 |
| worst error on D after calibration, µm (target 3) | 1.7 / 3.8 | 0.86 / 1.39 | 0.83 / 1.32 |
| the same after the glue has moved the parts, µm | 1.6 / 3.8 | 0.89 / 1.44 | 0.84 / 1.33 |

- All 120 see the whole field (−3.5 to 50.5 mm).
- **The stop must also move along the beam.** Without that, about one receiver in eight misses the 3 µm. The foot of the
  stop carrier therefore has slots of ±6 mm along the beam (issue #242).
- The second pin mostly helps the worst receivers. The gain on D is small.
- Largest travel used with two pins: mirror 7.8 mrad turn and 3.2 mrad tip, stop 0.5 mm across, 0.3 mm in height and
  4.5 mm along the beam, focus 2.9 mm. The slots cover all of it.
- The X slots of the sensor board can stay in the middle. The mirror does the same job.

## What a gripper needs

Read from the CAD (`cad/gen/tls2v3.py`). The slot ends are the only end stops. The sheet carriers have a notch
of 6 × 1.5 mm in each long edge of the foot, so a jaw cannot slip along the beam.

| part | screws | travel | where to grip, what is missing |
|---|---|---|---|
| mirror mount | 2 × M3 pull, 1 × M3 push, all from above | ±2.9° turn; the push screw tips it | the two sawn ends of the angle, 30 mm apart; they stand out 2.5 mm beyond the glass. The push screw has a hex socket |
| stop carrier | 2 × M3 from above | ±1 mm across, ±6 mm along the beam | notches in the foot, 25 mm apart |
| stop foil | 2 × M3 from the side | ±1.75 mm in X and Z | a hole or tab for a pin; the side screws need an angled driver |
| sensor carrier | 2 × M3 from above | ±5 mm focus, ±1.5 mm X | notches in the foot, 25 mm apart |
| sensor board | 4 × M2.5 from the side | stays in the middle | nothing |
| illuminator slit carrier | M3 from above | ±5 mm focus, foil ±1.5 mm | notches in the foot, 38 mm apart |

Every slot also needs room for the glue dot and the UV light beside the gripper.

## What is assumed or missing

- Assumed: errors of hand assembly (mirror 5 mrad, stop 0.5 mm, focus 1 mm), noise of an edge 0.02 px, motor errors of
  0.005 mm and 0.05 mrad plus 2 % of the way, glue shift 0.05 mm and 0.5 mrad (all one sigma).
- The illuminator is not simulated. Its slit and mirror are set against a finished reference receiver.
- The minutes of hand work are still an estimate. The procedure has to be timed once on real parts.
