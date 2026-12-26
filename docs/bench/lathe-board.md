# Lathe board: bring-up test

Issue #209. Status: **written from the design and the datasheets, never carried out.** Do L1 to L4 on the bench, L5 in the lathe's cabinet.

![board](../figures/electronics/lathe_board_front_back.png)

Limits are **sourced** from a datasheet or manual, **calculated** in `electronics/lathe_board/design.py`, or **assumed**.
Plugs, pins and the drive's settings: [lathe-board.md](../electronics/lathe-board.md).

**You need:** bench supply with a current limit, multimeter, oscilloscope with two channels, function generator, an 8.2 Ω 5 W resistor,
the spindle encoder, for L5 a tested [carrier board](carrier-board.md) and both chain cables.

## L1. Supply, nothing else connected

1. No supply: the multimeter must not beep between J5 pins 1 and 2.
2. Set the supply to 5.20 V and 100 mA, + to J5 pin 1. The current must stay below **100 mA** (the receiver chip needs up to 70 mA,
   **unverified**).
3. J4 pins 1 and 2 to pins 3 and 4: within 0.05 V of J5.

## L2. The fused 5 V

1. Raise the limit to 1 A. Load J4 (pin 1 to pin 3) with the 8.2 Ω: about 0.63 A.
2. J5 to J4: **0.20 V or less** lost (fuse 0.21 Ω, **unverified**, at 0.63 A: 0.13 V calculated).
3. With the 2 m chain cable between J4 and the resistor: **4.75 V or more** at the resistor with 5.15 V at J5 (4.86 V calculated).
4. Take the resistor away. Short J4 pin 1 to pin 3 through an ammeter, supply limited to 3 A, for ten seconds: the fuse must cut the
   current, and the 5 V must come back by itself a minute after the short is gone. The voltage at J1 pin 1 (encoder) may fall during the short.

## L3. Spindle signals

Encoder on J1, J2 open, turn the encoder slowly by hand.

| Measure to ground | Pass | Kind |
|---|---|---|
| J2 pins 2, 3, 4, high | 4.5 V or more | 2.2 kΩ to 5 V |
| same, low | 0.4 V or less | sourced: encoder, open collector |
| J4 pins 5, 6, 7 | the same level as J2, not inverted | design |

Then 100 kHz square wave from the generator (open collector, or 0 to 5 V) on J1 pin 3. J2 to J4: delay **1.5 µs or less** (1.2 µs calculated).

**The short test.** Join J4 pins 5, 6 and 7 to GND, one after another, while the encoder turns. J2 must not change:
low 0.4 V or less, high 4.5 V or more. Threading depends on this.

## L4. Z signals, without the drive

Two 1.5 V cells or the generator between a + and a − pin of J3. No other connection.

| J3 | J4 pin | Pass |
|---|---|---|
| pin 1 (A+) 1.5 V above pin 2 (A−) | 8 | 2.4 V or more (sourced, receiver chip; the carrier board needs 2.0 V) |
| polarity swapped | 8 | 0.5 V or less |
| same for pins 3 and 4, and for 5 and 6 | 9 and 10 | the same |

An open pair has no defined level. That is a known limit and not a failure.

## L5. In the lathe

Set the supply to 5.2 V **with the meter at J5**. Drive settings as in [lathe-board.md](../electronics/lathe-board.md). Spindle and Z motor free to
turn, no tool near the chuck.

| Do this | Pass | Kind |
|---|---|---|
| turn the Z motor one turn by hand, drive on | 5000 counts in `aux.csv` | sourced: C00.28 = 1250, four counts each |
| look at Z+ on the oscilloscope for that turn | one pulse. **Write down its width in counts:** `record` ignores losses of 4 counts or less because this width is only assumed | |
| move Z 100 mm forth and back ten times | the count returns to its start ± 2 | assumed |
| spindle at 100, 1000 and 3000 r/min, one minute each | no spindle or Z counts lost (`intuiscan info`) | our own |
| pull the scanner's plug J4 while the spindle turns | the controller's spindle angle does not jump | design |
| both chain cables side by side, 2 m, turret motor running, one hour at 125 frames/s | no missing frame | needed before a reel is bought |

## Results

Board no.: ______  Date: ______  Operator: ______

| # | Measured | Pass? |
|---|---|---|
| L1 | current ______ mA | |
| L2 | lost ______ V, at the end of the cable ______ V, fuse opened after ______ s | |
| L3 | high ______ V, low ______ V, delay ______ µs, short test ______ | |
| L4 | A ______ / ______ V, B ______ / ______ V, Z ______ / ______ V | |
| L5 | counts per turn ______, index width ______ counts, back at ______, frames missing ______ | |
