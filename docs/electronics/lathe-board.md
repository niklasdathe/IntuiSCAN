# Lathe board: signals and 5 V for the scanner

Issue #183. Status: **designed, not built or measured.** Numbers are tagged **sourced**, **calculated** or **assumed**.
Bring-up test with limits: [../bench/lathe-board.md](../bench/lathe-board.md) (issue #209). Not carried out yet.

![board](../figures/electronics/lathe_board_iso.png)
![front and back](../figures/electronics/lathe_board_front_back.png)

The board sits in the lathe's cabinet, 70 × 44 mm on four M3 screws. It does three things:

- It turns the Z drive's differential position output into the single 5 V lines that the [carrier board](carrier-board.md) reads.
- It passes the spindle encoder straight to the lathe's controller and sends the scanner a **buffered copy**. A short in the moving
  cable therefore does not take the controller's spindle signal away, which threading depends on.
- It fuses the scanner's 5 V.

No signal is inverted here. The scanner's own input chip inverts all six.

## Plugs

All JST XH, 2.5 mm.

| Plug | Pins | To |
|---|---|---|
| J1 | 5: 5 V, GND, A, B, Z | spindle encoder, open collector (Omron E6B2-CWZ6C or alike) |
| J2 | 4: GND, A, B, Z | lathe controller. Pulled up to 5 V with 2.2 kΩ here |
| J3 | 7: A+, A−, B+, B−, Z+, Z−, GND | Z drive, plug CN1 |
| J4 | 10: 5 V, 5 V, GND, GND, spindle A, B, Z, Z axis A, B, Z | scanner, same order as J3 of the carrier board |
| J5 | 2: 5.2 V, GND | supply |

## Z drive, StepperOnline A6-RS

| Board J3 | 1 A+ | 2 A− | 3 B+ | 4 B− | 5 Z+ | 6 Z− | 7 GND |
|---|---|---|---|---|---|---|---|
| Drive CN1 | 21 | 22 | 25 | 23 | 13 | 24 | 29 |

| Setting | Value | Why |
|---|---|---|
| C00.1A | 0 (as delivered) | output follows the motor's encoder |
| C00.28 | **1250** (delivered: 2500) | pulses per turn. Four counts each on a 5 mm screw give 1 µm per count |
| C00.2A | 0 | index not inverted |

Pins and settings are **sourced** (A6-RS manual, sections 3.7 and 4.1.6). C00.28 takes effect after switching the drive off and on. At the
motor's 6000 r/min the scanner gets 500 000 counts/s and 4000 per frame (calculated; its counter allows 32 767).

The drive's single index output (pin 44) is not used: it carries only the index, and the pairs stand interference better.

## Supply: set it to 5.2 V

| | value | needed | kind |
|---|---|---|---|
| At the scanner, 0.6 A, supply at 5.15 V | 4.86 V | 4.75 V | calculated; fuse 0.21 Ω **unverified**, cores 0.138 Ω/m at most (igus), 2 m |
| Highest supply | 5.25 V | 5.25 V for the receiver chip | sourced (TI) |

There is little room on both sides, so set the voltage with a meter at J5, not by the label. A Mean Well RS-15-5 can be set from 4.75 to 5.5 V
and costs EUR 6.72 without VAT (read, it-tronics.de). It belongs to the lathe.

## Checks

| | result | kind |
|---|---|---|
| Electrical rules, KiCad 10 | 0 findings | `fab/erc.rpt` |
| Layout rules, with comparison to the circuit | 0 findings, 0 open connections | `fab/drc.rpt` |
| Low level at the scanner | 0.50 V, must be below 0.6 V | calculated, thresholds sourced (TI) |
| Spindle signal delay | 1.2 µs; a quarter period at the encoder's 100 kHz is 2.5 µs | calculated, 300 pF of cable assumed |
| Pins, polarity, rates, plug against the carrier board | pass | `sim/electronics/tests/test_lathe_board.py` |

## Known limits

- With the Z drive switched off or unplugged, the terminated inputs see no voltage and the receiver's outputs are undefined. The scanner must
  not trust Z until the drive is on; the index pulse of the motor turn is the check. `intuiscan record` makes it
  ([scan-stream-v1](../formats/scan-stream-v1.md)).
- The spindle encoder's own 5 V is not fused on the board. Only the supply's current limit protects it.

## Before ordering

1. Turn the Z motor by hand once and count: 5000 counts, one index.
2. Pull the scanner's plug and short its signal pins to ground one by one: the controller must keep counting the spindle.
3. Load the scanner end of the cable with 0.6 A (8.2 Ω, 5 W) and measure at least 4.75 V.
4. Clamp the shield of both cables to the cabinet's metal plate. The board has no shield terminal.

## Cost

Per board at 100 pieces: parts EUR 1.66 (read in AISLER's catalogue, 2026-12-23: AM26LS32ACDR 0.61, SN74HC14DR 0.22, EEEHA1A101AP 0.22,
fuse 0.11, SMAJ5.0A 0.10, plugs 0.40), bare board, resistors and assembly EUR 4.00 (assumed).

## Circuit

![schematic](../figures/electronics/lathe_board_schematic.png)

`electronics/lathe_board/design.py` is the one source; `build.sh` rebuilds circuit, layout, checks, fabrication files and pictures with KiCad 10
and freerouting 2.2.

Sources: [A6-RS manual](https://files.omc-stepperonline.com/A6-RS_series_servo_drive_manual.pdf), [AM26LS32A](https://www.ti.com/lit/gpn/am26ls32a),
[SN74HC14](https://www.ti.com/lit/gpn/sn74hc14).
