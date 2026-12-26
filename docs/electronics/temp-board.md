# Temperature board

Issue #162. Status: **designed, not built or measured.** It replaces the bought TMP117 breakout (EUR 10.57) with the bare
chip on our own board: about EUR 2.50 at 100 pieces (chip EUR 1.00 read, board, capacitor and assembly EUR 1.50 assumed).
Bring-up test with limits: [../bench/temp-board.md](../bench/temp-board.md) (issue #209). Not carried out yet.

![board](../figures/electronics/temp_board_iso.png)

![circuit](../figures/electronics/temp_board_schematic.svg)

| | |
|---|---|
| Size | 14 × 9 × 0.8 mm, parts 1 mm high |
| Parts | TMP117AIDRVR, 100 nF, four solder pads for the cores of the sensor cable |
| Pads | SDA, SCL, GND, 3.3 V. Address 0x48 |
| Place | taped with its back to the side of the optics plate and the L2 bar (`cad/gen/tls2v3.py`) |

What the datasheet asks for (TI SNOSD82D), and how the board does it:

- **Solid surfaces: thin board, copper plane underneath.** 0.8 mm board, the back is one ground plane without parts, tracks
  or wire ends. Eleven vias join it to the ground copper around and under the chip.
- **The thermal pad stays unsoldered** on a rigid board, because solder there strains the chip and shifts the reading.
  The footprint has no pad there.
- **Pull-ups away from the sensor.** They sit on the carrier board (4.7 kΩ), not here.
- **100 nF at the supply pin**, 2 mm away.

Read once per second with 8 averages the chip draws about 16 µA (datasheet), so 0.05 mW at 3.3 V (calculated). It does not
heat itself noticeably.

Checks: KiCad rule checks of circuit and layout with 0 findings (`electronics/temp_board/fab/*.rpt`),
`sim/electronics/tests/test_temp_board.py`.

Before ordering: try the reading on the bench against a second thermometer on the bar, because tape and board add a small
lag that nobody has measured yet. Rebuild with `electronics/temp_board/build.sh` (KiCad 10). Change `design.py`, not the
KiCad files.
