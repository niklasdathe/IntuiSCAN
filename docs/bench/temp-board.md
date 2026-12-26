# Temperature board: test against a second thermometer

Issue #209. Status: **written from the design and the datasheet, never carried out.**

![board](../figures/electronics/temp_board_iso.png)

The diameter moves by about 6.4 µm per kelvin of head temperature (simulated, `docs/sim/report.md`), and the calibration takes that out with this
thermometer. So it must be **steady and repeatable**; a constant offset of a few tenths does no harm, as long as the same board
is used for the calibration and the scan.

**You need:** a tested [carrier board](carrier-board.md) and the sensor cable, a second thermometer with a resolution of 0.1 °C or better, thermal paste or
thin tape, the optics plate (or an aluminium bar of about the same size), a closed box.

## T1. Electrical

1. No supply: no beep between the pads 3.3 V and GND, SDA and GND, SCL and GND.
2. Connect the four cores and start a recording. `temp_head_C` in `aux.csv` must be a number, not `NaN`, and near the room's temperature.

## T2. At rest

Tape the board with its back to the bar, the second thermometer beside it, within 10 mm. Box closed, two hours without touching it.

| Last 10 minutes | Pass | Kind |
|---|---|---|
| difference of the two | 0.3 °C plus the error of the second thermometer | assumed; the TMP117 is good to ±0.1 °C from −20 to 50 °C (datasheet) |
| spread of `temp_head_C` | 0.05 °C or less from lowest to highest | assumed: 0.05 °C is 0.3 µm on the diameter |

## T3. Lag

1. Record with 1 frame in the beam or none, it does not matter; only the temperature counts.
2. Lay a warm pack (about 40 °C) on the far end of the bar for ten minutes, take it away, and wait an hour.
3. Compare both curves. While the bar changes by 1 °C in ten minutes, the difference must not move by more than **0.1 °C**
   (assumed: 0.6 µm on the diameter).

If it moves more, press the board on with thermal paste under the ground plane instead of tape and repeat.

## T4. Does the cable's other end heat it?

LED strobing at the longest exposure for one hour, bar and box as in T2. The difference of the two thermometers must stay within
**0.1 °C** of T2 (assumed).

## Results

Board no.: ______  Date: ______  Operator: ______  Second thermometer: ______

| # | Measured | Pass? |
|---|---|---|
| T1 | first reading ______ °C, room ______ °C | |
| T2 | difference ______ °C, spread ______ °C | |
| T3 | largest change of the difference ______ °C | |
| T4 | change of the difference ______ °C | |
