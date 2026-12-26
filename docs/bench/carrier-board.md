# Carrier board: bring-up test

Issue #209. Status: **written from the design and the datasheets, never carried out.** Do it once per board, before the
board goes into the box. Do the USB test of a bare Black Pill first ([firmware.md](../electronics/firmware.md)).

![board](../figures/electronics/carrier_board_front_back.png)

Limits are **sourced** from a datasheet, **calculated** in `electronics/carrier_board/design.py`, or **assumed**.
Plugs and pins: [carrier-board.md](../electronics/carrier-board.md).

**You need:** bench supply 5.0 V with a current limit, multimeter, oscilloscope with two channels (50 MHz or more), an 8.2 Ω 5 W
resistor, the LED with its cable on its heat path, a Black Pill with the firmware, a function generator or an encoder turned
by hand, a tested [sensor board](sensor-board.md) with its cable, a computer with `intuiscan`.

**The LED is bright.** Do not look into it, and never run it at 0.35 A away from its heat path.

## C1. Supply, Black Pill and LED not fitted

1. No supply: the multimeter must not beep between J3 pins 1 and 3 (5 V and GND).
2. Set the supply to 5.0 V and 100 mA. Connect + to J3 pin 1 and − to J3 pin 3.

| Measure to ground (J3 pin 3) | Pass | Kind |
|---|---|---|
| supply current | 50 mA or less, no current limit | assumed: the reference, two amplifiers and six pull-ups need a few mA |
| 5 V pins of the Black Pill's sockets | within 0.05 V of J3 pin 1 | assumed |
| reference D1 | 2.97 to 3.03 V | assumed: 0.5 % reference and room for the multimeter |

## C2. LED off, and LED current into a resistor

The resistor stands in for the LED. Raise the supply's limit to 0.6 A. Put the 8.2 Ω between J2 pin 2 (LED +) and
pin 1 (LED −). At 0.35 A it takes 2.9 V, as the LED does (calculated).

1. LED_OFF (socket of PA15) left open: the voltage over the resistor must be **below 0.01 V**. The board holds the LED off by itself.
2. Join LED_OFF to GND for a few seconds. Voltage over the resistor divided by its measured resistance: **0.33 to 0.37 A**
   (0.350 A calculated).
3. In the same state, socket PB0 reads **5.99 V per ampere** (calculated), so 2.0 to 2.2 V. PB1 reads half of the 5 V ± 2 %.
4. Drive LED_OFF from the function generator, 0 to 3.3 V, 125 Hz, low for 100 µs. Oscilloscope over the 1 Ω sense resistor:

| | Pass | Kind |
|---|---|---|
| settled to within 1 % | 5 µs or less after the falling edge | calculated: 4.6 µs |
| highest peak | below 0.40 A | assumed. The current's overshoot was never simulated |

If it overshoots or rings, stop and file an issue: this decides whether the LED lives.

## C3. Clocks and strobe

Disconnect the supply. Fit the Black Pill and connect the sensor board, **CCD not fitted**. Supply on, USB to the computer, start a recording
(command in C6). Trigger the oscilloscope on LED_OFF.

| Signal at the socket | Pass | Kind |
|---|---|---|
| FM, PA6 | 2.0 MHz | calculated |
| frame, from one LED pulse to the next | 8.00 ms ± 0.01 | calculated for 125 frames/s |
| LED on (LED_OFF low) | the exposure given to `record`, ± 1 µs | calculated |
| ICG falls after the flash ends | 10 µs | calculated |
| LED while ICG or SH moves, and during the pixels | off | design rule |

The sensor's own time limits are checked in [B3](sensor-board.md#b3-clocks-ccd-not-fitted) with the real cable.

## C4. Counters

`record` writes the latched counts to `aux.csv`. Ground of the signal source to J3 pin 3. The inputs have pull-ups of
2.2 kΩ to 5 V: use an open-collector encoder, or a generator that can pull 2.5 mA to ground.

| Do this | Pass | Kind |
|---|---|---|
| nothing connected, 1000 frames | `theta_counts` and `z_counts` stay constant | **the most important test of the board:** the count is latched while the timer counts, which the chip's manual does not state for both at once |
| turn the spindle encoder one turn forward by hand, then back | 2400 counts up, then the same number down | sourced: 600 pulses, four counts each |
| signal A of the Z input at 1 kHz, B the same signal a quarter period later | 32 counts per frame (4000 per second at 125 frames/s) | closed form |
| same, up to the highest rate you can make | counts per frame = 4 × frequency ÷ 125 up to 125 kHz | calculated for 0.5 m/s at 1 µm per count |
| swap A and B | counts the other way | |
| an encoder without its index wire | flag 4 in `aux.csv` | [raw-v1](../formats/raw-v1.md) |

## C5. Monitors and thermometer

| Do this | Pass | Kind |
|---|---|---|
| read `led_mA` | 330 to 370, and within 5 % of C2 | calculated; 5 % assumed |
| lower the supply slowly to 4.5 V | flag 16 (low supply) appears between 4.7 and 4.5 V | limit 4.6 V: ours |
| unplug the LED while recording | flag 2 (LED not settled); the program goes on | our own |
| connect the temperature board | `temp_head_C` within 2 °C of the room | assumed; exact test in [temp-board.md](temp-board.md) |

## C6. Everything together

CCD fitted, LED on its heat path, nothing in the beam, one hour:

```
intuiscan record --port /dev/serial/by-id/usb-Intui_IntuiSCAN_scanner* --out hour_1 --frames 450000 \
                 --kind flat --exposure-us 200 --z-um-per-count 1 --theta-counts-per-rev 2400
intuiscan info hour_1
```

450 000 frames of 3694 pixels take about 3.3 GB of disk.

| | Pass | Kind |
|---|---|---|
| missing frames | none | our own |
| warnings of `info` | none | |
| MOSFET Q1 at the end | below 70 °C, measured with a thermometer on its copper | assumed; 0.65 W at most calculated with the LED always on, the strobe is on far less |

## Results

Board no.: ______  Date: ______  Operator: ______  Black Pill: ______  Firmware: ______

| # | Measured | Pass? |
|---|---|---|
| C1 | current ______ mA, reference ______ V | |
| C2 | off ______ V, current ______ A, monitor ______ V, settled after ______ µs, peak ______ A | |
| C3 | FM ______ MHz, frame ______ ms, LED ______ µs | |
| C4 | at rest ______ counts, one turn ______ / ______ counts, highest rate ______ kHz | |
| C5 | LED ______ mA, low supply at ______ V | |
| C6 | missing ______ of ______ frames, Q1 ______ °C | |
