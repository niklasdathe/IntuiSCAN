# Sensor board: bring-up test

Issue #135. Status: **written from the design and the datasheets, never carried out.** Do it once per board, before
the board goes into the head. Write the results into the last section.

![where to measure](../figures/electronics/sensor_board_test_points.png)

Limits are **sourced** from Toshiba's TCD1304DG datasheet (rev. 1.5, 2026-05-20, page given), **calculated** in
`electronics/sensor_board/design.py`, or **assumed**. The picture and the check of the frames are in
`electronics/sensor_board/bringup.py`.

**You need:** bench supply 5.0 V with a current limit, multimeter, oscilloscope with two channels (50 MHz or more), the real
sensor cable, a Black Pill with the firmware ([firmware.md](../electronics/firmware.md)), two 1 kΩ resistors and one
1.2 kΩ, a razor blade. Wrist strap for B4 and later: the CCD is sensitive to static (p. 12).

## B1. Supply, CCD not fitted

1. No supply: the multimeter must not beep between J1 pins 1 and 2.
2. Set the supply to 5.0 V and 50 mA. Connect + to J1 pin 1 and − to pin 2. It must not reach the current limit.

| Measure to ground (J1 pin 2) | Pass | Kind |
|---|---|---|
| socket pins 1 and 2 | 3.90 to 4.15 V (4.03 V expected) | calculated, 3 % tolerance |
| D1 pin 1 | 2.97 to 3.03 V | 0.5 % reference, with room for the multimeter; assumed |
| current | 25 mA or less | calculated: 14 mA in D1 at worst, about 5 mA for the rest |

Outside these limits, stop. The CCD's supply must stay between 3.0 and 5.5 V (p. 5).

## B2. Amplifier, CCD not fitted

A divider stands in for the CCD: 1 kΩ from socket pin 1 to pin 21, 1 kΩ from pin 21 to ground (pin 22).

1. J1 pin 7 must equal socket pin 21 within 0.02 V (about 2.02 V).
2. Turn RV1 until J1 pin 8 reads 0.30 V.
3. Put 1.2 kΩ across the lower resistor. Pin 21 falls to about 1.42 V, as if light fell on the CCD, and pin 8 rises to about 2.68 V.
4. Rise of pin 8 divided by the fall of pin 7: **3.9 to 4.15** (4.02 calculated, resistors 1 %).
5. Remove the divider and join socket pin 21 to pin 22. Pin 8 must stay **below 3.6 V**: the clamp D2 protects the Black Pill
   (about 3.3 V calculated; the 3.6 V limit of its input is **unverified**).

## B3. Clocks, CCD not fitted

Without a controller, JP1 as delivered (inverting):

| J1 pins 3, 4, 5 | Socket pins 3, 4, 5 | Kind |
|---|---|---|
| open | 3.53 V or more, that is at most 0.5 V below pin 1 | sourced, p. 5 |
| joined to 3.3 V, one after another | 0.44 V or less | sourced, p. 5 |

If JP1 is set to "NON" for other firmware, the two rows swap. Our firmware needs JP1 as delivered.

Then connect the Black Pill with the real cable: J1 pin 3 to PA2, 4 to PA6, 5 to PA3, 8 to PA0, 1 to 5V, 2 and 6 to GND.
Disconnect the bench supply first, the USB port feeds both boards. Start a recording (command in B6) and look at the socket pins:

| Signal at the socket | Pass | Kind |
|---|---|---|
| φM, pin 4 | 2.0 MHz, reaches 3.53 V and 0.44 V | sourced levels, p. 5 |
| ICG low (pin 3) before SH rises (pin 5) | 100 to 1000 ns (500 expected) | sourced t2, p. 8 |
| SH high | 1000 ns or more (2000 expected) | sourced t3, p. 8 |
| SH falls to ICG rises | 1000 ns or more | sourced t1, p. 8 |
| φM while ICG rises | high | sourced t4, p. 8 |

Do not fit the CCD before all of B1 to B3 pass.

## B4. CCD fitted, dark

1. Disconnect the supply. Wear the strap. Pin 1 of the CCD goes to socket pin 1. Do not bend the leads (p. 12).
2. Cover the window so that no light gets in. Connect and start a recording.
3. J1 pin 7 on the oscilloscope: the level during the pixels must be **1.5 to 3.5 V** (p. 3).
4. Turn RV1 until pin 8 sits at **0.30 V** during the pixels. RV1 reaches this for every CCD within the 1.5 to 3.5 V.
5. If pin 7 is above 3.0 V, only pin 8 may be used: the clamp bends pin 7 there.

## B5. Settling with the real cable

1. Uncover the CCD, lay the razor blade across the window and light it with a desk lamp until pin 8 reaches about 2.5 V in the lit part.
2. Oscilloscope at the **Black Pill's end** of the cable: pin 8, triggered on ICG, zoomed on the shadow's edge.
3. Every step from pixel to pixel must be flat again within the **2 µs** of a pixel (calculated: 1.5 µs with 150 pF of cable, 2.0 µs with 300 pF).

The oscilloscope shows about 1 % of the step. Half a step of the converter is 0.02 %, so this test finds a slow amplifier or a bad cable, not the last error. If a pixel is
not flat in time, shorten the cable before anything else.

## B6. First frames

Cover the window again. The scale factors do not matter here, but `record` asks for them:

```
intuiscan record --port /dev/serial/by-id/usb-Intui_IntuiSCAN_scanner* --out dark_1 --frames 200 \
                 --kind dark --exposure-us 200 --z-um-per-count 1 --theta-counts-per-rev 2400
python3 electronics/sensor_board/bringup.py check dark_1
```

Without the carrier board, warnings about the encoder index, LED current and supply are expected. The check prints pass or FAIL:

| | Pass | Kind |
|---|---|---|
| values per frame | 3694 | sourced, p. 1 |
| dark level, shielded pixels 16 to 27 | 0.2 to 0.4 V | set in B4, ±0.1 V assumed |
| noise of a pixel, at the CCD | 0.05 to 3.0 mV rms | assumed (`dark_noise_mV_rms` in `params/tls2.yaml`); 0 means the converter reads nothing |
| pixel farthest from the shielded ones, 32 to 3679 | within 5 mV | sourced, p. 3, at 25 °C and 10 ms |
| values at the end of the range | none | |

Then take the 200-frame flat of [procedure.md](procedure.md) section 3, which checks the first lit pixel (#12), and the
sensor test in section 4 (full well, #13).

## Results

Board no.: ______  Date: ______  Operator: ______  CCD marking: ______  Cable length: ______ m

| # | Measured | Pass? |
|---|---|---|
| B1 | 4 V supply ______ V, D1 ______ V, current ______ mA | |
| B2 | rise ÷ fall ______, clamped at ______ V | |
| B3 | high ______ V, low ______ V, ICG to SH ______ ns, SH ______ ns, SH to ICG ______ ns | |
| B4 | pin 7 in the dark ______ V, pin 8 set to ______ V | |
| B5 | flat after ______ µs | |
| B6 | level ______ V, noise ______ mV, farthest pixel ______ mV | |
