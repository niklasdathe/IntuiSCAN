# Carrier board of the electronics box

Issue #160. Status: **designed, not built or measured.** The firmware runs on a simulated controller only: [firmware.md](firmware.md). Numbers are tagged
**sourced**, **calculated** or **assumed**.
Bring-up test with limits: [../bench/carrier-board.md](../bench/carrier-board.md) (issue #209). Not carried out yet.

![board](../figures/electronics/carrier_board_iso.png)
![front and back](../figures/electronics/carrier_board_front_back.png)
![in the box](../figures/cad/saddle_box_open.png)

## One controller instead of two

The first plan had a Black Pill (STM32F401) for the line sensor, a Pico 2 for spindle and Z, and a USB hub chip to join them.
One Black Pill can do all of it, so the Pico 2 and the hub are gone. In parts at 100 pieces that saves EUR 11.2:
EUR 22.62 before, EUR 11.40 now (EUR 3.40 read, 8.00 assumed). The Black Pill is counted separately in both cases.

What had to be true, read in ST's manuals (RM0368 rev. 4 and the datasheet):

| Job | How one STM32F401 does it |
|---|---|
| Count spindle and Z at the same time | two timers in encoder mode, TIM1 and TIM4. Nothing to do for the processor |
| Latch both at the exposure midpoint | TIM2 makes the sensor's shutter pulses and the LED strobe. Its trigger output reaches TIM1 and TIM4 and copies both counters in hardware (tables 50 and 54) |
| Find the index pulse exactly | a third channel of each counter's own timer copies the count on the index edge |
| Read the sensor as well as before | same converter, same pin PA0 as in Rossel's firmware, so no new converter test is needed |
| Counters must not overrun | 1920 counts per frame at 6000 r/min, 8000 at 1 m/s in Z and 1 µm per count; a 16-bit counter allows 32 767 (calculated) |

**The main risk is USB.** Full 16-bit frames at 125 Hz with the spindle and Z values need 77 % of the largest bulk rate of
full-speed USB (calculated; the limit is from the USB specification, **unverified**). Packed to 12 bits it is 58 %. If the
measured rate does not reach that, the firmware sends only the pixels around the edges (`design.md` section 4). A second controller behind a hub
would share the same 12 Mbit/s, so it would not help.

## The two cables in the chain

The lathe's cable chain bends at 38 mm. The first two cables (LAPP 0028885 and 0030919) needed about 50 mm, so both changed (issue #197).

| | Supply and signals | USB data |
|---|---|---|
| Cable | igus chainflex CF10.01.12, 12 × 0.14 mm², shielded | LAPP UNITRONIC FD CP (TP) plus 1 × 2 × 0.25 mm², shielded (0030962) |
| Outside | 7.5 mm at most (igus catalogue 2024; a sheet of 2018 says 8.0, which would not fit: measure it) | 4.7 mm (LAPP; a dealer says 4.9) |
| Bend while moving | 5 × d = 37.5 mm, for 5 million strokes | 7.5 × d = 35.3 mm |
| Bend where it lies still | 3 × d = 22.5 mm | 4 × d = 19 mm |
| 2 m of it, without VAT | EUR 27.92 | EUR 7.10 |

The way from the box to the cabinet is 1.3 m in the lathe model, so 2 m of each is enough (3 m before).

**Cores.** The USB cable has only the data pair. The USB plug's 5 V and ground run in the two spare cores of the supply cable.

| Core (DIN 47100) | At the box | In the cabinet |
|---|---|---|
| Supply cable 1 to 10: white, brown, green, yellow, grey, pink, blue, red, black, violet | J3, pins 1 to 10 | [lathe board](lathe-board.md) J4, pins 1 to 10 |
| Supply cable 11: grey-pink | J4 pin 1, VBUS | USB plug, 5 V |
| Supply cable 12: red-blue | J4 pin 4, GND | USB plug, ground |
| USB cable: white | J4 pin 2, D− | USB plug, D− |
| USB cable: brown | J4 pin 3, D+ | USB plug, D+ |

Crimp contacts at the box, a USB-A plug with screw terminals (EUR 3.59) at the computer. The plug has no shield terminal: clamp both braids to the
cabinet's metal plate where the cables enter.

**Is it still good enough for USB?** Cables sold as "USB for cable chains" cost EUR 55 to 80 for 3 m, and the igus one needs 55 mm or more, so none fits.

| | value | needed | kind |
|---|---|---|---|
| One-way delay, 2 m | 12.5 ns | below 26 ns | calculated; limit sourced (USB-IF cable ECN) |
| Impedance | 104 Ω | 90 Ω ± 15 %, so at most 103.5 | calculated from LAPP's 60 pF/m and 0.65 µH/m; limit **unverified** |
| Overshoot of an edge from that | 7 % | no figure found | calculated |
| 5 V lost in the supply cable at 0.6 A | 0.17 V | see the lathe board | calculated from igus' 138 Ω/km |

The impedance is just outside the limit and the ground runs in the other cable, so this is not a USB cable by the book. At the 12 Mbit/s of this
board that should not matter; it would at 480 Mbit/s. **Test before ordering 100 m:** both cables, 2 m, side by side, at full data rate for an
hour with the turret motor running, counting lost frames.

If the test fails, the USB cable must leave the chain. A ready-made chain cable (partsdata.de CU-CHAIN-030, EUR 67) was the fallback for the old
75 mm bend; its bend radius was not read.

## Plugs

All are JST PH, 2.0 mm, standing up, one per cable.

| Plug | Pins | To |
|---|---|---|
| J1 | 14: same numbers as the cores in [sensor-board.md](sensor-board.md) | sensor cable |
| J2 | 2: LED −, LED + | LED cable |
| J3 | 10: 5 V, 5 V, GND, GND, spindle A, B, Z, Z axis A, B, Z | cable chain |
| J4 | 4: VBUS, D−, D+, GND | D− and D+ from the USB cable, VBUS and GND from the supply cable |

J3 is fed by the [lathe board](lathe-board.md) in the cabinet. 5 V comes only through J3. The USB plug's 5 V is used only to see that a computer is there.

## Circuit

![schematic](../figures/electronics/carrier_board_schematic.png)

| Block | Choice | Why |
|---|---|---|
| Encoder inputs | 2.2 kΩ to 5 V, 1 kΩ and 100 pF, then a 74LVC14A | takes open-collector encoders (Omron E6B2-CWZ6C) and 5 V logic outputs. The chip switches with hysteresis and stands 5.5 V (sourced). A differential signal needs a receiver at the lathe end: [lathe-board.md](lathe-board.md) |
| LED current | MCP6022, IRLR024N and 1 Ω, set from an LM4040 3.0 V reference | 0.350 A (calculated). The current does not depend on the supply |
| LED off | a BSS138 pulls the set point to 0; 100 kΩ lifts the feedback by 30 mV | the LED is really off despite the amplifier's offset (27 mV of margin, calculated), and it stays off until the firmware runs |
| Heat | the MOSFET sits on about 19 × 9 mm of copper on both sides | at most 0.65 W (calculated). No insulating pad, no screw to the box floor |
| Monitors | LED current (5.99 V/A) and half of the 5 V | the firmware can flag frames with a weak LED or a low supply |
| Protection | SMAJ5.0A on 5 V, USBLC6-2SC6 on USB | wrong or spiky supplies, static |

Calculated: the LED settles within 4.6 µs; the shortest strobe planned is 20 µs. With 4.75 V at the box and the highest
LED voltage (4.0 V), 0.37 V are left over the MOSFET.

## Pins of the Black Pill

| Pin | Net | Peripheral | Use |
|---|---|---|---|
| PA0 | OS_GAIN | ADC1_IN0 | line sensor, amplified |
| PA1 | OS_BUF | ADC1_IN1 | line sensor, unity gain |
| PA2, PA3 | ICG, SH | TIM2_CH3, CH4 | frame and shutter pulses |
| PA6 | FM | TIM3_CH1 | sensor clock, 2 MHz |
| PA15 | LED_OFF | TIM2_CH1 | strobe, high is off |
| PA8, PA9, PA10 | SP_A, SP_B, SP_Z | TIM1_CH1, CH2, CH3 | spindle encoder |
| PB6, PB7, PB8 | Z_A, Z_B, Z_Z | TIM4_CH1, CH2, CH3 | Z axis |
| PB10, PB3 | SCL, SDA | I2C2 | thermometer |
| PB0, PB1 | LED_MON, V5_MON | ADC1_IN8, IN9 | monitors |
| PA11, PA12 | USB_DM, USB_DP | USB | data |
| PB12 | VBUS_S | input | computer present |

The 74LVC14A inverts all six encoder signals. For A and B that changes nothing but the phase; for the index the firmware must choose the matching edge.

## Checks

| | result | kind |
|---|---|---|
| Electrical rules, KiCad 10 | 0 findings | `fab/erc.rpt` |
| Layout rules, with comparison to the circuit | 0 findings, 0 open connections | `fab/drc.rpt` |
| Overlaps in the box | 0 | SolidCraft, `cad/reports/saddle_box.json` |
| Pins, thresholds, currents, rates, plug against the sensor board | pass | `sim/electronics/tests/test_carrier_board.py` |

## Prices read

AISLER part catalogue, 2026-12-23, per piece at 100 pieces (plugs and small semiconductors: lowest listed price):
MCP6022T-I/SN 1.25, SN74LVC14APWR 0.34, B14B-PH-K-S 0.32, IRLR024NTRPBF 0.30, EEEHA1A101AP 0.22, LM4040C30IDBZR 0.51 (DigiKey),
USBLC6-2SC6 0.17, SMAJ5.0A 0.10, B10B 0.08, B4B 0.05, B2B 0.04, BSS138 0.03. Together EUR 3.40.

The reference is TI's part, not the cheaper LM4040C30FTA of Diodes Inc. (EUR 0.20). Editions of the Diodes data sheet disagree on which
SOT-23 pin has to stay open (pin 1 or pin 3), so its pinout is not confirmed for our layout (issue #179). TI prints 1 cathode, 2 anode, 3 open.

## Before ordering

1. Lay the Black Pill V3.1 you bought on a 1:1 print. Copies with other pin rows exist.
2. Test the LED current with a resistor in place of the LED: 0.35 A, and 0 before any firmware is loaded.
3. Check with an oscilloscope that the LED current does not overshoot. The settling time is calculated, not simulated.

## Files and rebuilding

`electronics/carrier_board/`: `design.py` is the one source (circuit, values, placement); `build.sh` rebuilds circuit, layout,
checks, fabrication files and pictures with KiCad 10 and freerouting 2.2. Change `design.py`, not the KiCad files.

Sources: [STM32F401 manual and datasheet, module drawings](https://github.com/WeActStudio/WeActStudio.MiniSTM32F4x1),
[SN74LVC14A](https://www.ti.com/lit/gpn/sn74lvc14a), [Rossel's TCD1304 firmware](https://tcd1304.wordpress.com/the-firmware/).
