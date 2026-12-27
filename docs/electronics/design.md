# Scanner electronics: overview

Status: **designed, nothing built or measured.** Numbers are tagged **sourced** (datasheet or page, cited), **calculated**,
**assumed** or **prediction**. The details are in the documents of the single parts; this one says how they fit together.

![wiring](wiring.png)

(`wiring.svg` / `wiring.png`, drawn by `make_wiring.py`.)

## 1. The parts

| Part | Where | Document |
|---|---|---|
| Sensor board: TCD1304DG, clock drivers, amplifier | receiver | [sensor-board.md](sensor-board.md) |
| Temperature board: TMP117 | receiver, on the optics plate | [temp-board.md](temp-board.md) |
| Carrier board: Black Pill (STM32F401), LED driver, encoder inputs | box on the scanner post | [carrier-board.md](carrier-board.md), [saddle-box.md](saddle-box.md) |
| Lathe board: encoder signals and 5 V for the scanner | cabinet | [lathe-board.md](lathe-board.md) |
| Firmware | on the Black Pill | [firmware.md](firmware.md), [scan-stream-v1](../formats/scan-stream-v1.md) |

One controller does everything: it clocks and reads the sensor, flashes the LED, latches spindle and Z in the middle of the flash,
reads the temperature and sends it all as one stream over one USB port.

## 2. Sensor (sourced)

TCD1304DG (Toshiba datasheet, Ta = 25 °C, VAD = VDD = 4.0 V, fDATA = 0.5 MHz, tINT = 10 ms): 3648 effective pixels,
8 × 200 µm; sensitivity 160 V/lx·s typ; V_SAT 600 mV typ (450 min); dark 2 mV typ / 5 max; PRNU ≤ 10 %;
register imbalance ≤ 3 %; DR 300 typ; output impedance 0.5–1.0 kΩ; fM 0.8 / 2.0 / 4.0 MHz (4.0 needs VDD ≥ 4.0 V);
fDATA ≤ 1.0 MHz; PD 25 mW typ, 75 mW max; supply 3.0–5.5 V.

We run it at fM = 2.0 MHz, so a pixel takes 4 clocks = 2 µs and the 3694 outputs 7.39 ms (calculated). The first 32 outputs
are dummies, 16 to 27 of them shielded from light; the light begins at output 32. `record --kind flat` checks that.

## 3. ADC resolution and signal swing (calculated)

The output sits at a DC level and falls by at most V_SAT = 0.6 V with light. The converter has 12 bits over 3.3 V: 0.806 mV a step.

| Output of the sensor board | Swing | Steps used | Quantisation noise, at the CCD |
|---|---|---|---|
| amplified × 4.02 (normal use) | 2.41 V | 2990 | 0.06 mV rms |
| unity gain (`record --input unity`) | 0.6 V | 745 | 0.23 mV rms |

Both are below the assumed 1 mV rms dark noise (`sensor.dark_noise_mV_rms`). The effective number of bits of the
STM32F401's converter is not verified here. The simulation still models the unity-gain output (`params/tls2.yaml`, issue #237).

## 4. Data rate and USB (calculated)

| Case | Payload |
|---|---|
| **full frames at 125 Hz, 12 bit packed, with position and checksum (what we send)** | **5.59 Mbit/s** (699 kB/s) |
| the same with 16 bits per pixel | 7.39 Mbit/s |
| 2 windows × 256 pixels × 16 bit at 125 Hz | 1.02 Mbit/s |

USB full speed signals at 12 Mbit/s; bulk transfers carry at most 19 × 64 bytes per 1 ms = 9.73 Mbit/s (USB 2.0
§5.8.4, table 5-9, **unverified**). So we need 57 % of it. If the measured rate ([firmware.md](firmware.md)) does not
reach 125 frames per second, the firmware must send only windows around the edges, which is all the edge estimator needs.

## 5. Light and synchronisation

LED: Luminus SST-10-G (starboard LST1-01G01-GRN1-00), peak 527 nm typ (515–540), FWHM 33 nm typ, 1 mm², 190–350 mW at
350 mA, V_F 2.8–4.0 V at 350 mA, I_F max 1.5 A, R_th 5.3 °C/W (datasheet, see `docs/bom/bom.md`).

The driver is our own linear current sink on the carrier board: 0.350 A, settled within 4.6 µs (calculated), so strobes stay at 20 µs or
longer. Frames with less than 90 % of the current are flagged.

The LED is on only between two readouts, 200 µs in normal use. The middle of the flash is the time of the frame: there the
timer copies both encoder counters in hardware. At 5 mm/s in Z a 200 µs flash smears the edge over 1 µm (calculated).

## 6. Spindle and Z

- **Spindle:** 600 lines per turn, open collector (Omron E6B2-CWZ6C type, 100 kHz max, sourced), 2400 counts per turn. At
  3000 r/min that is 30 kHz per channel (calculated).
- **Z:** the encoder output of the Z servo drive, 5000 counts per motor turn on a 5 mm screw, so 1 µm per count, with one
  index per turn ([lathe-board.md](lathe-board.md)).
- The scanner counts both itself. LinuxCNC's own positions come once per servo cycle, which is far too coarse for a flash of 200 µs.

## 7. Temperature

**One TMP117** on I²C address 0x48, read by the controller once per second between two frames and sent with every frame. In
TLS-2 the chuck and flange datum corrects slow drift (`docs/optics/compact.md` section 5), so one sensor for the thermal term
is enough (issue #140). ±0.1 °C from −20 to 50 °C, 1.7 to 5.5 V (sourced: TI SNOSD82D).

- **Place:** our own 14 × 9 × 0.8 mm board (`temp-board.md`, issue #162), held with thermally conductive tape on the side
  of the optics plate and the L2 bar of the receiver. It reads the metal that holds L2 and the CCD, not the air.
- **Wires:** 3.3 V, GND, SDA and SCL are cores 9 to 12 of the receiver's 14-core cable (`sensor-board.md`).
- **Bus check (calculated):** 100 kHz, about 0.55 m from controller to sensor. With 150 pF/m and 20 pF of pins (assumed) the
  bus holds about 100 pF, limit 400 pF. With 4.7 kΩ on the carrier board and none on the board the edges rise in
  0.8473 · R · C = 0.41 µs, limit 1 µs (NXP UM10204, standard mode, **unverified** against the text).
- **Second sensor:** `temp_lens_C` stays `NaN`. If the thermal test on the bench shows a gradient along the plate, a
  second board is needed with ADD0 on 3.3 V (address 0x49), wired in parallel.

## 8. Power

All of the scanner runs from the lathe board's 5 V supply, set to 5.2 V and fused ([lathe-board.md](lathe-board.md)); 0.6 A is
planned. USB carries data only: its 5 V just tells the controller that a computer is there. While it is on, the LED takes 1.19 W
and its transistor at most 0.65 W ([carrier-board.md](carrier-board.md)); the CCD takes 25 mW (75 mW at most, sourced).
