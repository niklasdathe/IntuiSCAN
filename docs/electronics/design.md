# TLS-1 electronics (design proposal, v0.1, 2026-12-20)

Nothing here is built or measured. Numbers are tagged: **sourced** (datasheet/page,
cited), **calculated** (from sourced numbers, formula shown), **assumed**,
**prediction**.

![wiring](wiring.png)

(`wiring.svg` / `wiring.png`, drawn by `make_wiring.py`.)

> **Changed on 2026-12-23 (issue #160):** on the lathe one STM32F401 does the work of both controllers, on our own board in the
> electronics box: [carrier-board.md](carrier-board.md). The Pico 2 below is only the first bench proposal; sections 5 and 6 keep
> its reasoning. Its firmware is our own ([firmware.md](firmware.md)), not a fork of Rossel's. Where they differ, those two are right.

## 1. Decision: modules, two small MCUs, no custom PCB at first

- **CCD readout: E. Rossel's open TCD1304 design** (FreeBSD licence for firmware and
  Eagle files, https://tcd1304.wordpress.com/licenses/) on a WeAct STM32F401 "black pill"
  with his breakout board for the sensor. It is the only readout found whose protocol
  and timing are published, and the licence lets us add what we need. Chinese "USB
  linear CCD TCD1304" modules (eBay, ~EUR 147 delivered) publish neither ADC
  resolution, frame rate, protocol nor sync I/O; they stay a fallback.
- **Sync MCU: Raspberry Pi Pico 2 (RP2350)** for encoder counting, LED strobe, latching
  and temperatures. Its PIO blocks count quadrature at MHz rates without CPU load
  (RP2350 datasheet, PIO chapter — not re-checked here), and it leaves the Rossel
  firmware almost untouched.
- **No custom PCB is needed** for the experiment and bench builds. A custom board becomes
  worthwhile only for (a) a gain/offset stage plus 16-bit ADC (section 3) and (b) a
  head board that merges breakout, LED driver and level shifters for the lathe build.
  Outline only, in section 8.

## 2. Sensor and readout (sourced)

TCD1304DG (datasheet https://www.spectralproducts.com/pdf/ToshibaTCD1304.pdf, Ta = 25 °C,
VAD = VDD = 4.0 V, fDATA = 0.5 MHz, tINT = 10 ms): 3648 effective pixels, 8 × 200 µm;
sensitivity 160 V/lx·s typ; V_SAT 600 mV typ (450 min); dark 2 mV typ / 5 max; PRNU ≤ 10 %;
register imbalance ≤ 3 %; DR 300 typ; output impedance 0.5–1.0 kΩ; fM 0.8 / 2.0 / 4.0 MHz
(4.0 needs VDD ≥ 4.0 V); fDATA ≤ 1.0 MHz; PD 25 mW typ, 75 mW max; supply 3.0–5.5 V.

Rossel firmware (https://tcd1304.wordpress.com/the-firmware/): fM = 2.0 MHz (USB/UART
builds), pixel clock fM/4; integration t_int = SH / fM; constraint ICG = n·SH ≥ 14776
(and ≥ 30000 with averaging); host command 12 bytes `45 52 | SH u32 | ICG u32 | cont |
avg`; reply 3694 × u16 (7388 bytes). Published speeds: UART 1.4 Hz, USB live view > 10 Hz
(black pill), ~100 Hz via SPI to a Raspberry Pi
(https://hackaday.io/project/9829-linear-ccd-module). Open details: byte order of the
u32 fields and which of the 3694 values are dummies — `docs/formats/raw-v1.md` assumes
active pixels 32…3679 (TCD1304 datasheet layout) — confirm on the first real frame.

## 3. ADC resolution vs signal swing (calculated)

The OS output sits at a DC level and falls by at most V_SAT = 0.6 V with light. Through a
unity-gain follower into a 3.3 V, 12-bit ADC: LSB = 3.3 V / 4096 = 0.806 mV, so the
signal uses 600 / 0.806 ≈ **745 codes (≈ 9.5 bits)**. Quantisation noise
0.806 / √12 = 0.23 mV rms, below the assumed 1 mV rms dark noise
(`sensor.dark_noise_mV_rms`, assumed) — the ADC is not the first limit, but a gain-4
stage with offset (0.6 V → 2.4 V) would make it negligible. ADC ENOB of the STM32F401
and RP2350 internal ADCs: not verified here (datasheet tables not read); the RP2040's
DNL defect is a reason to keep the CCD on the STM32.

## 4. Data rate vs USB (calculated)

| Case | Payload |
|---|---|
| 3694 px × 16 bit × 125 Hz | **7.39 Mbit/s** (923 kB/s) |
| 3694 px × 12 bit packed × 125 Hz | 5.54 Mbit/s (693 kB/s) |
| 2 ROIs × 256 px × 16 bit × 125 Hz | 1.02 Mbit/s |
| hard limit 135.3 Hz (ICG = 14776 at 2 MHz), 16 bit | 8.0 Mbit/s |

USB full speed signals at 12 Mbit/s; bulk transfers carry at most 19 × 64 bytes per
1 ms frame = 1.216 MB/s = 9.73 Mbit/s (USB 2.0 specification §5.8.4, Table 5-9 —
**unverified**, from memory of the spec, not re-read). So full 16-bit frames at 125 Hz use
~76 % of the theoretical bus — feasible in principle but far above the > 10 Hz that the
published firmware reaches. Plan: (1) pack 12 bit, (2) double-buffer DMA and send while
integrating, (3) fall back to ROI transfer (the edge estimator needs only pixels around
the edge(s)) or Rossel's SPI-to-Pi path. Measured throughput goes into
`docs/electronics/measured.md` when hardware exists.

## 5. LED, driver and synchronisation

LED: Luminus SST-10-G (starboard LST1-01G01-GRN1-00), peak 527 nm typ (515–540), FWHM
33 nm typ, 1 mm², 190–350 mW at 350 mA, V_F 2.8–4.0 V at 350 mA, I_F max 1.5 A,
R_th 5.3 °C/W (datasheet, see bom.md). Mean Well NLDD-H drivers dim by PWM at 100 Hz–1 kHz
only, need 10–56 V input and give no rise time
(https://www.meanwell.com/Upload/PDF/NLDD-H/NLDD-H-SPEC.PDF) — fine for DC, useless for
µs strobes. Chosen: **own linear constant-current sink**: op-amp drives a logic-level
MOSFET with a sense resistor in its source; set point from a reference divider; the
op-amp's non-inverting input is pulled to 0 by the Pico's STROBE line (open-drain) to
switch the LED off. 350 mA through 0.5 Ω = 0.175 V. Supply 5 V from a separate adapter:
MOSFET loss (5 − 3.4 − 0.175) × 0.35 = 0.50 W DC (calculated; 0.71 W at V_F min), so a
small heatsink; at 12 V it would be 2.9 W. Rise/settle a few µs with a 1 MHz op-amp
(**prediction**) → keep strobes ≥ 20 µs and flag frames where the LED current monitor
(ADC on the sense resistor) is not settled (`aux.csv` flag bit 1).

Two operating modes:

1. **DC light, shutter = frame** (default, best photometric stability): SH = ICG period,
   so every frame integrates for one full period T. The Pico timestamps the SH edges;
   exposure midpoint t_mid = t_SH(k) + T/2; θ and Z are latched at both SH edges and
   averaged (exact for constant speed; the difference gives speed). Which SH interval a
   read-out frame belongs to must be checked on hardware (assumed: the frame read after
   ICG k holds the charge of the interval before it) — a single LED pulse in one known
   interval shows it.
2. **Strobe** (fast Z scans, eccentric parts): the LED is on for a window τ (20–500 µs)
   inside each integration interval at a fixed delay after SH; θ and Z are latched by the
   PIO at the strobe midpoint. Smear in a Z scan at v_z = 5 mm/s and τ = 100 µs: 0.5 µm
   (calculated).

Latching: PIO state machines count A/B quadrature for both axes continuously; at the
latch instant a third state machine (or a GPIO edge interrupt with the PIO FIFO read)
copies both counts with the 1 µs timer. Latency between the event and the copy is a fixed
number of system clocks (prediction ≤ 0.1 µs at 150 MHz) → angle error at 3000 r/min
< 0.002° (calculated). Frame identification: the Pico counts ICG edges from the
host's start command; the Rossel firmware fork should add the same counter to each frame
(work item) so that dropped USB frames cannot mis-pair frames and aux rows.

## 6. Encoder and scale inputs (proposals; the lathe does not exist yet)

- Spindle: E6B2-CWZ6C-type 600 P/R, NPN open collector, 5–24 V, 100 kHz max, rise ≤ 1 µs
  (Omron datasheet p. 2). Supply at 5 V, pull-ups to 3.3 V (open collector, no level
  shifting needed). 600 P/R at 3000 r/min = 30 kHz per channel.
- Z: Sino KA300 glass scale, 1 µm resolution, TTL A/B/Z (or EIA-422) at 5 V, 80 mA
  (Sino KA manual). TTL 5 V → 3.3 V with a resistive divider or 74LVC buffer; EIA-422 needs
  a receiver (e.g. AM26LV32-type; not chosen yet). At 1 µm counts and 60 m/min the
  edge rate is 1 MHz (calculated) — PIO handles it, an interrupt-driven counter would not.
- On the lathe both signals already exist in LinuxCNC; the head must count them itself
  (parallel tap, high-impedance) because LinuxCNC's servo-thread timestamps are far too
  coarse for µs latching.

## 7. Temperature and heaters

**One TMP117** on I²C address 0x48, read by the controller once per second between two frames and sent as `temp_head_C`
(`docs/formats/aux-stream-v1.md`). TLS-1 planned three. In TLS-2 the chuck and flange datum corrects slow drift
(`docs/optics/compact.md` section 5), so one sensor for the thermal term is enough (issue #140).
±0.1 °C from −20 to 50 °C, 1.7 to 5.5 V (sourced: TI SNOSD82D).

- **Place:** our own 14 × 9 × 0.8 mm board (`temp-board.md`, issue #162), held with thermally conductive tape on the side
  of the optics plate and the L2 bar of the receiver. It reads the metal that holds L2 and the CCD, not the air.
- **Wires:** 3.3 V, GND, SDA and SCL are cores 9 to 12 of the receiver's 14-core cable (`sensor-board.md`).
- **Bus check (calculated):** 100 kHz, about 0.55 m from controller to sensor. With 150 pF/m and 20 pF of pins (assumed) the
  bus holds about 100 pF, limit 400 pF. With 4.7 kΩ on the carrier board and none on the board the edges rise in
  0.8473 · R · C = 0.41 µs, limit 1 µs (NXP UM10204, standard mode, **unverified** against the text).
- **Second sensor:** `temp_lens_C` stays `NaN`. If the thermal test on the bench shows a gradient along the plate, a
  second board is needed with ADD0 on 3.3 V (address 0x49), wired in parallel.

Optional heaters (TLS-1 idea, not in the v3 head): 12 V polyimide film per lens cell, MOSFET-switched by Pico PWM.

The controller, the LED driver and all plugs sit in a die-cast box on the scanner post: `saddle-box.md` (issue #128).

## 8. Power budget (sourced / calculated / assumed)

| Load | Supply | Power |
|---|---|---|
| TCD1304DG | 4–5 V from MCU board | 25 mW typ, 75 mW max (sourced) |
| STM32F401 board | USB 5 V | ~0.1–0.2 W (assumed) |
| Pico 2 | USB 5 V | ~0.1 W (assumed) |
| TMP117 | 3.3 V | < 1 mW (assumed) |
| LED 350 mA DC | 5 V adapter | 1.19 W in LED + 0.50 W in MOSFET (calculated) |
| Spindle encoder | 5 V | ≤ 0.5 W (assumed; current not read from the datasheet) |
| Z scale | 5 V | 0.40 W (80 mA, sourced) |
| Heaters (2) | 12 V | 5–10 W (assumed) |

USB-bus load stays < 0.5 W; LED, encoder, scale and heaters run from one 12 V 2 A adapter
with a 5 V buck — keep the LED return separate from the CCD analogue ground.

## 9. Later custom head PCB (outline only)

The CCD part of this outline is now designed: [sensor-board.md](sensor-board.md) (26 × 50 mm, sockets, 4 V
clock drivers, OS buffer and gain stage). The ADC, LED driver and counters stay outside the head.

TCD1304 socket + 74HC04 clock buffers (as Rossel), OS → offset-and-gain amplifier →
16-bit SAR ADC (SPI) read by the STM32 or by the Pico's PIO, LED CC sink with current
monitor, two quadrature input buffers (TTL and EIA-422), I²C header for the TMP117, heater
MOSFETs, 12 V in. Only if section 3/4 measurements show the module path limits
repeatability or speed.
