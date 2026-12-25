# Firmware of the scanner's controller

Issue #177. Status: **written and run on a simulated controller, never on hardware.** The USB rate is estimated, not measured.

![one frame](../figures/electronics/firmware_frame.png)

One Black Pill (STM32F401) on the [carrier board](carrier-board.md) reads the line sensor, flashes the LED, latches spindle and Z
at the middle of every flash and sends everything as one stream: [scan-stream-v1](../formats/scan-stream-v1.md).
Pure Rust, our own code, in `firmware/`; Rossel's firmware was not used.

## First test on hardware: how fast is USB?

This needs only a bare Black Pill (F401CC or CE) on a USB cable and a Linux computer. Do it before ordering the carrier board.

1. Hold BOOT0, press and release NRST, release BOOT0. The module is now in ST's USB bootloader.
2. `dfu-util -a 0 -s 0x08000000:leave -D intuiscan-firmware.bin`
3. `intuiscan linktest --port /dev/serial/by-id/usb-Intui_IntuiSCAN_scanner*`

It prints the frames per second that arrive without error. 125 are needed. If fewer arrive, the firmware must send only the pixels
around the edges (`design.md` section 4). Later updates need no buttons: `intuiscan bootloader --port …`, then step 2.

The file comes from the CI run of a pull request (artifact `intuiscan-firmware`), or from
`cd firmware && cargo build --release && python3 make_bin.py`.

## One frame

| Time | What happens |
|---|---|
| 0 | the flash ends |
| 10 µs | ICG falls, 0.5 µs later SH opens for 2 µs: the charge moves into the shift register |
| 17 µs to 7.41 ms | 3694 pixels, 2 µs each, converted in the last part of each pixel |
| until 8 ms | the LED flashes; its middle latches spindle, Z and LED current |

- **The LED is off during the readout**, so its current does not disturb the conversion. That limits the exposure to 592 µs at 125
  frames per second; a longer one makes the frame longer (1100 µs: 117.6 per second). `record` does this by itself.
- **The timers do all of it.** The processor only collects results, so its delays cannot move an edge or a latch.
- **The converter never pauses.** Its buffer is exactly as long as a frame, so pixel 0 always lands at the same place. If a sample
  were ever lost, the check at the end of the buffer stops the capture with an error instead of sending shifted pixels.
- The first exposure after a start empties the sensor and is not sent.

| Timer | Job |
|---|---|
| TIM3 | 2 MHz clock of the sensor; starts TIM2 and TIM5 in step |
| TIM5 | one converter trigger per pixel |
| TIM2 | ICG, SH, LED and the latch. ICG and SH need two edges per frame, DMA loads the next one |
| TIM1, TIM4 | count spindle and Z; copy the count at the index pulse and at the latch |

## When something is wrong

| | |
|---|---|
| Program stuck or crashed | the watchdog restarts it within about 1 s; the board's resistor keeps the LED off |
| Port closed, cable pulled, computer asleep | the sensor stops, the LED goes off |
| Computer too slow | whole frames are dropped and counted |
| LED current below 90 %, supply below 4.6 V | the frame is flagged in `aux.csv` (limits: our own) |
| Z drive switched off and on | `record` reports the lost Z counts at the next index of the Z motor |
| Thermometer missing | temperature is `NaN` |
| No computer on the USB plug | the controller stays off the bus and waits |

## The simulated bench

`sim/firmware/` runs the compiled firmware on an emulated Cortex-M4 (Unicorn) with our own models of the chip's timers, converter,
DMA, USB and pins, written from ST's manual RM0368, and of the line sensor, LED, encoders and thermometer. `intuiscan record` and
`intuiscan linktest` are tested against it through a serial port. Run it: `pytest sim/firmware -n 4`.

| | result | kind |
|---|---|---|
| Every pixel of every frame | equals the sensor model, in six settings from 20 µs to 8 ms exposure | simulated |
| Spindle and Z | within 1 count of the true position at the middle of the flash, at up to 6000 r/min and 0.5 m/s | simulated |
| USB | 181 full frames per second | estimated: bus times and 1.3 clocks per instruction assumed |
| Processor load at 125 frames per second | about half | estimated, same assumptions |
| Memory | 33 kB program, 40 kB data of 64 | read from the build |

## What the simulation cannot show

These need the hardware, in this order:

1. USB rate (above).
2. Latching: the manual describes a capture on the internal trigger and the encoder mode separately. That both work together in one
   timer is our reading. Test: with the spindle standing still, `spindle` must stay constant, and turning by hand it must follow.
3. Sensor pulses with an oscilloscope: ICG, SH, and the clock, which must be high when ICG rises (`FM_LEAD`). The planned times
   keep the limits t1 to t4 of Toshiba's datasheet (rev. 1.3, page 8).
4. Pixel 32 must be the first light one: `record --kind flat` checks it. The delay of the amplifier can shift the best sampling
   moment (`SAMPLE_TICK`).
5. Polarity: the firmware expects the inverting bridge JP1 of the sensor board, as delivered (`INVERTING`).
6. Which edge of the index pulse is used: the rising one at the chip, the falling one on the cable. Any edge works as long as it
   is always the same; it differs from LinuxCNC's by up to the width of the pulse.
7. The restart into the bootloader.

The USB identity 1209:0001 is the public test number of pid.codes. A product needs its own.
