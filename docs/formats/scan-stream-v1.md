# Scan stream v1 (`scan-stream-v1`)

What the scanner's controller and the PC say to each other over one USB serial port. Written by the firmware (`firmware/`), read
by `intuiscan record --port` (`crates/intuiscan-acq/src/scanner.rs`). Both use the same code, `crates/intuiscan-wire`.

**Our own definition; nothing has run on hardware yet.** No published standard covers it. All numbers are little-endian.

## Packets from the controller

| Bytes | Content |
|---|---|
| 0 to 3 | `ISC1` |
| 4 | type: 1 frame, 2 status |
| 5 | flags of a frame |
| 6, 7 | length of the body: 5576 for a frame, 20 for a status |
| 8 … | body |
| last 4 | checksum over everything before it: CRC-32/ISO-HDLC (the one of Ethernet; `123456789` gives `CBF43926`) |

A reader that finds a wrong checksum goes on one byte later and looks for the next `ISC1`.

### Frame, 5588 bytes in all

| Byte of the packet | Type | Meaning |
|---|---|---|
| 5 | u8 | bit 0: `index` is valid, bit 1: `z_index` is valid, bit 2: the LED flashed, bit 3: made-up link test frame |
| 8 | u32 | `frame`: exposures since the start, 0 for the first one sent. A gap is a lost frame |
| 12 | i32 | `z`: Z counts at the middle of the exposure |
| 16 | i32 | `spindle`: spindle counts at the middle of the exposure |
| 20 | i32 | `index`: spindle counts at the last index pulse |
| 24 | i32 | `z_index`: Z counts at the last index pulse of the Z motor |
| 28 | u16 | LED current monitor in the middle of the flash, converter code: 5.99 V/A, 3.3 V = 4096 |
| 30 | u16 | half of the 5 V supply, converter code |
| 32 | i16 | head temperature in 1/128 °C, −32768 when the thermometer does not answer |
| 34 | u16 | `dropped`: frames lost since the start because USB was too slow |
| 36 | u16 | number of pixels, 3694 |
| 38 | u16 | 0 |
| 40 | 5541 bytes | pixels, 12 bit each, two in three bytes, lowest bits first (`Mono12p` of the EMVA naming convention, **unverified** against its text) |
| 5581 | 3 bytes | 0 |

- The counts start at 0 when the controller gets power and are never reset, so a second recording continues in the same coordinates.
- While bit 1 is clear, nothing shows that Z works: the Z lines are undefined while the drive is off
  ([lathe board](../electronics/lathe-board.md)). `record` counts these frames, warns and marks them in
  `aux.csv` ([raw-v1](raw-v1.md)). It does the same for frames in which Z has
  counted more than a motor turn since `z_index`, because an index pulse is then missing.
- Z counts can also be lost later, when the drive is switched off and on. Index pulses of the Z motor lie whole turns apart (5000
  counts, `--z-counts-per-turn`), so the PC finds the loss at the next pulse, at most one turn (5 mm) later, and `record` says at which
  frame and by how much Z shifts. Not found: a loss of 4 counts or less (the pulse has two edges, its width is assumed), a loss
  of exactly whole turns, and a loss after the last pulse of a recording.
- Spindle angle = (`spindle` − `index`) modulo counts per turn. The controller need not know the counts per turn, and an error
  cannot add up over many turns. The PC also checks that index pulses lie whole turns apart.
- One frame in 16 measures the supply instead of the LED current and repeats the LED value before it.
- Time of the exposure = `frame` divided by the frame rate; the timers are exact, so it is not sent.

### Status

The answer to every command, and sent by itself when the controller stops because of an error.

| Byte of the body | Type | Meaning |
|---|---|---|
| 0 | u8 | version of this format, 1 |
| 1 | u8 | error: 0 none, 1 damaged or unknown command, 2 rate or exposure not possible, 3 readout and exposure out of step |
| 2 | u8 | 1 while frames are sent |
| 3 to 5 | 3 × u8 | firmware version |
| 6, 8 | 2 × u16 | `buffer`, `buffers` of the command |
| 10 | u16 | 0 |
| 12 | u32 | exposure of the command, µs |
| 16 | u32 | frames dropped |

## Commands to the controller, 24 bytes

| Byte | Type | Meaning |
|---|---|---|
| 0 | 4 bytes | `ISCC` |
| 4 | u8 | 0 stop, 1 start, 2 link test, 3 restart into the bootloader |
| 5 | u8 | bit 0: flash the LED, bit 1: read the unity-gain output of the sensor board |
| 6 | u16 | `buffer`: pixel times per buffer, 3703 to 4320 |
| 8 | u16 | `buffers` per frame, at least 1 |
| 10 | u16 | 0 |
| 12 | u32 | exposure in µs: a multiple of 4, at least 20 |
| 16 | u32 | stop after this many exposures, 0: never |
| 20 | u32 | checksum as above |

Frames per second = 500 000 / (`buffer` × `buffers`); 4000 × 1 gives 125. The exposure must fit behind the readout:
at most 2 µs × (`buffer` × `buffers` − 3703). A command always stops what was running first. Other bytes on the line are ignored.

**Link test:** pixel *i* of frame *n* is (1021 *i* + *n*) modulo 4096. The controller sends as fast as USB takes the data.

## Load on USB (calculated)

5588 bytes × 125 per second = 699 kB/s, 57 % of the largest full-speed bulk rate (19 × 64 bytes per ms, USB 2.0 table 5-9,
**unverified**).
