# θ/Z stream v1 (`aux-stream-v1`)

What the controller that counts spindle and Z sends over USB serial while the line sensor runs: one text line per sensor frame. Read by
`intuiscan record` (`crates/intuiscan-acq/src/pico.rs`).

Since issue #160 one controller does both jobs (`docs/electronics/carrier-board.md`). It has too few USB endpoints for two serial
ports, so its firmware needs one stream that carries pixels and this row together. That format is not defined yet; this one
stays valid for a separate sync board.

**Our own definition; no firmware sends it yet and nothing has run on hardware.** No
published standard covers this, the framing (`$ … *checksum`) follows the pattern of
NMEA 0183 with a stronger checksum.

```
$ISA,0,4000,-12300,0,8000,350.0,22.125,22.000,0*1B59
$ISA,1,12000,-12308,19,8000,350.0,22.125,22.000,0*D878
```

`$ISA,` + one row of raw-v1 `aux.csv` + `*` + checksum + CR LF:

| Field | Unit | Meaning |
|---|---|---|
| `frame` | | number of ICG edges since the start command, 0 for the first frame |
| `t_us` | µs | exposure midpoint since the start command, controller clock |
| `z_counts` | counts | Z scale latched at the exposure midpoint |
| `theta_counts` | counts | spindle encoder latched at the exposure midpoint, 0 at the index, modulo counts per revolution |
| `exposure_us`, `led_mA` | µs, mA | exposure and measured LED current |
| `temp_head_C`, `temp_lens_C` | °C | `NaN` when a sensor does not answer |
| `flags` | | raw-v1 `aux.csv` flags |

- **Checksum:** CRC-16/IBM-3740 (polynomial 0x1021, start 0xFFFF; check value of
  `123456789` is `29B1`) over the characters between `$` and `*`, four upper-case hex digits.
- **Order:** lines come in frame order. A line that is damaged or missing loses only its own
  row: the reader sees the next frame number and marks the frame in between as having no
  θ/Z row (raw-v1 flag bit 3).
- **Rate:** about 70 bytes at 125 frames/s, 9 kB/s.
- **Pairing with the pixels:** the published Rossel firmware sends no frame counter, so the
  host numbers the frames it receives from 0. A lost pixel frame then shifts the pairing
  without a sign. The firmware fork has to add the counter (issue #12).
