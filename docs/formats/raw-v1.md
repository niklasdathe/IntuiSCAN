# Raw capture format v1 (`raw-v1`)

Written by the acquisition runtime (real sensor) and by the simulation (synthetic
captures); read by the Rust edge estimator (`intuiscan replay`). One capture = one
directory:

```
capture/
  meta.json     capture-wide metadata (UTF-8 JSON)
  frames.u16    N frames x P pixels, little-endian u16, row-major, no header
  aux.csv       one row per frame (header line first)
  truth.json    SIMULATION ONLY: ground truth. The estimator must never open it.
```

## meta.json

```json
{
  "format": "intuiscan-raw-v1",
  "sensor": "TCD1304DG",
  "pixels": 3694,                  // elements per frame as stored (incl. dummy/shielded)
  "active_first": 32,              // index of first active pixel (TCD1304: 32)
  "active_count": 3648,
  "pitch_um": 8.0,
  "adc_bits": 12,
  "polarity": "inverted",          // "inverted": CCD output voltage falls with light, so
                                   //  counts fall with light (TCD1304 modules); "normal"
  "dark_ref_pixels": [16, 28],     // half-open range of light-shielded pixels (optical black)
  "frame_rate_hz": 125.0,
  "params_version": "0.1.0",       // params/tls1.yaml version used
  "source": "sim",                 // "sim" or "sensor"
  "kind": "measure",               // "measure", "dark" or "flat"
  "notes": "free text"
}
```

All of these keys are required. A capture can also have `z_um_per_count` and `theta_counts_per_rev`
(without them no Z and no θ), `dark_capture` and `flat_capture` (paths of these captures) and
`artifact_id` (the pin in a calibration capture). Any other key is refused, so that a mistyped one
is noticed.

## aux.csv

```
frame,t_us,z_counts,theta_counts,exposure_us,led_mA,temp_head_C,temp_lens_C,flags
0,0,0,0,200,350.0,22.10,22.05,0
```

- The header is exactly this line, with one row per frame and a number in every column (`nan` only for a
  temperature that was not read). Anything else is refused.
- `t_us`: time of the exposure midpoint (µs since capture start).
- `z_counts`: Z scale count latched at the exposure midpoint; scale factor
  `z_um_per_count` in meta.json.
- `theta_counts`: spindle encoder count latched at the exposure midpoint, modulo
  `theta_counts_per_rev` (meta.json).
- `flags`: bit 0 = saturated pixel present, bit 1 = LED not settled, bit 2 = encoder
  index missing (θ unusable, Z good), bit 3 = no θ/Z row arrived for this frame
  (`z_counts` and `theta_counts` are placeholders; the frame gets no Z and no θ), bit 4 = low
  5 V supply at the electronics box, bit 5 = Z counts were found to be lost or added, bit 6 = no Z index within
  the last motor turn (Z not confirmed), bit 7 = spindle counts were found to be lost or added, other bits reserved.
- Bits 5 and 7 stand at the frame where the next index pulse showed the loss
  ([scan-stream-v1](scan-stream-v1.md)); it happened up to one turn earlier. `info`, `replay` and everything else
  that reads the capture warns. Only the scanner's own controller sets bits 5 to 7.

## Dark and flat frames

Dark (LED off) and flat (LED on, no object) captures use the same format with
`"kind": "dark"` / `"kind": "flat"` in meta.json.
