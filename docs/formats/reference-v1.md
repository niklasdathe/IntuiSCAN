# reference-v1.json: the chuck band and the spindle flange

Written by `intuiscan reference flange | band` and by `replay --ref-out`. It holds what the head needs
to find the spindle axis again before every scan (`docs/optics/reference-ring.md` §3b, §4):
the radius of two reference surfaces over the spindle angle.

```json
{
  "format": "intuiscan-reference-v1",
  "calibration": "<calib id>",
  "method": "fit",
  "flange": { "z_mm": -62.0, "n_frames": 125, "rms_um": 0.19,
              "r": { "mean_mm": 48.0003, "cos_mm": [0.0037, "..."], "sin_mm": [0.0016, "..."] } },
  "band":   { "z_mm": -8.0, "n_frames": 125, "rms_um": 0.21, "r": { "...": "..." } },
  "last_x_c_mm": -0.0021,
  "last_step_mm": 1.8003,
  "source": "sim"
}
```

| Key | Meaning |
|---|---|
| `calibration`, `method` | the tables are readings of one frozen calibration with one edge method; the runtime refuses them with any other |
| `flange`, `band` | table `R(θ) = mean + Σ cos_mm[k−1]·cos kθ + sin_mm[k−1]·sin kθ` (mm, k = 1…15 at most), the Z it was read at, frames used and RMS of what the series leaves over. `band` is absent until it is recorded |
| `last_x_c_mm` | mean axis position at the last accepted reading of band or flange, for the 2 µm jump check |
| `last_step_mm` | mean band radius minus mean flange radius at the last check, for the warm-up check |
| `source` | `sim` when any capture in it was simulated |

Fifteen undulations per revolution is a usual roundness filter limit (ISO 12181-2, **unverified**).
Fewer are stored when the frames of a reading lie too far apart. Frames far off the curve (a
chip) are left out and counted (Hampel identifier, 5 robust σ).

**What the tables contain.** The flange is recorded against the mean axis position, so its
table holds the runout of the plate and the error motion that the spindle repeats every turn.
The two cannot be told apart without a reversal test. The band table is made from the flange,
`R_band(θ) = X_band(θ) − (X_flange(θ) − R_flange(θ))`, without a gauge pin.

## Sequence

```
# once per calibration: the flange (--pin when the axis has moved since the calibration)
intuiscan reference flange flange/ [--pin pin/] --calib calib.json --out ref.json
# after every chuck change: the band from the flange
intuiscan reference band band/ --flange flange/ --ref ref.json --calib calib.json --out ref.json
# every scan on the Intui lathe: flange, part, flange. No band needed (issue #150)
intuiscan replay part/ --calib calib.json --ref ref.json --flange before/ --flange-after after/ \
                 --ref-out ref.json --out edges.csv
# seating and warm-up, any time; --minutes = time since the last check
intuiscan reference check band/ --flange flange/ --ref ref.json --calib calib.json --minutes 10
# or from the band: band, part, band
intuiscan replay part/ --calib calib.json --ref ref.json --band before/ --band-after after/ \
                 --ref-out ref.json --out edges.csv
```

| Check | Limit | Result |
|---|---|---|
| runout of the band or flange read for a scan against its table | 2 µm | datum invalid: dirt, or the chuck moved |
| mean axis against the last accepted reading | 2 µm | datum invalid: dirt, bumped head, not warm yet |
| more than 1 in 10 frames off the curve | – | datum invalid: dirt |
| axis before against after the scan | 1 µm | datum invalid: drift during the scan |
| runout of the band against the flange (`check`, `band`) | 2 µm | chuck not seated as before |
| band against flange over time (`check --minutes`) | 0.5 µm per 10 min | not warm enough to scan |

The 0.5 µm limit is assumed; the others are from `reference-ring.md`. An invalid datum does not stop the
run: edges-v1 gets `# datum_invalid=`, and `profile` sets the flag *invalid datum* on every
sample that needs the centerline. Samples measured with both edges keep their flags.
A reading that failed a check is never written to `--ref-out`.
