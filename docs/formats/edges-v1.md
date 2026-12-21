# Edge and profile outputs v1

## edges-v1.csv (one row per detected edge per frame)

```
frame,t_us,z_mm,theta_rad,u_px,x_mm,sigma_um,polarity,method,flags
```

- `u_px`: edge position on the sensor in active-pixel units (0 = centre of first active pixel).
- `x_mm`: physical radial position X (radius from the spindle axis) after calibration.
- `sigma_um`: 1-σ statistical uncertainty of this single reading from the fit (noise only).
- `polarity`: `+1` dark→bright with increasing u, `-1` bright→dark.
- `method`: `fit` (edge-spread model fit) or `thr` (interpolated 50 % threshold).
- `flags`: bit 0 saturated, bit 1 low contrast, bit 2 fit did not converge, bit 3 edge
  within 8 px of the field end, bit 4 more edges than expected, bit 5 outside
  calibrated field, bit 6 contamination suspected (flat-field deviation near the edge, a dip of the open beam next to it in the frame, or a fixed dip found across the frames of the capture).

## calib-v1.json (frozen calibration)

Map from sensor `u_px` to object `X` and the centerline datum, with the data it was fitted
on: see [calib-v1.md](calib-v1.md). Its artifacts input: [artifacts-v1.md](artifacts-v1.md).

## profile-v1.json (for IntuiCAM)

```json
{
  "format": "intuiscan-profile-v1",
  "units": "mm",
  "axes": "ISO 841: z along spindle, r = radius",
  "calibration": "<calib id>",
  "samples": [
    {"z": -12.30, "r_mean": 9.9985, "r_min": 9.9960, "r_max": 10.0011,
     "runout": 0.0051, "n": 412, "u95_um": 2.1, "flags": 0}
  ]
}
```

`u95_um` is the expanded (k = 2) uncertainty estimate of `2·r_mean` (diameter) for
that sample. `flags` mark unreliable regions (shoulder transition, edge leaves field,
contamination, invalid datum). Automatic machine corrections must not use samples with
any flag set, and stay disabled during prototype validation.
