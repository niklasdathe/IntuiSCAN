# Edge and profile outputs v1

## edges-v1.csv (one row per detected edge per frame)

```
frame,t_us,z_mm,theta_rad,u_px,x_mm,sigma_um,polarity,method,flags,sigma_px,width_px,contrast
```

The header is exactly this line, and every row has all 13 columns. Lines starting with `#` stand before it.
`source` is required; any other key than these is refused:

```
# source=sim
# datum_z_mm=-10.000000
# datum_drift_um=0.214
# z_range_mm=-60.000000 2.000000
# datum_invalid=axis moved by +1.4 um during the scan
# z_invalid=Z counts lost or added 1x, first seen at frame 13: repeat the scan
```

- `source`: `source` of the raw capture's `meta.json`: `sim` for simulated frames, `sensor`
  for a real capture. With `replay --rezero`, `sim` when either capture was simulated.
- `datum_z_mm`: Z of the datum pin of `replay --rezero` or of the chuck band or spindle flange of
  `replay --ref`; absent without either.
- `datum_drift_um`: how far the axis moved between the readings of band or flange before and
  after the scan (`--band-after`, `--flange-after`).
- `z_range_mm`: lowest and highest Z of the frames that had light, also those without an edge. It
  tells whether the scan went on past the end of the part.
- `datum_invalid`: why the chuck band or spindle flange must not be trusted ([reference-v1.md](reference-v1.md));
  absent when every check passed.
- `z_invalid`: why Z must not be trusted ([raw-v1](raw-v1.md) flag bit 5); absent when no lost count was found.

- `u_px`: edge position on the sensor in active-pixel units (0 = centre of first active pixel).
- `x_mm`: physical radial position X (radius from the spindle axis) after calibration.
- `sigma_um`: 1-σ statistical uncertainty of this single reading from the fit (noise only).
- `polarity`: `+1` dark→bright with increasing u, `-1` bright→dark.
- `method`: `fit` (edge-spread model fit), `thr` (interpolated 50 % threshold) or `tpl` (measured edge template).
- `sigma_px`, `width_px`, `contrast`: uncertainty and width σ of the edge on the sensor (px), and its height (−1 to 1).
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
  "method": "fit",
  "dz": 0.2,
  "source": "sensor",
  "u95_excludes": ["guideway", "datum-drift", "surface"],
  "samples": [
    {"z": -12.30, "r_mean": 9.9985, "r_min": 9.9960, "r_max": 10.0011,
     "runout": 0.0051, "n": 412, "u95_um": 2.1, "flags": 0,
     "datum": "centerline", "ecc_phase": 1.78}
  ],
  "shoulders": [],
  "faces": [],
  "axial": {"slice_mm": 0.2, "u_per_mm_um": 0.0, "excludes": ["beam-tilt", "z-scale"]},
  "warnings": []
}
```

| Key | Type | Meaning |
|---|---|---|
| `format`, `units`, `axes`, `dz` | | file format, mm, ISO 841, bin width in Z (mm) |
| `calibration`, `method` | string | calib-v1 `id` (`none` without one), edge method |
| `source` | string | **`sim`: made from simulated frames or with a simulated calibration, not a measurement.** `sensor`: real capture. |
| `guideway` | object or absent | the slide straightness contained in `u95_um`: `straightness_um` over `over_mm`, X datum at `datum_z_mm` |
| `surface` | object or absent | with `profile --surface-ra UM`: `ra_um`, `contact_minus_optical_um` (add it to the diameter to compare with a micrometer) and its standard uncertainty `u_um`; **not** applied to the samples |
| `u95_excludes` | array | known error sources that `u95_um` does **not** contain (below) |
| `samples` | array | `z`, `r_mean`, `r_min`, `r_max`, `runout` (mm), `n` (frames), `u95_um`, `flags`, `datum` (`centerline` or `two-edge`), `ecc_phase` (rad); with enough angles also the section's form: `form_min`, `form_max` (mm), `u_ecc_um`, `sigma_um`, `theta_gap` (below) |
| `shoulders` | array | `z`, `r_before`, `r_after` (mm) |
| `faces` | array | flat faces: `z`, `r_before`, `r_after` (mm; 0 beyond an end of the part), `u_um` (k = 1, this face alone), `u95_z_um` (k = 2, against Z = 0) (below) |
| `axial` | object | what `u95_z_um` contains: `slice_mm`, `u_per_mm_um`, `z_scale_um` over `z_scale_over_mm`, `part_temp_k`, and in `excludes` what it does not |
| `join` | object or absent | only in a profile made by `intuiscan join` from two scans of a part turned around (below) |
| `extend` | object or absent | only in a profile made by `intuiscan extend` from two places of the scanner (below) |
| `warnings` | array of strings | |

`u95_um` is the expanded (k = 2) uncertainty estimate of `2·r_mean` (diameter) for
that sample. It combines the fit noise and the calibration, and with
`profile --guideway UM/MM` also the straightness of the Z slide.

- **Slide term.** The head reads X against the centerline found at `datum_z_mm` (the re-zero
  pin, else the mean Z of the calibration captures, or `--datum-z`). At a distance d the
  slide has moved the head by at most `t·sin(π·d/L)` (t for d ≥ L/2) if it is bowed as half
  a sine wave of height t = `straightness_um` over L = `over_mm`. That bound is the
  half-width of a rectangular distribution: u(X) = bound/√3 (GUM, JCGM 100:2008, 4.3.7).
  Two-edge samples do not contain it, their centerline cancels.
  On 3000 random slides of the simulation (sums of three sine waves) the k = 2 interval
  covers 94 % of the errors at 10–30 mm, 96 % at 60 mm and all from 100 mm on
  (prediction; 88–92 % up to 60 mm when the datum is at the end of the slide).
- **Drift term.** With `datum_drift_um` the centerline used is the mean of the two band
  readings, so it is wrong by at most half the drift d: u(X) = (d/2)/√3 (rectangular,
  as above). Two-edge samples do not contain it.
- **`u95_excludes`** can list `guideway` (no slide term was asked for: `u95_um` is too small
  away from the datum), `datum-drift` (headstock and head temperature since the datum was
  measured; keep it small with `replay --rezero` before the scan) and `surface` (turned and
  matte surfaces read smaller than a micrometer, docs/sim/report.md §4.4).

**What is measured.** `r_mean` is the radius of the optical silhouette, averaged over a turn.
On feed marks the silhouette lies at the mean line of the roughness profile, not at its
peaks (simulation, docs/sim/report.md §4.4). That is close to an averaging size such as the
least-squares (Gaussian) diameter, and **not** the peak-touching size that a micrometer or
a mating part sees (ISO 14405-1 defines the size characteristics; its modifiers were not
checked against the text, **unverified**). For a turned surface the peaks stand
(3√3/2)·Ra = 2.6·Ra above the mean line, so a micrometer reads about 5.2·Ra larger on the
diameter: 8.3 µm at Ra 1.6, 2.1 µm at Ra 0.4. `--surface-ra` writes that offset into the
file. Matte steel reads about 2.6 µm smaller than polished at Ø20 after a calibration on polished pins,
because it lacks their grazing reflection; calibrate on a matte pin to avoid it. None of
this has been measured yet (test T6).

**Faces** (issue #212). `shoulders` lists every jump between neighbouring samples, at the border
of two bins. `faces` lists the flat faces square to the spindle, placed from the single frames,
and the two ends of the part when the scan went on past them. At an end the shadow gets lighter until the
edge is lost, before the middle of the slice, so the contrast of the last edges is drawn on to one half. A taper gives no face, nor does
a chamfer that makes up most of the step; a small chamfer or corner radius does not move it.
The chamfer at an end of the part belongs to that end and is not listed (issue #223): a step within
1.5 slices of the end that rises inwards no steeper than 2 mm of radius per mm of Z. A real step under about
0.1 mm so close to the end can look the same through the slice and is then left out too.
The radius given for an end comes from the single frames, so it does not depend on `dz` (issues #225, #227).
It is the radius right behind the chamfer, for chamfers up to 2 mm long along Z, steeper than about 10° and no
steeper than 63° (limits **assumed**). An end without one, also a taper or a longer cone, has the radius right at the end.
Both come from a straight line through the edges of two slices, with the run-out taken out when the angles go
around. Where the surface there is not straight (a groove, a pilot or a rounding close by), it is the median of the
edges in half a slice, with their run-out.

The uncertainty has these parts. Each bound is the half-width of a rectangular distribution
(GUM, JCGM 100:2008, 4.3.7):

| Part | Bound | In |
|---|---|---|
| lit slice of `slice_mm` = 0.181 mm along Z | ±¼ of it: the reading changes at a light share between 25 and 75 % (**assumed**) | `u_um` |
| distance g of the two frames around the face; Z counts are finer | ±g/2 | `u_um` |
| Z axis, `profile --z-scale UM/MM`, e.g. `10/300` | ±UM·\|z\|/MM | `u_per_mm_um` |
| part within K kelvin of 20 °C (ISO 1), `profile --part-temp K`; steel, 11.5 µm/(m·K) | ±11.5e-3·\|z\|·K µm | `u_per_mm_um` |

- `u95_z_um` = 2·√(`u_um`² + (`u_per_mm_um`·\|z\|)²): about 0.05 mm near Z = 0.
- **A length** between faces a and b: U = 2·√(`u_um`a² + `u_um`b² + (`u_per_mm_um`·\|z_a − z_b\|)²),
  about 0.074 mm for short lengths. The error of Z = 0 cancels in it.
- `excludes` always lists `beam-tilt`: a beam t mrad out of square moves faces at different
  radii by t µm per mm of that difference. It lists `z-scale` and `temperature` when these
  options were not given, `u95_z_um` is then too small away from Z = 0.
- Files made by `join` and `extend` keep the faces of the first scan only: the uncertainty of the
  offset between the scans is not known.

![found faces against true faces](../figures/sim/faces_tls2.png)

*Simulated scans with an evenly lit slice, an exact Z axis and a square beam, not a measurement.*

**Form of a section.** With angles all around, a sample also has what the mean and the
eccentricity e = `runout`/2 leave over, f(θ) = x(θ) − c − e·cos(θ − φ):

- `form_max − form_min` is the roundness deviation about the least-squares circle
  (ISO 12181-1, clause unverified).
- Every two-point diameter r(θ) + r(θ + π) lies between `2·(r_mean + form_min)` and
  `2·(r_mean + form_max)`. The eccentricity cancels in it, so these bounds are tighter than
  `2·r_min … 2·r_max` (issue #87).
- `u_ecc_um` is the standard uncertainty (k = 1) of e, `sigma_um` that of a single frame's
  edge, `theta_gap` (rad) the largest gap between neighbouring angles. A form with waves
  shorter than a few gaps is not seen.

A sweep at one turn per bin gives about 12 angles per section, enough for the eccentricity but
not for the form. To see the form, stop the carriage for some 150 frames, at a spindle speed that
gives every frame another angle (e.g. 604 rpm at 125 frames/s):

![form of two simulated sections](../figures/profile/section_form.png)

The extremes contain the noise of single frames and the error motion of the lathe's spindle:
the part is measured where it was turned, not on a roundness tester. `intuiscan roundness` takes the
spindle's part out ([roundness-v1](roundness-v1.md)).

**Angles that repeat.** At some spindle speeds every turn shows the same few angles. At
625 rpm and 125 frames/s they are 30° apart, and a 17 mm hexagon can then read Ø18.96 from
each of them, like a round bar, while its corners stand at Ø19.63 (issue #153). So the angles
of all frames within ±1 mm of a sample are put together, and the sample gets the flag *coarse
angles* (64) when they leave a gap wider than 15°. With smaller gaps at least half of a
hexagon's height always shows (closed form, `profile::ANGLE_GAP_RAD`). A warning tells the
widest gap; the cure is another speed, 3 % away is enough.

![how much of a hexagon shows at each spindle speed](../figures/profile/same_angles.png)

*Calculated with `sim/e2e/study_angles.py`, not measured.* Speeds to avoid at 125 frames/s: 375, 417,
441, 469, 500, 535–536, 576–577, 624–626, 681–683, 748–752, 789, 831–836 and 882–883 rpm.
What still can hide without the flag: a flat less than 0.9 % of the radius deep (0.09 mm on
Ø20), and anything shorter than about 2 mm along the part. Files without a spindle angle never carry this flag, they have
*no run-out fit* (32).

**Joined profiles** (`join`, issue #191). Z is that of the first scan. Samples below `seam_z` come
from the second scan, turned (z = `offset_mm` − z₂), the others from the first; nothing is
averaged. So the bins of the two parts can be shifted against each other by a part of `dz`,
and `runout` belongs to the clamping the sample was scanned in. Samples of the second scan have no
`ecc_phase`, `guideway` is absent (each scan had its own datum; `u95_um` contains it).

| Key | Meaning |
|---|---|
| `offset_mm`, `found_by` | z₁ + z₂ of one point, found by `shape` or `length` |
| `seam_z` | where the scans change over |
| `shared` | `from`, `to`: what both scans saw |
| `hidden`, `missing_mm` | stretches no scan saw, where known; their length, also when the end is not known |
| `length_mm` | between the end faces: as given, else from the outermost samples (about 0.2 mm too long at `dz` 0.1) |
| `diameter_difference` | second minus first scan on the diameter: `mean_um`, `max_um` (largest, with sign), `slope_um_per_100mm`, `n`; or null |
| `clamping` | first and second: `runout_jaws_um`, `runout_free_um`, `tilt_um_per_100mm`; null without spindle angles |

**Extended profiles** (`extend`, IntuiLATHE issue #164): one clamping, two places of the scanner.
Z is that of the first scan; samples from `seam_z` on come from the second, moved by `shift_mm`,
their one-edge radii less `centerline_um`. `shared` and `diameter_difference` as above, the
difference after the centerline is taken off. `guideway` is absent.

`flags` mark unreliable regions (shoulder transition 1, an edge of the sample was flagged 2, too few
frames 4, contamination 8, invalid datum 16, no run-out fit 32, coarse angles 64, invalid Z 128). *Invalid Z* is set on every
sample when edges-v1 carries `z_invalid`; `join` refuses such a profile. *Invalid datum* (16) is set on every one-edge sample when
edges-v1 carries `datum_invalid`. Automatic machine corrections must not use samples with
any flag set, and stay disabled during prototype validation.
