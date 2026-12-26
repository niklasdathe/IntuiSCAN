# Frozen calibration v1 (`intuiscan-calib-v1`)

Written by `intuiscan calibrate`, read by `replay` and `profile` (`calib::Calibration`).
A calibration never changes after it is written: a new calibration (or a new thermal
term) gets a new `id`. UTF-8 JSON, units in the key names; floats are IEEE-754 doubles.

## Map

For each refinement method `m` (`fit`, `thr`, `tpl`), with N active pixels:

```text
ũ   = (u − u_ref) / u_half                     u_ref = (N − 1)/2, u_half = N/2
x_h = Σ_{k=1..degree} coeffs[k−1] · ũ^k        head coordinate (mm), x_h(u_ref) = 0
X   = x_h − x_c_mm − s · side_bias_mm          s = polarity · orientation (+1 top, −1 bottom edge)
X  −= k · (T_head − temp_ref_head_c)           only when `thermal` is present
```

`X` is the radius in mm from the spindle axis (ISO 841: X radial, positive away from the
axis). Edges with `u` outside `u_range` get edges-v1 flag bit 5. `tpl` falls back to the
`fit` map when absent.

## Top level

| Key | Type | Meaning |
|---|---|---|
| `format` | string | `"intuiscan-calib-v1"` |
| `id` | string | `cal-` + 64-bit FNV-1a hash (hex) of the maps (and thermal term); quoted by profile-v1 `calibration` |
| `created` | string | ISO 8601 UTC time of the calibration |
| `params_version` | string | `params/tls1.yaml` version of the captures |
| `active_count` | integer | N active pixels (3648 for TCD1304) |
| `u_ref`, `u_half` | number | normalisation of u (px), see above |
| `orientation` | ±1 | sign of dX/du |
| `u_range` | [number, number] | calibrated span of u (px): observed span ± 2 % of N |
| `maps` | object | method name → map (below) |
| `template` | object or absent | measured ESF for `tpl`: `step_px`, `d0_px` (sample grid), `esf` (values, a P-spline fit of the calibration ESF samples rescaled to width `sigma_px`), `sigma_px` (median erf σ of the calibration edges), `n_edges` (edges it was built from), and the width table `width_u_px` / `width_px` (erf σ per calibration field position, ascending u; absent when fewer than two positions): at u the template is used as `E(d · sigma_px / w(u))` with `w` interpolated linearly, held constant beyond the ends (issue #42) |
| `noise` | object or absent | photon-transfer model `{read_var, gain}`: var(L) = read_var + gain·L, counts (EMVA 1288 R4.0 eq. 15) |
| `artifacts` | array | copy of the artifacts-v1 entries used (`docs/formats/artifacts-v1.md`) |
| `warnings` | array of strings | problems found while calibrating (e.g. side bias not estimable) |
| `source` | string or absent | origin of the calibration captures: `sim` when any of them was simulated, `sensor` when all are real; absent when unknown or in files before issue #84 |
| `signal_counts` | number or absent | open-beam signal of the calibration captures (counts, dark subtracted, median over the line and the captures); `replay` warns when the light later differs by more than 15 %; absent in files before issue #152 |
| `thermal` | object or absent | head temperature term (below); absent in files before issue #7 |

## `maps.<method>`

| Key | Type | Meaning |
|---|---|---|
| `degree` | integer | polynomial degree d ≤ 9, chosen by leave-one-capture-out CV |
| `coeffs` | array (d) | a₁..a_d (mm) |
| `x_c_mm` | number | centerline X_c in head coordinates (mm) |
| `side_bias_mm` | number | edge-side bias b (mm); 0 when not estimable |
| `side_bias_estimated` | bool | b fitted (both edge sides observed) or fixed at 0 |
| `cov` | array | covariance of (a₁..a_d, X_c[, b]) in mm², row-major |
| `fit_rms_um`, `cv_rms_um` | number | residual and cross-validation RMS (µm) |
| `chi2_red` | number | reduced χ² of the weighted fit |
| `degree_scan` | array | `{degree, cv_rms_um, fit_rms_um}` for each degree tried |
| `observations` | array | the averaged observations: `capture`, `artifact`, `edge` (`top`/`bottom`), `u_px`, `u_se_px`, `x_mm` (certified X), `u_x_um`, `n_frames`, `ecc_px` (first-harmonic amplitude, `null` without encoder), `temp_head_c`, `temp_lens_c`, `z_mm` (mean Z of the capture, where the centerline was measured; absent in files before issue #83), `resid_um` |

The X uncertainty of the map at u is `sqrt(gᵀ·cov·g)` with g = (ũ¹..ũᵈ, −1[, −s]).

### `field` (optional, issue #103)

Written by `calibrate --sweep`. The map is then a straight line (`degree` 1) plus a uniform
cubic B-spline, `x_h(u) = a₁ũ + Σ c_j B_j(u)`, linear beyond its ends. `cov` and
`degree_scan` are empty and `cv_rms_um` is −1: the uncertainty comes from `u_mm`.

| Key | Type | Meaning |
|---|---|---|
| `u0_px`, `step_px` | number | first knot and knot spacing (about 1 mm on the object) |
| `c_mm` | array | spline coefficients (mm), three more than knot intervals |
| `u_mm` | array | standard uncertainty of X at each knot (mm); includes the certificates and the centerline |
| `smoothness_mm` | number | prior σ of the third differences of `c_mm`, chosen by the data (mm) |
| `blind_pitch_mm` | array of [from, to] | pitches of a map error that this set of pins cannot see (mm); **not** contained in `u_mm`, also a warning |
| `n_frames` | integer | two-edge frames used |
| `sweeps` | array | names of the swept captures |

## `thermal`

Written by `calibrate --thermal A,B[,...]` from captures of one datum pin with both edges
in view at two or more head temperatures (span ≥ 1 K).

| Key | Type | Meaning |
|---|---|---|
| `temp_ref_head_c` | number | mean head temperature of the map's observations (°C) |
| `captures` | array | names of the thermal-step captures |
| `coeffs.<method>.k_mm_per_k` | number | dX/dT_head of the two-edge mid-point (mm/K), least-squares slope |
| `coeffs.<method>.u_k_mm_per_k` | number or absent | standard uncertainty of k (three or more captures) |
| `coeffs.<method>.temps_c`, `mids_mm` | arrays | per capture: mean head temperature and mean mid-point X |

The `replay --rezero` offset is not stored: it is measured at replay time and printed.
