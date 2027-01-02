# sim/optics — IntuiSCAN optics models (prediction tools, not measurements)

Python 3.11+, `numpy scipy matplotlib pyyaml pytest`. Run from the repository root:

```
python3 -m pytest sim/optics -q             # tests (each names its outside reference)
python3 -m sim.optics.run_all [--quick]     # all studies -> docs/figures/optics, sim/optics/out
python3 -m sim.optics.mc_builds --n 200     # Monte Carlo builds + simulated calibration only
```

Design report: `docs/optics/design.md`. Progress: `docs/optics/STATUS.md`.

## Interface for the end-to-end simulation (`sim/optics/receiver.py`)

```python
from sim.optics.receiver import build_system, load_params, sample_perturbation
params = load_params()                        # params/tls1.yaml as a dict
S  = build_system(params)                     # nominal build (v0.2 bi-telecentric), real ray trace
S  = build_system(params, seed=17)            # Monte Carlo build 17, tolerance set "cheap_k9"
S  = build_system(params, seed=17, tolerances="edmund")      # or a dict like TOLERANCE_SETS[...]
S  = build_system(params, perturbation={"L1": {"dx": 0.1, "wedge_x": 1e-3}, "stop": {"dy": 0.5}})
S  = build_system(params, model="paraxial")   # thin-lens ABCD model, same API (no aberrations)
S  = build_system(params, option="objtelecentric")  # or "nontelecentric" (trace model only)
out = S.map(x_obj_mm, y_obj_mm, z_obj_mm=0.0) # vectorised, broadcasts its inputs
out = S.map(x, y, transmission=False)         # ~2x faster, skips centroid/vignetting grid
pp  = S.pupil_phase(x_obj_mm, y_obj_mm, n=64)
S2  = S.perturb_thermal(dT_uniform=2.0, dT_gradient=0.1)   # returns a new System
```

The same seed always gives the same build (`sample_perturbation(seed, tolerances)` uses
`numpy.random.default_rng(seed)`).

Object coordinates follow `docs/spec/baseline.md`: `x_obj_mm` = X (radius from the
spindle axis), `y_obj_mm` = depth along the optical path (object plane 0, + towards
the receiver), `z_obj_mm` = along the spindle relative to the head's slice.
The v0.2 optical axis is at X = 23.5 mm; the field on the 3648 active pixels is
X ≈ −4.4 … 51.4 mm (nominal; it scales with the EFL of the lenses actually built).

### `map()` outputs (arrays, shape of the broadcast inputs)

| key | unit | meaning |
|---|---|---|
| `u_mm` | mm | chief-ray position on the sensor along the pixel row, from the centre of the active array; oriented so `u` grows with `X` |
| `u_px` | px | `u_mm/pitch(T) + (N-1)/2`; 0 = centre of the first active pixel (edges-v1); pitch includes the silicon expansion 2.6 ppm/K |
| `u_centroid_mm` | mm | centroid of a 7×7 ray bundle over the stop (differs from `u_mm` by coma); = `u_mm` if `transmission=False` |
| `chief_angle_rad` | rad | object-space chief-ray slope `dX/dY` (telecentricity error) |
| `chief_angle_z_rad` | rad | same in the Z–Y plane |
| `image_chief_angle_rad` | rad | image-space chief-ray slope at the sensor (`du/dY`) |
| `defocus_waves` | waves | tangential W020 at the stop edge (λ = params wavelength) for the actual sensor plane |
| `defocus_sag_waves` | waves | sagittal W020 (trace model) |
| `astig_waves` | waves | tangential minus sagittal (0 in paraxial) |
| `defocus_obj_mm` | mm | object-space distance from the plane conjugate to the sensor (tangential) |
| `transmission` | 1 | fraction of the stop that is not vignetted by any other aperture |
| `magnification` | 1 | local `du/dX` with the sign of the physical (inverted) image: ≈ −0.50 |
| `valid` | bool | lands on the active pixels and transmission > 0.5 |

### `pupil_phase(x, y, n=64)`

Returns `dict(px, pz, W_waves, amplitude, stop_half_mm, NA_x)`. `px, pz` are normalised
stop coordinates in [−1, 1] (n×n grid, cell centres) over the rectangular stop (0.90 mm
square); `W_waves[k]` is the wavefront error of object point k referenced to its
chief-ray point on the actual sensor plane (defocus, aberrations, L1/L2 form error and
ripple). `amplitude` is 1 inside / 0 outside (vignetted rays).

### Perturbation keys (`perturbation=` dict, all optional)

| element | keys (units) |
|---|---|
| `L1`, `L2` | `dx`, `dz`, `dy` (mm, element decentre/despace), `tilt_x`, `tilt_z` (rad), `f_rel` (relative EFL error), `dn` (index), `dt` (CT, mm), `wedge_x`, `wedge_z` (rad, tilt of the flat surface = centration error), `wedge2_x/_z` (L2 second element), `form` (dict of Zernike sag terms in mm: `astig0 astig45 coma_x coma_y trefoil_x trefoil_y sph`), `ripple` (`(amplitude_mm, period_mm, angle_rad, phase)` on the first surface) |
| `stop` | `dx`, `dz`, `dy` (mm; `dy` = error of the alignment to the actual L1 focus), `width_um` |
| `sensor` | `dx`, `dy` (mm, `dy` = focus error), `tilt_x`, `tilt_y`, `rot` (rad) |
| `window` | `tilt_x`, `tilt_z` (rad) |

Build-time compensators (design.md sec. 7): the stop is placed at the actual back focus
of the L1 that was bought, L2 at its actual front focal distance, the sensor at best
focus; set `cfg["align"]` (see `designs.DESIGN`) to switch the first two off.

### Thermal (`perturb_thermal`)

`dT_uniform` heats everything; `dT_gradient` adds a linear gradient along the arm
(L1 at +0, L2 and sensor at +gradient). Lens radii scale with the glass CTE and the index
with dn/dT (materials.py); spacings expand with the rail material; every element centre
rises along +X with the holder material (`mount_ref_mm` = 40 mm, PETG by default); the
sensor is NOT refocused (it stays at its 20 °C position, moved only by the structure).

### Monte Carlo builds

`sim/optics/out/builds_seedXXXX.json` (seeds 0–19, set `cheap_k9`): `perturbation`
(the dict above), `grid` (`X_mm` in 0.5 mm steps over the build's own field, `Y_mm` =
−2…2, `u_mm[iX][iY]`, `chief_angle_rad`, `defocus_waves`, `defocus_obj_mm`), `uncal`
(distortion, telecentricity, dm/m per mm, W), `cal` (Legendre coefficients of the
simulated calibration `X = g(u)` with `u/umax` as argument), `field_mm`, `test`
(residuals on unseen points). Re-create any build with `build_system(params, seed=s)`.
`sim/optics/out/mc_summary.json`: percentiles over 200 builds per set and the
one-at-a-time sensitivity table.

## Modules

- `materials.py` — Sellmeier/dispersion, dn/dT, CTE with sources.
- `raytrace.py` — sequential real ray tracer (conic surfaces, mirrors, decenter/tilt, apertures, OPL, Fresnel facets).
- `designs.py` — the receiver options built from `params/tls1.yaml` (+ `DESIGN` defaults, `NOMINAL_CACHE`).
- `transmitter.py` — LED + stencil source + collimator (reverse-traced) and the bare-shadow receiver.
- `receiver.py` — the interface above, tolerance sets, paraxial back end.
- `mc_builds.py` — tolerance Monte Carlo + simulated calibration.
- `studies/` — options, transmitter, NA, thermal, cast-L1 ripple, self-setting bench (`bench_align`) (figures and tables of design.md).
