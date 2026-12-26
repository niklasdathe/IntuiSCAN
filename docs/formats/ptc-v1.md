# Photon transfer v1 (`intuiscan-ptc-v1`)

Written by `intuiscan ptc <flat-dir>... --dark DIR[,DIR...] --out ptc.json`: conversion
gain, read noise and full well of the sensor, from flat captures at several exposures
(bench test T2, `docs/bench/procedure.md` §4, issue #13). The TCD1304 datasheet gives none
of the three.

Method: photon transfer of EMVA 1288 Release 4.0 Linear (2.4, 2.5 and 6.6). The
temporal variance grows with the signal as `σ²_y − σ²_dark = K (μ_y − μ_dark)`; `K` is
fitted up to 70 % of saturation. The variance peaks where the pixels are full.

Two things differ from the standard: it finds saturation where 0.1 to 0.2 % of the pixels reach the end of the
converter's range (6.6), but our pixels fill up before the converter does, so the variance peak is used. And its
linearity check goes up to 95 % of saturation (6.9), ours to 70 %.

| Key | Meaning |
|---|---|
| `format` | `"intuiscan-ptc-v1"` |
| `source` | `sim` or `sensor`, as in raw-v1; `sim` as soon as one capture is simulated |
| `gain_dn_per_e`, `u_gain_dn_per_e` | system gain K, ADC counts per electron, and its standard uncertainty from the scatter of the fit |
| `read_noise_e` | dark temporal noise without the 1/12 DN² of quantisation, electrons |
| `saturation_dn` | signal at the variance peak, counts |
| `full_well_e`, `u_full_well_e` | `saturation_dn / K`, electrons. The uncertainty covers K only, not the spacing of the exposures near saturation |
| `saturated` | `false`: the series never passed the variance peak, and `full_well_e` is only a **lower bound** |
| `plateau_e` | signal with every pixel full, electrons: the full well of the mean pixel. `full_well_e` lies up to 10 % lower, because with uneven light the first pixels fill before the mean one. Absent when the series does not go far enough past saturation |
| `linearity_error_pct` | largest deviation from a straight line in exposure between 5 % and 70 % of saturation, % of the fitted value; absent with fewer than 3 levels |
| `levels` | list, one entry per flat, by rising signal: `exposure_us`, `frames`, `signal_dn` (dark subtracted), `variance_dn2` (dark subtracted), `variance_total_dn2`, `in_fit` |
| `warnings` | what limits the result |

Dark signal and dark noise are interpolated in exposure between the dark captures.

The full well is an output of the chain at the ADC: if the ADC or the amplifier clips
before the pixel does, `full_well_e` is that smaller usable capacity.
