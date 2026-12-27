# End-to-end simulation — status (workstream log)

Updated after each major step so an interruption loses nothing.  Scratch: /tmp/e2e.
Report: docs/sim/report.md.  Regenerate: `python3 -m sim.e2e.run_all --quick`.

| # | Task | State | Evidence |
|---|------|-------|----------|
| 1 | Physical optics of the edge + validations + convergence | done (params 0.2.0, σ = 3.56) | out/imaging.json, imaging_*.png |
| 2 | L1 ripple Fourier-filter study | done (L1_y = 149.1 mm) | out/l1.json, l1_*.png |
| 3 | Sensor + photon budget | done (quick, 40 frames per point) | out/sensor.json, sensor_precision.png |
| 4 | Scenes -> raw-v1 | done | scenes.py, campaign.py, examples/build1 |
| 5 | Rust estimator | done: `intuiscan` CLI replay/calibrate/profile used for every reported number | pipeline.py |
| 6 | Calibration frozen / unseen tests | done (build 1) | out/calib_b1.json, calib_frozen_b1.png |
| 7 | Monte Carlo | done at quick level (5 builds); `--full` = 30 builds not run | out/mc.json, mc.png |
| 8 | Datum | done | out/datum.json, datum.png |
| 9 | Speed + Z profiles | done | out/profile.json, profiles.png, speed.png |
| 10 | report + run_all | done | docs/sim/report.md, run_all.py |

| 11 | Whole campaign on TLS-2e (#147), 30 builds, PRNU 3 %, parameters 1.1.0 | done | report head and §9.1, out/*_tls2.json, *_tls2.png |
| 12 | Transfer loss, lag, odd/even of the sensor (#141) | done | report §5.1, out/transfer.json, sensor_transfer.png |
| 13 | Chuck band and flange through the runtime (#143) | done | report §8.1, out/reference_tls2.json, reference_band_tls2.png |
| 14 | L1 ripple and stray light with the 3.10 × 1.60 mm slit, parameters 1.2.0 (#16) | done | report §4.6 and §6.1, out/l1_tls2.json, out/stray.json |
| 15 | Whole campaign with the double-convex first lens, 30 builds, parameters 1.2.0 (#169) | done, with `study_sweep`, `study_field_end` and `study_tpl` (#206) | report head and §9.1, out/*_tls2.json, lens_change_tls2.png |
| 16 | Against a published test of a laser micrometer, Ø4 shaft (#211) | done, 3 builds | report §10.6, out/micrometer_tls2.json, micrometer_tls2.png |

Next (not done): `run_all --full` for the finer phase sweep.
