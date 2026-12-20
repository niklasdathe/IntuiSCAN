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

Next (not done): `run_all --full` (30 builds; Mie at D 10-100 mm; finer phase sweep);
re-run after the runtime fixes listed in report §12 (contamination flag, field-end
rejection, thermal compensation) with PRNU 3 %.
