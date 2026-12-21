# TLS-mini optics + simulation — status (workstream log, issue #18)

Updated after each step so a cut-off loses nothing.

| # | Step | State | Evidence |
|---|------|-------|----------|
| 0 | Read TLS-1 code/docs, plan | done | — |
| 1 | Params selector (INTUISCAN_PARAMS env in sim/optics/receiver.load_params and sim/e2e/params), params/tlsmini.yaml | done | designs.py: L2_kind/R/placement=symmetric/sensor_shift/window keys (TLS-1 unchanged, tests pass) |
| 2 | Lens choice EFL 60/75/80/100 PCX+DCX | done: N-BK7/K9 DCX D40 f80 (Edmund #33-419 Rx), NA 0.004, sensor at mirror position | sim/optics/out/mini_lens_study.json, mini_trace.json, figures mini_lens_choice/mini_raypaths/mini_field.png |
| 3 | Ray trace, thermal, tolerance MC + ball calibration | done (100 builds x 3 cases) | sim/optics/studies/mini.py, sim/optics/mc_mini.py, out/mini_trace.json, out/mini_mc_summary.json, mini_field.png, mini_mc_mapping.png |
| 4 | e2e campaign --quick with tlsmini | re-running calib/profile/mc/sensor/datum after the inverse-map fix (optics_model grid; first mc run failed on build 5: u(X) folds back beyond the lens CA). imaging done. Logs /tmp/mini/r_*.log | sim/e2e/out/mini/ |
| 5 | docs/optics/mini.md, docs/sim/mini-report.md | todo | |

Commands:
```
INTUISCAN_PARAMS=params/tlsmini.yaml python3 -m sim.optics.studies.mini all
INTUISCAN_PARAMS=params/tlsmini.yaml python3 -m sim.optics.mc_mini --n 100
INTUISCAN_PARAMS=params/tlsmini.yaml python3 -m sim.e2e.run_all --quick --only study_imaging study_sensor study_calib study_profile study_mc study_datum
```
e2e outputs for a non-TLS-1 parameter set go to sim/e2e/out/<tag>/ and docs/figures/sim/<tag>_*.png (tag "mini").
