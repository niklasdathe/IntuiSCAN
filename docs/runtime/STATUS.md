# Runtime workstream - status

| # | Task | State | Evidence |
|---|------|-------|----------|
| 1 | Resume, find test hang | done | `math::erf(0.0)` looped forever; fixed (`<=`), regression test `erf_at_zero_terminates` |
| 2 | core: dark/flat, edge (thr/fit/tpl, two-edge), calibration, profile, harmonic, formats | done | 25 tests in intuiscan-core, 0.7 s release |
| 3 | acq: LineSource, Rossel protocol (untested on HW), replay, raw-v1 read/write | done | 7 tests |
| 4 | CLI `info`, `replay`, `calibrate`, `profile` | done | crates/intuiscan-cli, 5 e2e tests (22 s release / 60 s debug) |
| 5 | fmt, clippy -D warnings | done | clean (rustc 1.97, rust-version bumped to 1.90) |
| 6 | CI, THIRD_PARTY_NOTICES, README | done | .github/workflows/ci.yml, THIRD_PARTY_NOTICES.md, docs/runtime/README.md |
| 7 | Chuck band and flange as running datum (#143) | done | `reference.rs`, `reference` and `replay --ref`, 3 unit tests, 1 e2e test, `sim/e2e/study_reference.py` |

Hang cause: `erf(x)` summed its series until `term < 1e-17*sum`; at x = 0 both are 0, so
`0 < 0` never held. Every ESF fit with a pixel centre exactly on the edge, and
`norm_cdf(0)`, hit it: five tests spun forever.

Open: see "bugs/gaps" in the final report (no benchmark of per-frame cost; no serial
transport for the Pico stream; edge cases listed there).
