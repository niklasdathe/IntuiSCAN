# IntuiSCAN — working rules

IntuiSCAN is the optical profile scanner of the Intui lathe toolchain (IntuiCAM, IntuiGUI,
linuxcnc-lathe-sim, IntuiDATHE): optics, simulation, Rust runtime, CAD and build docs.

## Rule 1: every test is anchored to an outside authority

Test against a standard, a closed-form result, a known working implementation, or
trusted published data (manufacturer datasheets and handbooks with edition/page).
- Each test names its reference in a comment (`# Reference: ...` / `// Reference: ...`).
- Expected values come from the reference, not from running the code.
- Where no outside reference exists, say so and keep it a regression test.

## Rule 2: follow official standards wherever possible

ISO 841 axes, ISO 10110 optics drawings, ISO 21920 / ISO 3274 roughness, ISO 286 and
DIN 2269 gauge pins, ISO 6983 G-code. Cite standard and clause; mark values
**unverified** where the text could not be checked.

## Honesty in results

Every performance number is labelled prediction, measurement or assumption. Simulated
results are never presented as measured. Shortfalls against the targets are stated.

## Working agreements

- One parameter set: `params/tls2.yaml` (TLS-2e, adopted 2026-12-21) drives optics, simulation,
  runtime and CAD. `params/tls1.yaml` is the TLS-1 record.
- Pure Rust for the runtime (acquisition, edge estimator, calibration); Python is used
  for simulation and analysis only.
- No GPL code copied; licensed standards are for checking values only (never commit
  their text or tables); third-party models and photos stay out of the repository.
- Workflow: a GitHub issue and a linked PR per change, merged when CI is green; every
  issue and PR carries a render, plot or screenshot; every bug or gap found gets an
  issue. No Claude session or project-thread links on any GitHub item.
- Commits authored as the repository owner, with no assistant names or trailers.
- Never force-push or rewrite pushed history without the owner's go-ahead.
