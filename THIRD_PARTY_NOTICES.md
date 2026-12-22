# Third-party notices (runtime workstream)

The Rust runtime depends only on the permissively licensed crates below (versions as
locked in `Cargo.lock`). Nothing is copied into the repository; they are fetched from
crates.io at build time. Licences were read from each crate's `Cargo.toml` `license`
field. Where a crate is dual-licensed ("MIT OR Apache-2.0") IntuiSCAN uses it under MIT.

| Crate | Version | Licence | Used by | Purpose |
|-------|---------|---------|---------|---------|
| serde | 1.0.230 | MIT OR Apache-2.0 | core | derive (de)serialisation of calib/profile/meta JSON |
| serde_core | 1.0.230 | MIT OR Apache-2.0 | (serde) | serde internals |
| serde_derive | 1.0.230 | MIT OR Apache-2.0 | core (build) | derive macro |
| serde_json | 1.0.157 | MIT OR Apache-2.0 | core, acq, cli | JSON |
| itoa | 1.0.19 | MIT OR Apache-2.0 | (serde_json) | integer formatting |
| memchr | 2.8.4 | Unlicense OR MIT | (serde_json) | byte search |
| zmij | 1.0.23 | MIT | (serde_json) | float formatting |
| proc-macro2 | 1.0.107 | MIT OR Apache-2.0 | (serde_derive, build) | proc-macro support |
| quote | 1.0.47 | MIT OR Apache-2.0 | (serde_derive, build) | proc-macro support |
| syn | 3.0.10 | MIT OR Apache-2.0 | (serde_derive, build) | proc-macro support |
| unicode-ident | 1.0.27 | (MIT OR Apache-2.0) AND Unicode-3.0 | (syn, build) | identifier tables |
| libc | 0.2.192 | MIT OR Apache-2.0 | acq (unix only) | raw serial-port termios |

Dev/test-only: none beyond the above (tests use `std` and the workspace crates).

Algorithms (no code taken): Abramowitz & Stegun (1964) for erf; Levenberg–Marquardt and
Cholesky least squares are written from the textbook definitions in
`crates/intuiscan-core/src/math.rs`; SplitMix64 (Steele, Lea & Flood 2014) for the test
PRNG; Hinnant's civil-from-days (public domain) for the timestamp. The Rossel TCD1304
protocol is implemented from its public description only (no firmware code copied).

## CAD generator (not shipped)

The CAD scripts in `cad/gen/` run on the developer's machine only; nothing from them ships with
the runtime. `cad/gen/dfm.py` uses Shapely (BSD-3-Clause, fetched from PyPI with
`pip install shapely`) for 2-D outline offsets; it is imported only when a tray or cover is built.

## Stiffness study (not shipped)

`sim/mech/fe.py` (own voxel finite-element solver, numpy and scipy) uses PyAMG (MIT, fetched
from PyPI with `pip install pyamg`) as an optional preconditioner when it is installed; without
it the solver falls back to a Jacobi preconditioner. `cad/gen/stiffness.py` uses Shapely as above.

## Sensor board tools (not shipped)

`electronics/sensor_board/build.sh` runs KiCad 10 (GPL-3.0) and freerouting (GPL-3.0) as separate
programs; no code of either is in this repository. The schematic and board files embed symbols and
footprints of the KiCad libraries (CC-BY-SA 4.0 with the KiCad exception, which leaves designs that
use them free of the share-alike terms: https://www.kicad.org/libraries/license/). The TCD1304DG
symbol and footprint and the 3-D models in the repository are our own.
