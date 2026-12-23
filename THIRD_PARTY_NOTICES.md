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

## Firmware of the scanner's controller

`firmware/` is our own code and uses these crates (versions as locked in `firmware/Cargo.lock`, some only at build time).
Dual-licensed ones are used under MIT, `stm32f4xx-hal` under the BSD Zero Clause License.

| Licence | Crates |
|---|---|
| (MIT OR Apache-2.0) AND Unicode-3.0 | unicode-ident 1.0.27 |
| 0BSD | stm32f4xx-hal 0.23.0 |
| Apache-2.0 OR MIT | portable-atomic 1.15.0 |
| MIT | synopsys-usb-otg 0.4.0, usb-device 0.3.3, usbd-serial 0.2.2, void 1.0.2 |
| MIT OR Apache-2.0 | bare-metal 0.2.5, bare-metal 1.0.0, bitfield 0.13.2, cortex-m 0.7.10, cortex-m-macros 0.7.8, cortex-m-rt 0.7.7, cortex-m-rt-macros 0.7.7, critical-section 1.2.0, deranged 0.5.9, document-features 0.2.12, embedded-dma 0.2.0, embedded-hal 0.2.7, embedded-hal 1.0.0, embedded-hal-nb 1.0.0, embedded-io 0.6.1, embedded-storage 0.3.2, enumflags2 0.7.12, enumflags2_derive 0.7.12, fugit 0.3.9, fugit-timer 0.1.3, gcd 2.3.0, hash32 0.3.1, heapless 0.9.4, litrs 1.1.0, nb 0.1.3, nb 1.1.0, num-conv 0.2.2, powerfmt 0.2.1, proc-macro2 1.0.107, quote 1.0.47, rand_core 0.6.4, rand_core 0.9.5, rustc_version 0.2.3, semver 0.9.0, semver-parser 0.7.0, stable_deref_trait 1.2.1, stm32f4 0.16.0, syn 2.0.119, syn 3.0.10, time 0.3.55, time-core 0.1.9, vcell 0.1.3, volatile-register 0.2.2 |
| Unlicense OR MIT | byteorder 1.5.1 |

Its tests (`sim/firmware/`, not shipped) run the firmware on the processor emulator Unicorn (GPL-2.0) and read the program file
with pyelftools (public domain); both are fetched from PyPI as separate tools, and no code of either is in this repository.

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
