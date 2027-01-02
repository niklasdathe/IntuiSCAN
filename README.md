# IntuiSCAN

Low-cost optical profile scanner for the Intui lathe toolchain: a telecentric line-CCD head
on the Z carriage that measures one radial edge of a turned part between cuts, independently
of the X cross-slide.

**Status (2026-12-20): designed and simulated only. Nothing has been built or measured.**
Every performance number in this repository is a simulation prediction unless it says
otherwise.

![TLS-2e head in cutaway, transmitter side: source slit, fold mirror, collimator, light curtain](docs/figures/cad/tls2v2_cutaway.png)

![TLS-2e head in cutaway, receiver side: L1, fold mirror, stop, L2, line sensor](docs/figures/cad/tls2v2_cutaway_rx.png)

Cutaway of the TLS-2e head (v2.3 CAD, `python3 cad/gen/cutaway.py`), two views so every section of the beam is seen. In each view the half of the trays and covers facing the camera is removed, and the mirror backers and the slit and stop foils are see-through. The light is drawn from real rays traced through every window and lens surface (Snell's law, `sim/optics/raytrace.py`). Light from the source slit spreads out, turns at the fold mirror and leaves the collimator as a parallel light curtain. A Ø50 part blocks it below its top edge. L1 focuses the remaining light through the 0.6 mm stop, and L2 re-images it as a parallel band whose edge, at X 22.78 mm, is the image of the part's edge (paraxial value 22.76). The rays leave out diffraction; the inset shows what it makes of the edge on the sensor (simulated), which is what the edge fit reads. A design render, not a photo; the sheet is ±0.4 mm thick, the slice the lens study uses.

## Share of the product vision

The [product vision](https://github.com/niklasdathe/IntuiDATHE/blob/main/docs/vision.md) makes measuring part of cutting: measure while there is still material,
correct, measure again. IntuiSCAN is what allows that, because it reads a diameter without the X
slide that cut it.

![What the scanner sees, and what needs a probe](https://raw.githubusercontent.com/niklasdathe/IntuiDATHE/main/docs/images/vision/reach.png)

*Concept drawing. The probe is a proposal.*

1. **Build it and find out how good it is** (phase 1): [#135](https://github.com/niklasdathe/IntuiSCAN/issues/135), [#177](https://github.com/niklasdathe/IntuiSCAN/issues/177), [#209](https://github.com/niklasdathe/IntuiSCAN/issues/209), [#16](https://github.com/niklasdathe/IntuiSCAN/issues/16), [#13](https://github.com/niklasdathe/IntuiSCAN/issues/13). Everything else rests on this.
2. **A reference part** that checks scanner and lathe, bores included (phase 3, [#239](https://github.com/niklasdathe/IntuiSCAN/issues/239)).
3. **One result per size** from scanner, probe and hand readings, with the errors they share (phase 3, [#240](https://github.com/niklasdathe/IntuiSCAN/issues/240)).

It sees the outside only. Bores, depths and the front face need a probe ([IntuiLATHE #303](https://github.com/niklasdathe/IntuiLATHE/issues/303)). Until then
they are typed in or stay *not measured*. Automatic corrections stay off until the scanner is proven.

## Build design: TLS-2e (adopted 2026-12-21)

The owner adopted TLS-2 as the scanner to build, in the 274 mm layout "2e" of
`docs/optics/short-path.md`. Its numbers are in **`params/tls2.yaml` (v1.2.0), the one
parameter set from now on**; `params/tls1.yaml` stays as the TLS-1 record and the TLS-1
studies load it explicitly.

| | TLS-2e (predictions, ray-trace model) |
|---|---|
| L1 | glass biconvex Ø75 f200 (same lens as the collimator) + K9 PCX Ø75 f150, 14 mm gap (EFL 89.8) |
| L2 | 2 × K9 PCX Ø40 f80, facing, 17 mm gap (EFL 44.5) |
| Collimator | 2 × glass biconvex Ø75 f200 (EFL 101.8), source slit 3.10 × 1.60 mm |
| Magnification / distortion | −0.496 / 1.34 % (static, calibrated) |
| Object → sensor (unfolded) | 274 mm |
| Field | X −6.25 … 53.25 mm (required −4 … 51: 97 % of 240 cheap-K9 builds with nominal spacers) |
| Calibrated D error, set B | p50 / p95 0.84 / 1.35 µm (`docs/optics/cheap-lenses.md`, option 2) |
| Running datum | reference band on the chuck rim at Z −20, read before and after every scan, after ~1 h warm-up (`docs/optics/reference-ring.md`) |
| Cost | parts at 100 pieces without VAT €312 (`docs/bom/v3-cost.md`, €168 assumed); single build bench €455, lathe €561 with VAT (the price of the f150 lens is an estimate) |

## Previous design: TLS-1 (record)

![Bench prototype P1 with the optical path](docs/figures/cad/p1_iso.png)

```
LED (527 nm) → ground glass → stencil source 3.2 × 2.7 mm → collimator Ø75 f150 → | part, Y = 0 | →
window → L1 Ø75 f150 → stencil stop 0.9 mm (NA 0.003) → L2 (2 × Ø50 f150) → 90 µm slot → TCD1304
```

- **Bi-telecentric 4f receiver**, magnification −0.50, object at L1's front focal plane.
  Field X = −4.4 … 51.4 mm (radius), 16 µm per pixel on the object. Parts up to about Ø5–8 mm
  show both edges and give the centerline directly; larger parts are measured on one edge.
- **Glass lenses** (N-BK7 or cheap K9 singlets). Acrylic or epoxy lenses move focal length by
  about +293 ppm/K, which is 36 µm of diameter per kelvin in this layout, and their surface
  ripple in the 0.5–5 mm band biases edges by 15–33 µm. So cast, printed and Fresnel receiver
  lenses are rejected (`docs/optics/design.md` §9, `docs/sim/report.md` §6.1).
- Stencil apertures for source, stop and field mask on one 100 × 100 mm JLCPCB foil
  (`stencil/out/`).
- TCD1304DG on our own sensor board, read by one STM32F401 that also latches spindle angle and Z at
  the exposure midpoint (`docs/electronics/carrier-board.md`); its firmware runs on a simulated controller so far
  (`docs/electronics/firmware.md`).
- Rust runtime: edge fit, calibration, profile output for IntuiCAM (`crates/`, `docs/runtime/`).

![Bi-telecentric ray paths](docs/figures/optics/raypaths_bitelecentric.png)

## Options compared (same field, clearance and wavelength)

| Option | X error per mm of part depth | Distortion | Verdict |
|---|---|---|---|
| 1. Bare shadow (LED, slit, collimator, bare sensor) | 2.0 µm | 1.5 % | needs a 52 mm sensor (TCD1703C); edge fringes; control only |
| 2. Non-telecentric camera receiver | 187 µm | ≈ 0 | depth error far too large for a one-edge head |
| 3a. Object-side telecentric | 2.4 µm | 6.2 % | 19 ppm/K thermal scale drift |
| **3b. Bi-telecentric (chosen)** | **2.4 µm** | 4.4 % (calibrated) | 2.6 ppm/K |

## Predicted performance against the targets

| Target | Prediction | Status |
|---|---|---|
| Absolute diameter error ≤ 3 µm | TLS-2e, 30 simulated builds: 0.15 µm rms, p95 0.30 µm **with** a measured head temperature coefficient (ideal temperature sensor); 49 % pass (rms 4.0 µm) over 1 h **without** it. With the chuck band read before every scan on a warm machine: 1.35 µm p95 from the centerline | pass with the chuck band (in the runtime since issue #143) or thermal compensation, not without |
| Static repeatability ≤ 0.5 µm, single frame | TLS-2e: one edge Ø20 0.39 µm median, 0.53 max (27 of 30 builds); two edges 0.27 µm | marginal; depends on the TCD1304 full well, which is not published |
| Averaged repeatability | TLS-2e, `tpl`, median build: 0.16 µm over 5 frames (40 ms), 0.06 µm over 25 frames (0.2 s) | pass |
| Range 0.1–100 mm | 0.5–80 mm ≤ 0.43 µm; 0.1 mm wire +0.7 µm; TLS-2e: Ø90–98 ≤ 0.8 µm on 3 builds, Ø100 master inside the field on 30 of 30 builds (TLS-1: 25 of 30; build 1, which loses it, reads Ø90–98 11–35 µm off) | pass with TLS-2e |
| Unknown stock in one Z traverse | stepped shaft, 0.3 mm groove, taper: 0.5–1.3 µm rms, shoulders flagged; groove ≥ 0.26 mm | pass if the centerline is mapped along Z |
| Surface finish | against a micrometer: matte −2.9 µm, turned Ra 0.8 −4.6 µm, Ra 1.6 −8.7 µm (the scanner reads the mean line, not the peaks) | systematic offsets beyond 3 µm; `--surface-ra` reports them |
| Speed | 600 r/min, 1 mm/s, 0.2 mm Z bins; at least ¾ turn per bin | speed costs Z resolution, not accuracy |

The dominant error is the **one-edge datum** `D = 2·(X_edge − X_c)`: head temperature moves
the centerline by about −3.2 µm/K. Details in `docs/sim/report.md` §8–9.

## TLS-2 design study (2026-12-21, led to TLS-2e)

Same principle, same sensor, still the full Ø100 chuck in the field. L1 becomes a pair of
Ø75 f200 lenses (EFL 103) and L2 a pair of Ø40 f80 lenses with a 30 mm gap: object to
sensor 303 mm instead of 444 mm, distortion 1.1 % instead of 4.3 %, field −6.75 … 53.75 mm
(covers Ø100 in all 60 simulated cheap-lens builds, TLS-1 60 %). One printed body, cheap
glass collimator, one certified pin and one gauge block (calibration p95 1.2 µm), and the
chuck itself as a running datum (datum drift p95 1.3 µm over 2 h after warm-up, against
4.2 µm for a datum pin every 15 min; not met from a cold start). **Bench build €472, lathe build €553** (€185 and €250
of them uncertain). Details: `docs/optics/compact.md`, BOM `docs/bom/tls2_bom.csv`; strip lenses and fold-mirror adjustment: `docs/optics/strip-lenses.md`; reference ring on the spindle: `docs/optics/reference-ring.md`.

![TLS-1 and TLS-2 folded heads, top view](docs/figures/optics/compact_package_top.png)

## Cost (delivered to Germany, incl. VAT, checked 2026-12-20; not ordered)

| Build | Total | of which uncertain |
|---|---|---|
| Initial optical experiment (bare-sensor control) | €474 | €148 |
| Functional bench prototype (incl. €430 of certified gauge pins) | €1,085 | €220 |
| Integrated lathe prototype | €1,354 | €400 |

The lenses are priced at Edmund (≈ €100 per Ø75 lens). If cheap K9 lenses from AliExpress turn
out to be good enough, the bench build drops by roughly €250. The simulation says they are
good enough for the mapping, but their mid-spatial surface ripple is unmeasured. The TCD1304DG
is out of stock at DigiKey until 29 Dec 2026. Full BOM: `docs/bom/bom.md`.

## The cheapest experiment that could disprove the key assumption

The design depends on the TCD1304 giving ≤ 0.5 µm single-frame edge noise at 16 µm per object
pixel. That depends on the sensor's full well, which is not published (estimate 54 k–210 k e⁻).
**For about €120** (TCD1304 on the sensor board, STM32F401 module on the carrier board, SST-10-G LED, a razor blade), put a blade edge
1 mm above the bare sensor under the LED, then:

1. take a photon-transfer series (procedure §4);
2. take 1000 stationary frames and compute the edge σ in sensor pixels.

Then:

- If the full well is below about 100 k e⁻, the single-frame target fails at this magnification.
- If the blade σ is above about 0.016 px (0.25 µm at the sensor, which is 0.5 µm on the
  object at m = 0.5), the build needs averaging or a different sensor.

This uses no receiver optics, so it costs nothing that a failed result would waste.

## Repository

| Path | Content |
|---|---|
| `params/tls2.yaml` | the one parameter set (v1.2.0, TLS-2e) for optics, simulation, runtime and CAD |
| `params/tls1.yaml` | the TLS-1 record (v0.2.0), loaded by the TLS-1 studies |
| `docs/spec/baseline.md` | task, coordinates, datum problem, interfaces |
| `docs/optics/design.md` | ray tracing, options, prescription (ISO 10110 style), thermal, tolerances |
| `docs/sim/report.md` | end-to-end simulation, validations, Monte Carlo, datum, speed, target table |
| `docs/bom/`, `stencil/` | BOM, stencil supplier limits and Gerber files |
| `docs/electronics/design.md` | overview: readout, light, encoders, temperature, wiring, data rate |
| `docs/electronics/sensor-board.md` | 26 × 50 mm TCD1304 board for the 80 × 80 receiver (KiCad files in `electronics/sensor_board/`) |
| `docs/electronics/lathe-board.md` | 70 × 44 mm board in the lathe's cabinet: spindle, Z and 5 V for the scanner (KiCad files in `electronics/lathe_board/`) |
| `docs/references/industrial.md` | HAIMER, Opticline, optoCONTROL 2700, LS-9000 from primary sources |
| `cad/`, `docs/cad/` | SolidCraft sources, STEP, STL, renders, lathe integration drawing, lens mould |
| `crates/`, `docs/runtime/` | Rust runtime and CLI `intuiscan` |
| `docs/bench/` | bench procedure, test sheet, and a bench that sets the receiver by itself |

## Reproduce

```
pip install numpy scipy matplotlib pyyaml pytest
cargo build --release                      # Rust 1.90+, builds target/release/intuiscan
cargo test --release --workspace           # 37 tests, ~30 s
python3 -m pytest sim -q -m "not slow"     # optics + e2e tests
python3 sim/optics/run_all.py              # optics studies and figures
python3 -m sim.e2e.run_all --quick         # end-to-end campaign (uses the Rust CLI)
python3 stencil/make_stencil.py            # stencil Gerber
pip install -r cad/requirements.txt         # CAD scripts
python3 cad/gen/build.py all               # CAD (SolidCraft CLI 0.68.0, about 12 min)
```

Licence: proprietary, all rights reserved (see `LICENSE`).
