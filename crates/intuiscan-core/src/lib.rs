//! IntuiSCAN core: host-independent (no file I/O, threads or clocks) so that it builds
//! for `wasm32-unknown-unknown` unchanged.
//!
//! * [`raw`] — raw-v1 capture model (`docs/formats/raw-v1.md`)
//! * [`preprocess`] — optical-black clamp, dark subtraction, flat-field, noise model
//! * [`edge`] — coarse localisation, threshold and ESF-fit refinement, two-edge model
//! * [`calib`] — u → X map and centerline from certified artifacts (calib-v1)
//! * [`profile`] — Z binning, θ aggregation, runout, shoulder detection (profile-v1)
//! * [`edges_io`] — edges-v1 CSV
//! * [`join`] — one profile from two scans: part turned around (issue #191), or scanner pushed further
//! * [`harmonic`] — first-harmonic (eccentricity) fit
//! * [`sweep`] — fine field map from pins moved across the field (issue #103)
//! * [`reference`] — chuck band and flange plate as running datum (reference-v1, issue #143)
//! * [`temporal`] — fixed specks found across the frames of a capture (issue #38)
//! * [`ptc`] — photon transfer: gain, read noise, full well (ptc-v1)
//! * [`pipeline`] — capture → edges glue used by the CLI and the tests

pub mod calib;
pub mod edge;
pub mod edges_io;
pub mod faces;
pub mod harmonic;
pub mod join;
pub mod math;
pub mod pipeline;
pub mod preprocess;
pub mod profile;
pub mod ptc;
pub mod raw;
pub mod reference;
pub mod roundness;
pub mod sweep;
pub mod temporal;
