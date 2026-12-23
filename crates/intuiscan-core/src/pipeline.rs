//! Capture → per-frame edges, and edges → edges-v1 rows (with or without calibration).

use crate::calib::Calibration;
use crate::edge::{detect, esf_samples, flags, DetectOptions, Edge, EsfSample, Method, Template};
use crate::edges_io::EdgeRow;
use crate::math::median;
use crate::preprocess::Corrector;
use crate::raw::{aux_flags, Capture};
use crate::temporal::SpeckMap;

/// Normalised ESF samples of one edge.
type EsfSamples = Vec<EsfSample>;

/// Edges of one frame plus its auxiliary data.
#[derive(Debug, Clone)]
pub struct FrameEdges {
    pub frame: u64,
    pub t_us: f64,
    pub z_mm: f64,
    /// NaN when no encoder is configured.
    pub theta_rad: f64,
    pub temp_head_c: f64,
    pub temp_lens_c: f64,
    pub aux_flags: u32,
    /// Light in the open beam: fraction of the flat, and counts (median over the line).
    /// `None` when the frame is dark ([`crate::preprocess::MIN_LIGHT`]).
    pub light: Option<(f64, f64)>,
    pub edges: Vec<Edge>,
}

/// Run the edge detector on every frame, then the temporal speck check over all frames
/// ([`crate::temporal`], issue #38). When `esf` is given, normalised ESF samples of
/// every clean, unpaired `fit` edge are appended to it (template building); edges that
/// the temporal check flags are left out.
pub fn process_capture(
    cap: &Capture,
    corr: &Corrector,
    opts: &DetectOptions,
    template: Option<&Template>,
    esf: Option<&mut Vec<EsfSample>>,
) -> Vec<FrameEdges> {
    let mut out = Vec::with_capacity(cap.frames.len());
    let mut map = SpeckMap::new(cap.meta.active_count);
    // ESF samples per (frame, edge), kept until the temporal check has run.
    let mut pending: Vec<(usize, usize, EsfSamples)> = Vec::new();
    for (i, f) in cap.frames.iter().enumerate() {
        let mut c = corr.apply(&cap.meta, f);
        let light = c.follow_light().map(|k| (k, median(&c.scale)));
        let mut edges = detect(&c, opts, template, &corr.contamination);
        map.add(&c.t, &edges);
        let a = cap.aux[i];
        if a.flags & aux_flags::SATURATED != 0 {
            edges.iter_mut().for_each(|e| e.flags |= flags::SATURATED);
        }
        if esf.is_some() {
            for (j, e) in edges.iter().enumerate() {
                if e.flags == 0 && !e.paired && e.method == Method::Fit {
                    let mut v = Vec::new();
                    esf_samples(&c.t, e, opts.window(), &mut v);
                    pending.push((i, j, v));
                }
            }
        }
        out.push(FrameEdges {
            frame: a.frame,
            t_us: a.t_us,
            z_mm: cap.z_mm(i),
            theta_rad: cap.theta_rad(i),
            temp_head_c: a.temp_head_c,
            temp_lens_c: a.temp_lens_c,
            aux_flags: a.flags,
            light,
            edges,
        });
    }
    let mask = map.finish();
    for f in out.iter_mut() {
        mask.flag(&mut f.edges);
    }
    if let Some(buf) = esf {
        for (i, j, v) in pending {
            if out[i].edges[j].flags == 0 {
                buf.extend(v);
            }
        }
    }
    out
}

/// Median light of the frames that have any: (fraction of the flat, counts).
pub fn median_light(frames: &[FrameEdges]) -> Option<(f64, f64)> {
    let (k, c): (Vec<f64>, Vec<f64>) = frames.iter().filter_map(|f| f.light).unzip();
    (!k.is_empty()).then(|| (median(&k), median(&c)))
}

/// Nominal object-space pixel size (mm/px) used for σ in µm when no calibration is
/// applied: pitch / |m| with m = −0.5 (params/tls1.yaml receiver.magnification).
pub const NOMINAL_MM_PER_PX: f64 = 0.016;

/// Convert per-frame edges into edges-v1 rows, applying the calibration if given.
pub fn to_rows(frames: &[FrameEdges], calib: Option<&Calibration>, method: Method) -> Vec<EdgeRow> {
    to_rows_with(frames, calib, method, 0.0)
}

/// As [`to_rows`], and subtract the calibration's head-temperature term
/// ([`Calibration::thermal_offset_mm`], skipped for frames without a temperature) and a
/// re-zero offset `rezero_mm` (centerline drift measured on a datum pin) from `x_mm`.
pub fn to_rows_with(
    frames: &[FrameEdges],
    calib: Option<&Calibration>,
    method: Method,
    rezero_mm: f64,
) -> Vec<EdgeRow> {
    to_rows_datum(frames, calib, method, &|_| rezero_mm)
}

/// As [`to_rows_with`], with a centerline that depends on the spindle angle: `x_c(θ)` (mm)
/// is subtracted from every X of a frame at θ (NaN without an encoder).
pub fn to_rows_datum(
    frames: &[FrameEdges],
    calib: Option<&Calibration>,
    method: Method,
    x_c: &dyn Fn(f64) -> f64,
) -> Vec<EdgeRow> {
    let mut rows = Vec::new();
    for f in frames {
        let rezero_mm = x_c(f.theta_rad);
        for e in &f.edges {
            let mut fl = e.flags;
            let (x, slope) = match calib {
                Some(c) => match c.apply(method, e.u_px, e.polarity) {
                    Some((x, s, inside)) => {
                        if !inside {
                            fl |= flags::OUTSIDE_CALIBRATION;
                        }
                        let th = c.thermal_offset_mm(method, f.temp_head_c);
                        (x - if th.is_finite() { th } else { 0.0 } - rezero_mm, s)
                    }
                    None => (f64::NAN, NOMINAL_MM_PER_PX),
                },
                None => (f64::NAN, NOMINAL_MM_PER_PX),
            };
            rows.push(EdgeRow {
                frame: f.frame,
                t_us: f.t_us,
                z_mm: f.z_mm,
                theta_rad: f.theta_rad,
                u_px: e.u_px,
                x_mm: x,
                sigma_um: e.sigma_px * slope.abs() * 1000.0,
                polarity: e.polarity,
                method: e.method.as_str().into(),
                flags: fl,
                sigma_px: e.sigma_px,
                width_px: e.width_px,
                contrast: e.contrast,
            });
        }
    }
    rows
}
