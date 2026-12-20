//! Profile building for IntuiCAM (profile-v1.json).
//!
//! 1. Edges are grouped per frame. The top silhouette edge is the edge of largest X;
//!    when a second edge lies below the axis (X < 0, small part with both edges in
//!    view) the frame also yields the datum-free radius `(X_top − X_bot)/2`.
//! 2. Frames are binned by Z (bin width `dz`, default 0.1 mm = the object Z slice of
//!    the 50 µm field-mask slot at |m| = 0.5, params/tls1.yaml).
//! 3. Per bin, X_top(θ) is fitted with the first harmonic `c + α cosθ + β sinθ`
//!    ([`crate::harmonic`]); `r_mean = c`, run-out = 2e (ISO 1101 circular run-out of
//!    a pure eccentricity). Two-edge bins use the mean of the datum-free radii.
//! 4. Shoulders/transitions: a bin is flagged when its spread not explained by the
//!    eccentricity exceeds `shoulder_um`, or when its mean radius differs from the
//!    adjacent bin by more than `shoulder_um`; such jumps are listed in `shoulders`.

use crate::calib::Calibration;
use crate::edge::{flags as ef, Method};
use crate::edges_io::EdgeRow;
use crate::harmonic::fit_first_harmonic;
use serde::{Deserialize, Serialize};

pub const PROFILE_FORMAT: &str = "intuiscan-profile-v1";

/// profile-v1 sample flag bits (`docs/formats/edges-v1.md`).
pub mod flags {
    /// Shoulder / transition inside or next to this Z bin.
    pub const TRANSITION: u32 = 1 << 0;
    /// An edge in this bin carried an edges-v1 flag (near field end, saturation, fit…).
    pub const EDGE_FLAGS: u32 = 1 << 1;
    /// Fewer frames than `min_n`.
    pub const LOW_COUNT: u32 = 1 << 2;
    /// Contamination suspected (edges-v1 bit 6).
    pub const CONTAMINATION: u32 = 1 << 3;
    /// Datum not valid: an edge outside the calibrated field, or no calibration given.
    pub const INVALID_DATUM: u32 = 1 << 4;
    /// θ coverage insufficient for the run-out fit (no encoder or < ¾ revolution).
    pub const NO_RUNOUT_FIT: u32 = 1 << 5;
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Sample {
    pub z: f64,
    pub r_mean: f64,
    pub r_min: f64,
    pub r_max: f64,
    pub runout: f64,
    pub n: usize,
    pub u95_um: f64,
    pub flags: u32,
    /// "centerline" (X_top − 0, calibrated X_c) or "two-edge" ((X_top − X_bot)/2).
    pub datum: String,
    /// Eccentricity phase (rad) of the first-harmonic fit, NaN → null.
    #[serde(default)]
    pub ecc_phase: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Shoulder {
    pub z: f64,
    pub r_before: f64,
    pub r_after: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Profile {
    pub format: String,
    pub units: String,
    pub axes: String,
    pub calibration: String,
    pub method: String,
    pub dz: f64,
    pub samples: Vec<Sample>,
    pub shoulders: Vec<Shoulder>,
    #[serde(default)]
    pub warnings: Vec<String>,
}

#[derive(Debug, Clone)]
pub struct ProfileOptions {
    pub dz_mm: f64,
    pub min_n: usize,
    pub shoulder_um: f64,
    /// Maximum angular gap (rad) for the run-out fit (default π/2: ≥ ¾ revolution).
    pub max_gap_rad: f64,
}

impl Default for ProfileOptions {
    fn default() -> Self {
        ProfileOptions {
            dz_mm: 0.1,
            min_n: 8,
            shoulder_um: 20.0,
            max_gap_rad: core::f64::consts::FRAC_PI_2,
        }
    }
}

struct FrameSample {
    z: f64,
    theta: f64,
    x_top: f64,
    u_top: f64,
    pol_top: i8,
    x_bot: Option<f64>,
    flags: u32,
}

fn frames_of(rows: &[EdgeRow]) -> Vec<FrameSample> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < rows.len() {
        let f = rows[i].frame;
        let mut j = i;
        while j < rows.len() && rows[j].frame == f {
            j += 1;
        }
        let group: Vec<&EdgeRow> = rows[i..j].iter().filter(|r| r.x_mm.is_finite()).collect();
        // Prefer unflagged edges; drop edges whose fit failed.
        let usable: Vec<&EdgeRow> = group
            .iter()
            .copied()
            .filter(|r| r.flags & (ef::NOT_CONVERGED | ef::LOW_CONTRAST) == 0)
            .collect();
        if let Some(top) = usable
            .iter()
            .max_by(|a, b| a.x_mm.partial_cmp(&b.x_mm).unwrap())
        {
            let bot = usable
                .iter()
                .filter(|r| r.x_mm < 0.0 && r.x_mm < top.x_mm)
                .min_by(|a, b| a.x_mm.partial_cmp(&b.x_mm).unwrap());
            let mut fl = top.flags;
            if let Some(b) = bot {
                fl |= b.flags;
            }
            out.push(FrameSample {
                z: top.z_mm,
                theta: top.theta_rad,
                x_top: top.x_mm,
                u_top: top.u_px,
                pol_top: top.polarity,
                x_bot: bot.map(|b| b.x_mm),
                flags: fl,
            });
        }
        i = j;
    }
    out
}

/// Build the profile.
pub fn build(
    rows: &[EdgeRow],
    opts: &ProfileOptions,
    calib: Option<&Calibration>,
    method: Method,
) -> Result<Profile, String> {
    let frames = frames_of(rows);
    if frames.is_empty() {
        return Err("no calibrated edges (x_mm all NaN?) — run replay with --calib".into());
    }
    let mut warnings = Vec::new();
    if calib.is_none() {
        warnings.push("no calibration given: u95_um contains the statistical part only and INVALID_DATUM is set".into());
    }
    // Bin by Z.
    let mut keyed: Vec<(i64, &FrameSample)> = frames
        .iter()
        .map(|f| ((f.z / opts.dz_mm).round() as i64, f))
        .collect();
    keyed.sort_by_key(|k| k.0);
    let mut samples: Vec<(i64, Sample)> = Vec::new();
    let mut i = 0;
    while i < keyed.len() {
        let k = keyed[i].0;
        let mut j = i;
        while j < keyed.len() && keyed[j].0 == k {
            j += 1;
        }
        let bin: Vec<&FrameSample> = keyed[i..j].iter().map(|x| x.1).collect();
        samples.push((
            k,
            bin_sample(k as f64 * opts.dz_mm, &bin, opts, calib, method),
        ));
        i = j;
    }
    // Adjacent-bin jumps.
    let thr = opts.shoulder_um * 1e-3;
    let mut shoulders = Vec::new();
    for w in 0..samples.len().saturating_sub(1) {
        let (ka, kb) = (samples[w].0, samples[w + 1].0);
        if kb != ka + 1 {
            continue;
        }
        let (ra, rb) = (samples[w].1.r_mean, samples[w + 1].1.r_mean);
        if (rb - ra).abs() > thr {
            samples[w].1.flags |= flags::TRANSITION;
            samples[w + 1].1.flags |= flags::TRANSITION;
            shoulders.push(Shoulder {
                z: 0.5 * (samples[w].1.z + samples[w + 1].1.z),
                r_before: ra,
                r_after: rb,
            });
        }
    }
    Ok(Profile {
        format: PROFILE_FORMAT.into(),
        units: "mm".into(),
        axes: "ISO 841: z along spindle, r = radius".into(),
        calibration: calib.map(|c| c.id.clone()).unwrap_or_else(|| "none".into()),
        method: method.as_str().into(),
        dz: opts.dz_mm,
        samples: samples.into_iter().map(|s| s.1).collect(),
        shoulders,
        warnings,
    })
}

fn bin_sample(
    z: f64,
    bin: &[&FrameSample],
    opts: &ProfileOptions,
    calib: Option<&Calibration>,
    method: Method,
) -> Sample {
    let n = bin.len();
    let two_edge = bin.iter().all(|f| f.x_bot.is_some());
    let r: Vec<f64> = bin
        .iter()
        .map(|f| {
            if two_edge {
                0.5 * (f.x_top - f.x_bot.unwrap())
            } else {
                f.x_top
            }
        })
        .collect();
    let mut fl = 0u32;
    let mut edge_or = 0u32;
    for f in bin {
        edge_or |= f.flags;
    }
    if edge_or != 0 {
        fl |= flags::EDGE_FLAGS;
    }
    if edge_or & ef::CONTAMINATION != 0 {
        fl |= flags::CONTAMINATION;
    }
    if edge_or & ef::OUTSIDE_CALIBRATION != 0 || calib.is_none() {
        fl |= flags::INVALID_DATUM;
    }
    if n < opts.min_n {
        fl |= flags::LOW_COUNT;
    }
    let th: Vec<f64> = bin.iter().map(|f| f.theta).collect();
    let xt: Vec<f64> = bin.iter().map(|f| f.x_top).collect();
    let harm = if th.iter().all(|t| t.is_finite()) {
        fit_first_harmonic(&th, &xt, opts.max_gap_rad)
    } else {
        None
    };
    let r_min = r.iter().copied().fold(f64::INFINITY, f64::min);
    let r_max = r.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mean = r.iter().sum::<f64>() / n as f64;
    let sd = if n > 1 {
        (r.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (n - 1) as f64).sqrt()
    } else {
        0.0
    };
    let (r_mean, se, runout, phase, unexplained) = match (&harm, two_edge) {
        (Some(h), false) => (
            h.mean,
            h.se_mean,
            2.0 * h.ecc,
            Some(h.phase),
            (r_max - r_min) - 2.0 * h.ecc,
        ),
        (Some(h), true) => (
            mean,
            sd / (n as f64).sqrt(),
            2.0 * h.ecc,
            Some(h.phase),
            r_max - r_min,
        ),
        (None, _) => {
            fl |= flags::NO_RUNOUT_FIT;
            let xmin = xt.iter().copied().fold(f64::INFINITY, f64::min);
            let xmax = xt.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            (mean, sd / (n as f64).sqrt(), xmax - xmin, None, 0.0)
        }
    };
    if unexplained > opts.shoulder_um * 1e-3 {
        fl |= flags::TRANSITION;
    }
    // Calibration term at the mean top-edge position.
    let u_mean = bin.iter().map(|f| f.u_top).sum::<f64>() / n as f64;
    let pol = bin[0].pol_top;
    let u_cal = calib
        .and_then(|c| {
            let m = c.map_uncertainty(method, u_mean, pol)?;
            let cv = c
                .map(method)
                .map(|mm| mm.cv_rms_um.max(0.0) * 1e-3)
                .unwrap_or(0.0);
            Some((m * m + cv * cv).sqrt())
        })
        .unwrap_or(0.0);
    // Two-edge radius: the centerline cancels, the calibration term of both edges is
    // kept (treated as uncorrelated: conservative by up to √2).
    let u_r = (se * se + u_cal * u_cal).sqrt();
    let u95_um = 2.0 * 2.0 * u_r * 1e3;
    Sample {
        z,
        r_mean,
        r_min,
        r_max,
        runout,
        n,
        u95_um,
        flags: fl,
        datum: if two_edge {
            "two-edge".into()
        } else {
            "centerline".into()
        },
        ecc_phase: phase,
    }
}

impl Profile {
    pub fn to_json(&self) -> String {
        serde_json::to_string_pretty(self).expect("profile serialises")
    }
    pub fn parse(s: &str) -> Result<Self, String> {
        let p: Profile = serde_json::from_str(s).map_err(|e| format!("profile.json: {e}"))?;
        if p.format != PROFILE_FORMAT {
            return Err(format!("profile.json: format {:?}", p.format));
        }
        Ok(p)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use core::f64::consts::TAU;

    fn row(frame: u64, z: f64, th: f64, x: f64) -> EdgeRow {
        EdgeRow {
            frame,
            t_us: 0.0,
            z_mm: z,
            theta_rad: th,
            u_px: 2000.0,
            x_mm: x,
            sigma_um: 0.5,
            polarity: 1,
            method: "fit".into(),
            flags: 0,
            sigma_px: 0.03,
            width_px: 2.0,
            contrast: 0.9,
        }
    }

    #[test]
    fn eccentric_stepped_shaft_closed_form() {
        // Reference: closed form x = c + R + e·cos(θ − φ) (crate::harmonic), with
        // R = 10 mm for z ∈ [−2, −1) and 8 mm for z ∈ [−1, 0), e = 5 µm, φ = 1.0;
        // run-out 2e = 10 µm (ISO 1101 circular run-out), one shoulder at z = −1.
        let (e, phi) = (0.005, 1.0);
        let mut rows = Vec::new();
        let mut fr = 0;
        for zi in 0..20 {
            let z = -2.0 + zi as f64 * 0.1 + 0.0001;
            let r = if z < -1.0 { 10.0 } else { 8.0 };
            for k in 0..60 {
                let th = k as f64 * TAU / 60.0;
                rows.push(row(fr, z, th, r + e * (th - phi).cos()));
                fr += 1;
            }
        }
        let p = build(&rows, &ProfileOptions::default(), None, Method::Fit).unwrap();
        assert_eq!(p.samples.len(), 20);
        for s in &p.samples {
            let r = if s.z < -1.0 { 10.0 } else { 8.0 };
            assert!((s.r_mean - r).abs() < 1e-9, "{s:?}");
            assert!((s.runout - 2.0 * e).abs() < 1e-9);
            assert!((s.ecc_phase.unwrap() - phi).abs() < 1e-6);
            assert_eq!(s.n, 60);
            assert_eq!(s.datum, "centerline");
        }
        assert_eq!(p.shoulders.len(), 1);
        assert!((p.shoulders[0].z + 1.05).abs() < 1e-9);
        let flagged: Vec<f64> = p
            .samples
            .iter()
            .filter(|s| s.flags & flags::TRANSITION != 0)
            .map(|s| s.z)
            .collect();
        assert_eq!(flagged.len(), 2);
    }

    #[test]
    fn two_edge_datum_cancels_centerline_error() {
        // Reference: closed form — with both edges at X_c' ± R (X_c' = 3 µm centerline
        // error, R = 1 mm) the datum-free radius (X_top − X_bot)/2 = R exactly.
        let mut rows = Vec::new();
        for k in 0..40u64 {
            let th = k as f64 * TAU / 40.0;
            rows.push(row(k, 0.0, th, -1.0 + 0.003));
            rows.push(row(k, 0.0, th, 1.0 + 0.003));
        }
        let p = build(&rows, &ProfileOptions::default(), None, Method::Fit).unwrap();
        assert_eq!(p.samples.len(), 1);
        assert!((p.samples[0].r_mean - 1.0).abs() < 1e-12);
        assert_eq!(p.samples[0].datum, "two-edge");
        // Round trip of the JSON.
        let back = Profile::parse(&p.to_json()).unwrap();
        assert_eq!(back.samples[0].n, 40);
    }
}
