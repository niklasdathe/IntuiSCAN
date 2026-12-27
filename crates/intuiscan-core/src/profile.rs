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
//!    What that fit leaves over is the form of the section: `form_min`, `form_max`
//!    ([`Form`]).
//! 4. Shoulders/transitions: a bin is flagged when its spread not explained by the
//!    eccentricity exceeds `shoulder_um`, or when its mean radius differs from the
//!    adjacent bin by more than `shoulder_um`; such jumps are listed in `shoulders`.
//! 5. `u95_um` combines the fit noise, the calibration and, for one-edge samples, the
//!    uncorrected straightness of the Z slide ([`Guideway`]). What it leaves out is
//!    listed in `u95_excludes`.

use crate::calib::Calibration;
use crate::edge::{flags as ef, Method};
use crate::edges_io::{EdgeRow, EdgesInfo};
use crate::faces::{self, Axial, AxialOptions, Face};
use crate::harmonic::{fit_first_harmonic, max_gap};
use crate::join::{Extend, Join};
use crate::raw::Source;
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
    /// Datum not valid: an edge outside the calibrated field, no calibration given, or a
    /// failed check of the reference band (one-edge samples).
    pub const INVALID_DATUM: u32 = 1 << 4;
    /// θ coverage insufficient for the run-out fit (no encoder or < ¾ revolution).
    pub const NO_RUNOUT_FIT: u32 = 1 << 5;
    /// The angles seen here and within [`super::ANGLE_REACH_MM`] leave a gap wider than
    /// [`super::ANGLE_GAP_RAD`]: a hexagon or a flat can read as round (issue #153).
    pub const COARSE_ANGLES: u32 = 1 << 6;
    /// Z counts were lost or added during the scan: this sample may sit at a wrong Z (issue #195).
    pub const Z_INVALID: u32 = 1 << 7;
}

/// Widest gap (rad) between the spindle angles around a sample before it is flagged
/// [`flags::COARSE_ANGLES`].
///
/// The silhouette radius of a regular hexagon with corners at R is R·cos φ, φ up to 30°
/// from the nearest corner (closed form). Seen every 30° it can be the same each time; with
/// no gap above 15° one angle lies within 7.5° of a corner and one within 7.5° of a flat's
/// middle, so at least R(cos 7.5° − cos 22.5°) shows, half of the full height. A flat cut
/// d deep into a radius R lowers the silhouette over ±acos(1 − d/R), so what can still hide
/// between two angles is d ≤ R(1 − cos 7.5°) = 0.0086·R. The 15° are this module's choice,
/// no standard is known to the authors.
pub const ANGLE_GAP_RAD: f64 = core::f64::consts::PI / 12.0;

/// Frames up to this far (mm) along Z count towards the angles around a sample: at one
/// turn per 0.1 mm bin a bin alone has a dozen angles, its neighbours have others when the
/// speed is right. A flat shorter than twice this can still be missed.
pub const ANGLE_REACH_MM: f64 = 1.0;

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
    pub ecc_phase: Option<f64>,
    /// The form of the section, when θ was good enough for the harmonic fit.
    #[serde(flatten, skip_serializing_if = "Option::is_none")]
    pub form: Option<Form>,
}

/// The form of one section: what is left of the edge positions after the mean and the
/// eccentricity are taken off, f(θ) = x(θ) − c − e·cos(θ − φ).
///
/// * Its peak-to-valley height `form_max − form_min` is the roundness deviation about the
///   least-squares reference circle (ISO 12181-1:2011, LSCI; clause **unverified**).
/// * A local diameter is r(θ) + r(θ + π), in which the eccentricity cancels. So every
///   two-point size (ISO 14405-1) of the section lies between `2·(r_mean + form_min)` and
///   `2·(r_mean + form_max)`: closed form, and free of the run-out that `r_min` and
///   `r_max` contain (issue #87).
///
/// Both extremes hold the noise of single frames (`sigma_um`) and the error motion of the
/// lathe's spindle, so they are never too close together because of those. They can be
/// when the angles are too far apart to meet a peak: `theta_gap` tells.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq)]
pub struct Form {
    /// Lowest residual (mm, ≤ 0).
    pub form_min: f64,
    /// Highest residual (mm, ≥ 0).
    pub form_max: f64,
    /// Standard uncertainty (k = 1) of the eccentricity from the fit (µm).
    pub u_ecc_um: f64,
    /// Standard uncertainty (k = 1) of a single frame's edge (µm, RMS over the bin).
    pub sigma_um: f64,
    /// Largest gap between neighbouring angles (rad).
    pub theta_gap: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Shoulder {
    pub z: f64,
    pub r_before: f64,
    pub r_after: f64,
}

/// Uncorrected straightness of the Z slide, for the one-edge (centerline) samples.
///
/// The head reads X against the centerline found at `datum_z_mm`; at another Z the slide
/// has moved the head by an unknown amount. Known is only the straightness deviation
/// t (`straightness_um`) over the length L (`over_mm`): all points of the slide lie in a
/// band t wide (ISO 230-1:2012 straightness, clause **unverified**).
///
/// Model: the slide is bowed as half a sine wave of height t over L. Between two points
/// a distance d apart it then moves by at most `t·sin(π·d/L)`, reached from an end of
/// the slide, and by at most t for d ≥ L/2 (closed form). That bound is the half-width of
/// a rectangular distribution, so `u = bound/√3` (GUM, JCGM 100:2008, 4.3.7). A slide
/// with shorter waves of the same height can move faster near the datum.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq)]
pub struct Guideway {
    pub straightness_um: f64,
    pub over_mm: f64,
    pub datum_z_mm: f64,
}

impl Guideway {
    /// Largest X error (mm) at `z`.
    pub fn bound_mm(&self, z: f64) -> f64 {
        let d = (z - self.datum_z_mm).abs() / self.over_mm;
        self.straightness_um * 1e-3 * (core::f64::consts::PI * d.min(0.5)).sin()
    }
    /// Standard uncertainty (mm) of X at `z`.
    pub fn u_mm(&self, z: f64) -> f64 {
        self.bound_mm(z) / 3f64.sqrt()
    }
}

/// Expected difference between a contact measurement and the scan on a turned surface.
///
/// The scan measures the optical silhouette, which on feed marks lies at the mean line of
/// the roughness profile (docs/sim/report.md §4.4, simulation); a micrometer touches the
/// peaks. For the kinematic profile of turning (circular valleys, sharp peaks, close to a
/// parabola y = h·t², |t| ≤ 1) the peaks lie 2h/3 above the mean line and
/// Ra = 4h/(9√3), so the distance is (3√3/2)·Ra = 2.598·Ra, twice that on the diameter
/// (closed form). It is **not** applied to `r_mean`. Real surfaces differ by side flow and
/// tool wear: ±30 % assumed, rectangular distribution (GUM, JCGM 100:2008, 4.3.7).
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq)]
pub struct Surface {
    /// Roughness Ra (ISO 21920-2) the caller gave, µm.
    pub ra_um: f64,
    /// Add this to the diameter to compare it with a micrometer, µm.
    pub contact_minus_optical_um: f64,
    /// Standard uncertainty of that offset, µm.
    pub u_um: f64,
}

impl Surface {
    pub fn turned(ra_um: f64) -> Self {
        let d = 2.0 * 1.5 * 3f64.sqrt() * ra_um;
        Surface {
            ra_um,
            contact_minus_optical_um: d,
            u_um: 0.3 * d / 3f64.sqrt(),
        }
    }
}

/// Error sources that `u95_um` can leave out (`u95_excludes`).
pub mod excludes {
    /// Straightness of the Z slide, one-edge samples (no [`super::Guideway`] given).
    pub const GUIDEWAY: &str = "guideway";
    /// Centerline drift since the datum was measured (headstock, head temperature).
    pub const DATUM_DRIFT: &str = "datum-drift";
    /// Difference between the optical silhouette and a contact measurement on turned or
    /// matte surfaces (docs/sim/report.md §4.4).
    pub const SURFACE: &str = "surface";
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Profile {
    pub format: String,
    pub units: String,
    pub axes: String,
    pub calibration: String,
    pub method: String,
    pub dz: f64,
    /// `sim` when the frames or the calibration were simulated, `sensor` for a real
    /// capture (issue #84).
    pub source: Source,
    /// Slide straightness contained in `u95_um` (issue #83).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub guideway: Option<Guideway>,
    /// Offset to a contact measurement, when the roughness was given (issue #15).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub surface: Option<Surface>,
    /// Known error sources that `u95_um` does not contain ([`excludes`]).
    pub u95_excludes: Vec<String>,
    pub samples: Vec<Sample>,
    pub shoulders: Vec<Shoulder>,
    /// Flat faces with the uncertainty of their Z (issue #212).
    pub faces: Vec<Face>,
    /// What `faces[].u95_z_um` contains.
    pub axial: Axial,
    /// Seam, hidden ends and checks of a profile joined from two scans (issue #191).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub join: Option<Join>,
    /// How a part longer than the reach was put together from the scanner's two places on the
    /// slide (IntuiLATHE issue #164).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub extend: Option<Extend>,
    pub warnings: Vec<String>,
}

#[derive(Debug, Clone)]
pub struct ProfileOptions {
    pub dz_mm: f64,
    pub min_n: usize,
    pub shoulder_um: f64,
    /// Maximum angular gap (rad) for the run-out fit (default π/2: ≥ ¾ revolution).
    pub max_gap_rad: f64,
    /// Slide straightness (µm) and the length (mm) it holds over.
    pub guideway: Option<(f64, f64)>,
    /// Z (mm) of the X datum; default: the re-zero, else the calibration.
    pub datum_z_mm: Option<f64>,
    /// Ra (µm) of a turned surface.
    pub surface_ra_um: Option<f64>,
    /// Slice height, Z scale and temperature for the uncertainty of the faces.
    pub axial: AxialOptions,
}

impl Default for ProfileOptions {
    fn default() -> Self {
        ProfileOptions {
            dz_mm: 0.1,
            min_n: 8,
            shoulder_um: 20.0,
            max_gap_rad: core::f64::consts::FRAC_PI_2,
            guideway: None,
            datum_z_mm: None,
            surface_ra_um: None,
            axial: AxialOptions::default(),
        }
    }
}

struct FrameSample {
    z: f64,
    theta: f64,
    x_top: f64,
    sigma_um: f64,
    contrast: f64,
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
                sigma_um: top.sigma_um,
                contrast: top.contrast,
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

fn guideway_of(
    info: &EdgesInfo,
    opts: &ProfileOptions,
    calib: Option<&Calibration>,
    method: Method,
) -> Result<Option<Guideway>, String> {
    let Some((t, l)) = opts.guideway else {
        return Ok(None);
    };
    if !(t.is_finite() && t >= 0.0 && l.is_finite() && l > 0.0) {
        return Err(format!("guideway: bad straightness {t} um over {l} mm"));
    }
    let z = opts
        .datum_z_mm
        .or(info.datum_z_mm)
        .or_else(|| calib.and_then(|c| c.datum_z_mm(method)))
        .ok_or("guideway: Z of the X datum unknown (calibration without z_mm): give --datum-z")?;
    if !z.is_finite() {
        return Err(format!("guideway: bad datum Z {z}"));
    }
    Ok(Some(Guideway {
        straightness_um: t,
        over_mm: l,
        datum_z_mm: z,
    }))
}

/// Build the profile. `info` is what the edges file says about its capture.
pub fn build(
    rows: &[EdgeRow],
    info: &EdgesInfo,
    opts: &ProfileOptions,
    calib: Option<&Calibration>,
    method: Method,
) -> Result<Profile, String> {
    let mut frames = frames_of(rows);
    if frames.is_empty() {
        return Err("no calibrated edges (x_mm all NaN?) — run replay with --calib".into());
    }
    let mut warnings = Vec::new();
    // Frames whose Z was lost belong to no bin; with an encoder, frames without a usable
    // angle would switch the run-out fit of their whole bin off.
    let n_all = frames.len();
    let encoder = frames.iter().any(|f| f.theta.is_finite());
    frames.retain(|f| f.z.is_finite() && (!encoder || f.theta.is_finite()));
    if frames.is_empty() {
        return Err("no frame has a Z position (aux rows missing)".into());
    }
    if frames.len() < n_all {
        warnings.push(format!(
            "{} of {n_all} frames left out: no Z or spindle angle",
            n_all - frames.len()
        ));
    }
    if calib.is_none() {
        warnings.push("no calibration given: u95_um contains the statistical part only and INVALID_DATUM is set".into());
    }
    let surface = match opts.surface_ra_um {
        Some(ra) if !(ra.is_finite() && ra >= 0.0) => {
            return Err(format!("surface: bad roughness Ra {ra} um"))
        }
        ra => ra.map(Surface::turned),
    };
    let axial = Axial::new(&opts.axial)?;
    let guideway = guideway_of(info, opts, calib, method)?;
    if let Some(why) = &info.datum_invalid {
        warnings.push(format!(
            "datum not valid, one-edge samples are flagged: {why}"
        ));
    }
    if let Some(why) = &info.z_invalid {
        warnings.push(format!("Z not valid, every sample is flagged: {why}"));
    }
    // The axis moved by d between the two readings and their mean was used: it is off by at
    // most d/2, rectangular distribution, u = d/(2√3) (GUM, JCGM 100:2008, 4.3.7).
    let u_drift = info.datum_drift_um.unwrap_or(0.0).abs() * 1e-3 / (2.0 * 3f64.sqrt());
    let source = calib.map_or(info.source, |c| info.source.with(c.source));
    if source == Source::Sim {
        warnings.push("made from simulated data: not a measurement".into());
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
            bin_sample(
                k as f64 * opts.dz_mm,
                &bin,
                opts,
                calib,
                method,
                guideway.as_ref(),
                info.datum_invalid.is_some(),
                u_drift,
            ),
        ));
        i = j;
    }
    if encoder {
        flag_coarse_angles(&keyed, opts.dz_mm, &mut samples, &mut warnings);
    }
    let mut u95_excludes = vec![excludes::DATUM_DRIFT.into(), excludes::SURFACE.into()];
    if guideway.is_none() && samples.iter().any(|s| s.1.datum == "centerline") {
        u95_excludes.insert(0, excludes::GUIDEWAY.into());
        warnings.push(
            "u95_um leaves out the straightness of the Z slide: too small away from the datum"
                .into(),
        );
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
    if info.z_invalid.is_some() {
        for s in &mut samples {
            s.1.flags |= flags::Z_INVALID;
        }
    }
    let samples: Vec<Sample> = samples.into_iter().map(|s| s.1).collect();
    // Lost Z counts leave no position to state.
    let faces = if info.z_invalid.is_some() {
        Vec::new()
    } else {
        let mut by_z: Vec<&FrameSample> = frames.iter().collect();
        by_z.sort_by(|a, b| a.z.total_cmp(&b.z));
        let pts: Vec<faces::Edge> = (by_z.iter())
            .map(|f| faces::Edge {
                z: f.z,
                x: f.x_top,
                r: f.x_bot.map_or(f.x_top, |b| 0.5 * (f.x_top - b)),
                theta: f.theta,
                contrast: f.contrast,
            })
            .collect();
        faces::find(
            &pts,
            &samples,
            opts.dz_mm,
            thr,
            opts.max_gap_rad,
            info.z_range_mm,
            &axial,
        )
    };
    Ok(Profile {
        format: PROFILE_FORMAT.into(),
        units: "mm".into(),
        axes: "ISO 841: z along spindle, r = radius".into(),
        calibration: calib.map(|c| c.id.clone()).unwrap_or_else(|| "none".into()),
        method: method.as_str().into(),
        dz: opts.dz_mm,
        source,
        guideway,
        surface,
        u95_excludes,
        samples,
        shoulders,
        faces,
        axial,
        join: None,
        extend: None,
        warnings,
    })
}

/// Sets [`flags::COARSE_ANGLES`]. `keyed` and `samples` are sorted by Z bin.
fn flag_coarse_angles(
    keyed: &[(i64, &FrameSample)],
    dz_mm: f64,
    samples: &mut [(i64, Sample)],
    warnings: &mut Vec<String>,
) {
    // the small term keeps a reach of a whole number of bins whole
    let reach = (ANGLE_REACH_MM / dz_mm + 1e-9).floor() as i64;
    let mut worst = 0.0f64;
    let mut count = 0;
    for (k, s) in samples.iter_mut() {
        let from = keyed.partition_point(|f| f.0 < *k - reach);
        let to = keyed.partition_point(|f| f.0 <= *k + reach);
        let mut angles: Vec<f64> = keyed[from..to].iter().map(|f| f.1.theta).collect();
        if s.datum == "two-edge" {
            // half the width across the part is the same from the opposite side
            angles.extend_from_within(..);
            for t in &mut angles[to - from..] {
                *t += core::f64::consts::PI;
            }
        }
        let gap = max_gap(&angles);
        if gap > ANGLE_GAP_RAD + 1e-9 {
            s.flags |= flags::COARSE_ANGLES;
            worst = worst.max(gap);
            count += 1;
        }
    }
    if count > 0 {
        warnings.push(format!(
            "{count} of {} samples: the spindle angles seen leave gaps of up to {:.0} deg, so a \
             hexagon or a flat can read as round. If the angles repeat from turn to turn, \
             change the spindle speed by a few percent and scan again",
            samples.len(),
            worst.to_degrees()
        ));
    }
}

#[allow(clippy::too_many_arguments)]
fn bin_sample(
    z: f64,
    bin: &[&FrameSample],
    opts: &ProfileOptions,
    calib: Option<&Calibration>,
    method: Method,
    guideway: Option<&Guideway>,
    datum_invalid: bool,
    u_drift: f64,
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
    if datum_invalid && !two_edge {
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
    let form = harm.as_ref().map(|h| {
        let (mut lo, mut hi) = (0.0f64, 0.0f64);
        for (t, x) in th.iter().zip(&xt) {
            let f = x - h.mean - h.ecc * (t - h.phase).cos();
            lo = lo.min(f);
            hi = hi.max(f);
        }
        // a frame without an estimate counts with the scatter the fit left
        let s2 = bin.iter().map(|f| {
            if f.sigma_um.is_finite() {
                f.sigma_um.powi(2)
            } else {
                (h.rms_resid * 1e3).powi(2)
            }
        });
        Form {
            form_min: lo,
            form_max: hi,
            u_ecc_um: h.se_ecc * 1e3,
            sigma_um: (s2.sum::<f64>() / n as f64).sqrt(),
            theta_gap: max_gap(&th),
        }
    });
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
    let u_guide = match guideway {
        Some(g) if !two_edge => g.u_mm(z),
        _ => 0.0,
    };
    let u_drift = if two_edge { 0.0 } else { u_drift };
    let u_r = (se * se + u_cal * u_cal + u_guide * u_guide + u_drift * u_drift).sqrt();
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
        form,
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

    fn sim() -> EdgesInfo {
        EdgesInfo::new(Source::Sim)
    }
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
            method: Method::Fit,
            flags: 0,
            sigma_px: 0.03,
            width_px: 2.0,
            contrast: 0.9,
        }
    }

    // Reference: closed form. A section r(θ) = R + a·cos 2θ + b·cos 3θ, centre off by e:
    // the residual is a·cos 2θ + b·cos 3θ, and its local diameters are 2R + 2a·cos 2θ
    // (the 3-lobe cancels, as on a constant-diameter shape). ISO 12181-1: LSCI roundness
    // of a pure n-lobe of amplitude a is 2a.
    #[test]
    fn the_form_is_what_the_eccentricity_leaves() {
        let build_one = |a: f64, b: f64, e: f64, n: u64| {
            let rows: Vec<EdgeRow> = (0..n)
                .map(|i| {
                    let t = TAU * i as f64 / n as f64;
                    let x = 10.0 + e * (t - 0.7).cos() + a * (2.0 * t).cos() + b * (3.0 * t).cos();
                    row(i, 0.0, t, x)
                })
                .collect();
            let p = build(&rows, &sim(), &ProfileOptions::default(), None, Method::Fit).unwrap();
            // it survives the file
            let q = Profile::parse(&p.to_json()).unwrap();
            assert_eq!(q.samples[0].form.is_some(), p.samples[0].form.is_some());
            p.samples[0].clone()
        };
        let s = build_one(0.003, 0.0, 0.010, 360);
        let f = s.form.unwrap();
        assert!((f.form_max - f.form_min - 0.006).abs() < 1e-9, "{f:?}");
        assert!((f.theta_gap - TAU / 360.0).abs() < 1e-9);
        assert!((f.sigma_um - 0.5).abs() < 1e-12);
        assert!((s.runout - 0.020).abs() < 1e-9);
        // the local diameters 20 ± 0.006 are the bounds exactly; the radii are far wider
        assert!((2.0 * (s.r_mean + f.form_min) - 19.994).abs() < 1e-9);
        assert!((2.0 * (s.r_mean + f.form_max) - 20.006).abs() < 1e-9);
        assert!(2.0 * s.r_max > 20.02);
        // with three lobes the bounds hold, but are not reached
        let f = build_one(0.0, 0.003, 0.010, 360).form.unwrap();
        assert!((f.form_max - f.form_min - 0.006).abs() < 1e-9, "{f:?}");
        // a third of a turn cannot separate centre and size: no form either
        let third: Vec<EdgeRow> = (0..50)
            .map(|i| row(i, 0.0, TAU / 150.0 * i as f64, 10.0))
            .collect();
        let p = build(
            &third,
            &sim(),
            &ProfileOptions::default(),
            None,
            Method::Fit,
        )
        .unwrap();
        assert_eq!(p.samples[0].form, None);
        assert!(!p.to_json().contains("form_min"));
    }

    /// Edges of a moving scan at 125 frames/s and one turn per 0.1 mm, of a hexagon
    /// `af` across flats whose corner stands at angle `corner`.
    fn hexagon_scan(rpm: f64, af: f64, corner: f64, both_edges: bool) -> Vec<EdgeRow> {
        let turns = rpm / 60.0 / 125.0;
        let radius = |t: f64| {
            let phi = (t - corner + TAU / 12.0).rem_euclid(TAU / 6.0) - TAU / 12.0;
            0.5 * af / (TAU / 12.0).cos() * phi.cos()
        };
        (0..600u64)
            .flat_map(|i| {
                let at = i as f64 * turns;
                let t = at * TAU;
                let mut v = vec![row(i, -6.0 + 0.1 * at, t, radius(t))];
                if both_edges {
                    v.push(row(i, -6.0 + 0.1 * at, t, -radius(t + TAU / 2.0)));
                }
                v
            })
            .collect()
    }

    #[test]
    fn a_hexagon_never_reads_as_round_without_a_flag() {
        // Reference: closed form. The silhouette of a convex polygon is its support
        // function, for a hexagon R·cos φ with φ from the nearest corner. 625/60/125 = 1/12
        // turn per frame; 15 deg off the corners every reading of a 17 mm hexagon is
        // R·cos 15° = 9.4803 mm, Ø18.96 (issue #153).
        let round = |s: &Sample| s.r_max - s.r_min < 0.020 && s.flags & !flags::INVALID_DATUM == 0;
        let off = 15f64.to_radians();
        for both in [false, true] {
            let rows = hexagon_scan(625.0, 17.0, off, both);
            let p = build(&rows, &sim(), &ProfileOptions::default(), None, Method::Fit).unwrap();
            for s in &p.samples {
                assert!((2.0 * s.r_mean - 18.9606).abs() < 1e-3, "{s:?}");
                assert!(s.r_max - s.r_min < 1e-9);
                assert!(s.flags & flags::COARSE_ANGLES != 0);
            }
            assert!(p.warnings.iter().any(|w| w.contains("up to 30 deg")));
        }
        // No speed and no place of the corners lets one through.
        for rpm in (200..=900).step_by(5) {
            for corner in [0.0, 5.0, 10.0, 15.0, 20.0, 30.0f64] {
                let rows = hexagon_scan(rpm as f64, 17.0, corner.to_radians(), false);
                let p =
                    build(&rows, &sim(), &ProfileOptions::default(), None, Method::Fit).unwrap();
                assert!(!p.samples.iter().any(round), "{rpm} /min, {corner} deg");
            }
        }
    }

    #[test]
    fn a_speed_that_moves_the_angles_on_is_not_flagged() {
        // Reference: three-gap theorem (Sos 1958): at 604 /min and 125 frames/s, 0.08053
        // turns per frame, 12 frames fall 12.1 deg short of a turn, so three turns leave no
        // gap over 15 deg. At 600 /min 25 frames make exactly 2 turns: gaps of 14.4 deg.
        for rpm in [604.0, 600.0, 300.0, 120.0] {
            let rows = hexagon_scan(rpm, 17.0, 0.0, false);
            let p = build(&rows, &sim(), &ProfileOptions::default(), None, Method::Fit).unwrap();
            assert!(p
                .samples
                .iter()
                .all(|s| s.flags & flags::COARSE_ANGLES == 0));
            assert!(!p.warnings.iter().any(|w| w.contains("hexagon")));
        }
        // Without an encoder nothing is known about the angles: NO_RUNOUT_FIT says so.
        let mut rows = hexagon_scan(625.0, 17.0, 0.0, false);
        rows.iter_mut().for_each(|r| r.theta_rad = f64::NAN);
        let p = build(&rows, &sim(), &ProfileOptions::default(), None, Method::Fit).unwrap();
        let f = p.samples[5].flags;
        assert!(f & flags::NO_RUNOUT_FIT != 0 && f & flags::COARSE_ANGLES == 0);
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
        let p = build(&rows, &sim(), &ProfileOptions::default(), None, Method::Fit).unwrap();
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
    fn a_failed_reference_check_flags_one_edge_samples_only() {
        // Reference: docs/optics/reference-ring.md §4 (a jump flags the scan); two-edge
        // samples do not use the centerline. Drift term: mean of two readings d apart,
        // rectangular ±d/2, so u95 of the diameter is 2·2·d/(2√3) (GUM 4.3.7).
        let rows = |two: bool| -> Vec<EdgeRow> {
            (0..40)
                .flat_map(|k| {
                    let th = k as f64 * TAU / 40.0;
                    let mut v = vec![row(k, 0.0, th, 1.0)];
                    if two {
                        v.push(row(k, 0.0, th, -1.0));
                    }
                    v
                })
                .collect()
        };
        let info = EdgesInfo {
            datum_drift_um: Some(-1.5),
            datum_invalid: Some("axis moved".into()),
            ..sim()
        };
        let o = ProfileOptions::default();
        let one = build(&rows(false), &info, &o, None, Method::Fit).unwrap();
        let two = build(&rows(true), &info, &o, None, Method::Fit).unwrap();
        assert!((one.samples[0].u95_um - 2.0 * 1.5 / 3f64.sqrt()).abs() < 1e-6);
        assert!(two.samples[0].u95_um < 1e-6);
        assert!(one.warnings.iter().any(|w| w.ends_with("axis moved")));
        assert!(one.samples[0].flags & flags::INVALID_DATUM != 0);
    }

    #[test]
    fn lost_z_counts_flag_every_sample() {
        // Reference: docs/formats/edges-v1.md, `z_invalid` and flag 128. Nothing else may change.
        let rows: Vec<EdgeRow> = (0..80)
            .map(|k| row(k, -5.0 + (k / 40) as f64, k as f64 * TAU / 40.0, 10.0))
            .collect();
        let info = EdgesInfo {
            z_invalid: Some("counts lost".into()),
            ..sim()
        };
        let o = ProfileOptions::default();
        let good = build(&rows, &sim(), &o, None, Method::Fit).unwrap();
        let mut bad = build(&rows, &info, &o, None, Method::Fit).unwrap();
        assert_eq!(bad.samples.len(), 2);
        assert!(bad.warnings.iter().any(|w| w.ends_with("counts lost")));
        for s in &mut bad.samples {
            assert!(s.flags & flags::Z_INVALID != 0);
            s.flags &= !flags::Z_INVALID;
        }
        assert_eq!(bad.samples, good.samples);
    }

    #[test]
    fn frames_without_position_are_left_out() {
        // Reference: closed form as above: a cylinder R = 10 mm at z = −5; two frames of it
        // whose aux row was lost must neither appear at another Z nor disturb this bin.
        let mut rows: Vec<EdgeRow> = (0..40)
            .map(|k| row(k, -5.0, k as f64 * TAU / 40.0, 10.0))
            .collect();
        let clean = build(&rows, &sim(), &ProfileOptions::default(), None, Method::Fit).unwrap();
        rows.push(row(40, f64::NAN, f64::NAN, 10.0));
        rows.push(row(41, -5.0, f64::NAN, 10.0));
        let p = build(&rows, &sim(), &ProfileOptions::default(), None, Method::Fit).unwrap();
        assert_eq!(p.samples, clean.samples);
        assert!(p.warnings.iter().any(|w| w.starts_with("2 of 42 frames")));
        assert!(build(
            &rows[40..41],
            &sim(),
            &ProfileOptions::default(),
            None,
            Method::Fit
        )
        .is_err());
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
        let p = build(&rows, &sim(), &ProfileOptions::default(), None, Method::Fit).unwrap();
        assert_eq!(p.samples.len(), 1);
        assert!((p.samples[0].r_mean - 1.0).abs() < 1e-12);
        assert_eq!(p.samples[0].datum, "two-edge");
        // Round trip of the JSON.
        let back = Profile::parse(&p.to_json()).unwrap();
        assert_eq!(back.samples[0].n, 40);
        assert_eq!(p.u95_excludes, ["datum-drift", "surface"]);
    }

    #[test]
    fn guideway_term_is_the_half_sine_bow_and_spares_two_edge_samples() {
        // Reference: closed form of a half-sine bow of height t over L: seen from its end
        // it moves by t·sin(πd/L), t/2 at d = L/6, t from d = L/2 on. Rectangular
        // distribution of that half-width: u = a/√3 (GUM, JCGM 100:2008, 4.3.7).
        let g = Guideway {
            straightness_um: 10.0,
            over_mm: 300.0,
            datum_z_mm: -10.0,
        };
        assert_eq!(g.bound_mm(-10.0), 0.0);
        for (z, b) in [
            (-60.0, 5e-3),
            (40.0, 5e-3),
            (-160.0, 10e-3),
            (-400.0, 10e-3),
        ] {
            assert!((g.bound_mm(z) - b).abs() < 1e-12, "{z}");
        }
        // Noise-free samples: u95 of the diameter is 2·2·u(X) = 4·5/√3 µm at z = −60.
        let rows: Vec<EdgeRow> = (0..40)
            .map(|k| row(k, -60.0, k as f64 * TAU / 40.0, 10.0))
            .collect();
        let o = ProfileOptions {
            guideway: Some((10.0, 300.0)),
            datum_z_mm: Some(-10.0),
            ..Default::default()
        };
        let p = build(&rows, &sim(), &o, None, Method::Fit).unwrap();
        assert!((p.samples[0].u95_um - 20.0 / 3f64.sqrt()).abs() < 1e-6);
        assert_eq!(p.guideway, Some(g));
        assert!(!p.u95_excludes.iter().any(|e| e == excludes::GUIDEWAY));
        // Both edges in view: X_c cancels, so does the slide.
        let two: Vec<EdgeRow> = (0..40)
            .flat_map(|k| {
                let th = k as f64 * TAU / 40.0;
                [row(k, -60.0, th, -1.0), row(k, -60.0, th, 1.0)]
            })
            .collect();
        let p = build(&two, &sim(), &o, None, Method::Fit).unwrap();
        assert!(p.samples[0].u95_um < 1e-6);
        // Without the term the profile says so; without a datum Z it is refused.
        let p = build(&rows, &sim(), &ProfileOptions::default(), None, Method::Fit).unwrap();
        assert_eq!(p.u95_excludes[0], excludes::GUIDEWAY);
        let no_z = ProfileOptions {
            datum_z_mm: None,
            ..o
        };
        assert!(build(&rows, &sim(), &no_z, None, Method::Fit).is_err());
        // A re-zero recorded in the edges file supplies the Z.
        let info = EdgesInfo {
            datum_z_mm: Some(-60.0),
            ..sim()
        };
        let p = build(&rows, &info, &no_z, None, Method::Fit).unwrap();
        assert!(p.samples[0].u95_um < 1e-6);
    }

    #[test]
    fn turned_surface_offset_is_the_peak_to_mean_line_distance() {
        // Reference: closed form of the parabolic feed mark y = t² (kinematic profile of
        // turning, Rt = f²/(8r)): Ra and the mean line integrated numerically here from
        // their definitions (ISO 21920-2: arithmetic mean of |y − mean|).
        let n = 200_000;
        let y: Vec<f64> = (0..n)
            .map(|i| ((i as f64 + 0.5) / n as f64 * 2.0 - 1.0).powi(2))
            .collect();
        let mean = y.iter().sum::<f64>() / n as f64;
        let ra = y.iter().map(|v| (v - mean).abs()).sum::<f64>() / n as f64;
        let s = Surface::turned(ra);
        assert!((s.contact_minus_optical_um - 2.0 * (1.0 - mean)).abs() < 1e-6);
        // The offset is reported, never applied.
        let rows: Vec<EdgeRow> = (0..40)
            .map(|k| row(k, 0.0, k as f64 * TAU / 40.0, 10.0))
            .collect();
        let o = ProfileOptions {
            surface_ra_um: Some(1.6),
            ..Default::default()
        };
        let p = build(&rows, &sim(), &o, None, Method::Fit).unwrap();
        assert!((p.samples[0].r_mean - 10.0).abs() < 1e-9);
        assert_eq!(p.surface, Some(Surface::turned(1.6)));
        assert!(p.u95_excludes.iter().any(|e| e == excludes::SURFACE));
    }

    #[test]
    fn simulated_origin_reaches_the_profile() {
        // Reference: CLAUDE.md "Honesty in results" (simulated results are never presented
        // as measured) and docs/formats/edges-v1.md `source` (issue #84). No outside
        // reference: regression test.
        let rows = [row(0, 0.0, 0.0, 10.0)];
        let of = |s: Source| {
            let info = EdgesInfo::new(s);
            build(&rows, &info, &ProfileOptions::default(), None, Method::Fit).unwrap()
        };
        let p = of(Source::Sim);
        assert_eq!(p.source, Source::Sim);
        assert!(p.warnings.iter().any(|w| w.contains("simulated")));
        let p = of(Source::Sensor);
        assert_eq!(p.source, Source::Sensor);
        assert!(!p.warnings.iter().any(|w| w.contains("simulated")));
        let (sim, sensor) = (Source::Sim, Source::Sensor);
        assert_eq!((sensor.with(sim), sim.with(sensor)), (sim, sim));
        assert_eq!(sensor.with(sensor), sensor);
    }

    #[test]
    fn the_example_of_the_format_is_a_whole_file() {
        // Reference: docs/formats/edges-v1.md, the example others write their readers from.
        let doc = include_str!("../../../docs/formats/edges-v1.md");
        let start = doc
            .find("{\n  \"format\": \"intuiscan-profile-v1\"")
            .unwrap();
        let text = doc[start..].split("\n```").next().unwrap();
        let p = Profile::parse(text).unwrap();
        let written: serde_json::Value = serde_json::from_str(&p.to_json()).unwrap();
        let example: serde_json::Value = serde_json::from_str(text).unwrap();
        assert_eq!(written, example);
    }

    #[test]
    fn a_profile_that_leaves_something_out_is_refused() {
        // Reference: docs/formats/edges-v1.md (profile-v1 table): only the keys marked "or
        // absent" may be missing.
        let doc = include_str!("../../../docs/formats/edges-v1.md");
        let rows: Vec<EdgeRow> = (0..8).map(|k| row(k, 0.0, 0.0, 10.0)).collect();
        let p = build(&rows, &sim(), &ProfileOptions::default(), None, Method::Fit).unwrap();
        let good: serde_json::Value = serde_json::from_str(&p.to_json()).unwrap();
        assert!(Profile::parse(&good.to_string()).is_ok());
        for key in good.as_object().unwrap().keys() {
            let line = doc
                .lines()
                .find(|l| l.starts_with('|') && l.contains(&format!("`{key}`")))
                .unwrap();
            assert!(!line.contains("or absent"), "{line}");
            let mut bad = good.clone();
            bad.as_object_mut().unwrap().remove(key);
            let e = Profile::parse(&bad.to_string()).unwrap_err();
            assert!(e.contains(&format!("`{key}`")), "{key}: {e}");
        }
        let mut bad = good.clone();
        bad["axail"] = 1.into();
        assert!(Profile::parse(&bad.to_string())
            .unwrap_err()
            .contains("`axail`"));
    }

    #[test]
    fn every_profile_key_is_documented() {
        // Reference: docs/formats/edges-v1.md (profile-v1 tables), as for calib-v1 (#17).
        let doc = include_str!("../../../docs/formats/edges-v1.md");
        let o = ProfileOptions {
            guideway: Some((10.0, 300.0)),
            datum_z_mm: Some(0.0),
            surface_ra_um: Some(1.6),
            axial: AxialOptions {
                slice_mm: None,
                z_scale: Some((10.0, 300.0)),
                part_temp_k: Some(2.0),
            },
            ..Default::default()
        };
        let info = EdgesInfo {
            z_range_mm: Some((0.0, 1.0)),
            ..sim()
        };
        let mut rows: Vec<EdgeRow> = (0..8).map(|k| row(k, 0.0, 0.0, 10.0)).collect();
        rows.extend((8..16).map(|k| row(k, 0.1, 0.0, 9.0)));
        let p = build(&rows, &info, &o, None, Method::Fit).unwrap();
        let j: serde_json::Value = serde_json::from_str(&p.to_json()).unwrap();
        for v in [
            &j,
            &j["samples"][0],
            &j["shoulders"][0],
            &j["guideway"],
            &j["surface"],
            &j["axial"],
            &j["faces"][0],
        ] {
            for k in v.as_object().unwrap().keys() {
                assert!(doc.contains(&format!("`{k}`")), "edges-v1.md lacks `{k}`");
            }
        }
        for e in [
            excludes::GUIDEWAY,
            excludes::DATUM_DRIFT,
            excludes::SURFACE,
            faces::excludes::BEAM_TILT,
            faces::excludes::Z_SCALE,
            faces::excludes::TEMPERATURE,
        ] {
            assert!(doc.contains(&format!("`{e}`")), "edges-v1.md lacks `{e}`");
        }
    }
}
