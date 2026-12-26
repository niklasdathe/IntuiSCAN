//! Photon transfer: conversion gain, read noise and full well of the sensor from flat
//! captures at several exposures (`intuiscan ptc`, `docs/formats/ptc-v1.md`, issue #13).
//!
//! Method of EMVA 1288 (Release 4.0 Linear, 2.4 and 6.6): with `μ` the mean
//! and `σ²` the temporal variance of the output in counts (DN),
//!
//! ```text
//! σ²_y − σ²_dark = K (μ_y − μ_dark)          K system gain, DN per electron (eq. 15)
//! ```
//!
//! `K` is the slope of that line up to 70 % of saturation (6.6). Saturation is taken as the exposure
//! where the variance peaks: a full pixel stops fluctuating. That is **not** the standard's
//! rule, which looks for the first 0.1 to 0.2 % of pixels at the converter's end (6.6): here
//! the pixel fills up before the converter does. The saturation capacity
//! (full well) is `(μ_sat − μ_dark) / K`, the read noise `sqrt(σ²_dark − 1/12) / K`
//! with 1/12 DN² of quantisation noise.

use crate::math::lstsq;
use crate::preprocess::light;
use crate::raw::{combine_sources, Capture};
use serde::{Deserialize, Serialize};

pub const PTC_FORMAT: &str = "intuiscan-ptc-v1";
/// The gain and linearity fits use signals up to this fraction of saturation (EMVA 1288 R4.0,
/// 6.6; there the linearity fit goes on to 95 %, 6.9).
pub const FIT_MAX: f64 = 0.7;
/// The linearity fit starts at this fraction of saturation (EMVA 1288 R4.0, 6.9).
pub const LIN_MIN: f64 = 0.05;
/// A flat this far (relative) outside the exposures of the dark captures still counts as inside.
const EXPOSURE_TOL: f64 = 0.05;

/// One exposure of the flat series.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Level {
    pub exposure_us: f64,
    pub frames: usize,
    /// μ_y − μ_dark, counts.
    pub signal_dn: f64,
    /// σ²_y − σ²_dark, counts².
    pub variance_dn2: f64,
    /// σ²_y, counts².
    pub variance_total_dn2: f64,
    /// Used for the gain.
    pub in_fit: bool,
}

/// `ptc-v1` result.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Ptc {
    pub format: String,
    /// `sim` or `sensor`, as in raw-v1.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source: Option<String>,
    /// System gain K, counts per electron, and its standard uncertainty.
    pub gain_dn_per_e: f64,
    pub u_gain_dn_per_e: f64,
    pub read_noise_e: f64,
    /// Signal at saturation, counts; the largest signal seen when `saturated` is false.
    pub saturation_dn: f64,
    /// Full well, electrons; a lower bound when `saturated` is false.
    pub full_well_e: f64,
    pub u_full_well_e: f64,
    /// The series reaches past the variance peak.
    pub saturated: bool,
    /// Signal the output stops at with every pixel full, electrons: closer to the full well
    /// of the mean pixel than `full_well_e`, because with uneven light the first pixels
    /// fill, and lower the variance, before the mean one. Absent when the series does not
    /// reach it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub plateau_e: Option<f64>,
    /// Largest deviation of the signal from a straight line in exposure between 5 % and
    /// 70 % of saturation, in % of the fitted value; absent with fewer than 3 levels.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub linearity_error_pct: Option<f64>,
    pub levels: Vec<Level>,
    pub warnings: Vec<String>,
}

impl Ptc {
    pub fn to_json(&self) -> String {
        serde_json::to_string_pretty(self).expect("ptc serialises")
    }
}

struct Stat {
    exposure_us: f64,
    frames: usize,
    mean: f64,
    var: f64,
}

/// Mean signal and temporal variance of a pixel. The variance is that of frame pairs with
/// the mean difference of the pair removed (EMVA 1288 R4.0, 2.5, eq. 18: σ² = ½·mean((y_A − y_B)²) −
/// ½·(μ_A − μ_B)²), so that fixed pattern, lamp drift and the noise of the optical-black
/// clamp, which moves a whole frame, do not count as pixel noise.
fn mean_var(c: &Capture) -> Option<(f64, f64)> {
    if c.frames.len() < 2 {
        return None;
    }
    let (mut mean, mut var, mut pairs) = (0.0, 0.0, 0.0);
    for p in c.frames.as_chunks::<2>().0 {
        let (a, b) = (light(&c.meta, &p[0]), light(&c.meta, &p[1]));
        let n = a.len() as f64;
        let (mut s, mut d, mut d2) = (0.0, 0.0, 0.0);
        for (x, y) in a.iter().zip(&b) {
            s += x + y;
            d += x - y;
            d2 += (x - y) * (x - y);
        }
        mean += s / (2.0 * n);
        var += (d2 / n - (d / n) * (d / n)) / 2.0;
        pairs += 1.0;
    }
    Some((mean / pairs, var / pairs))
}

fn stat(c: &Capture, what: &str) -> Result<Stat, String> {
    let n = c.frames.len();
    let (mean, var) = mean_var(c).ok_or(format!("{what}: needs 2 frames or more"))?;
    let e0 = c.aux.first().map_or(f64::NAN, |a| a.exposure_us);
    if !(e0 > 0.0 && c.aux.iter().all(|a| (a.exposure_us - e0).abs() < 1e-6 * e0)) {
        return Err(format!(
            "{what}: every frame needs the same exposure_us > 0"
        ));
    }
    Ok(Stat {
        exposure_us: e0,
        frames: n,
        mean,
        var,
    })
}

/// Dark mean and variance at an exposure, interpolated between the dark captures (dark
/// current is linear in time), and whether the captures (sorted by exposure) span it.
fn dark_at(dark: &[Stat], t: f64) -> (f64, f64, bool) {
    let (a, b) = (&dark[0], &dark[dark.len() - 1]);
    let inside =
        t > a.exposure_us * (1.0 - EXPOSURE_TOL) && t < b.exposure_us * (1.0 + EXPOSURE_TOL);
    match dark
        .windows(2)
        .find(|w| (w[0].exposure_us..=w[1].exposure_us).contains(&t))
    {
        Some([p, q]) if q.exposure_us > p.exposure_us => {
            let k = (t - p.exposure_us) / (q.exposure_us - p.exposure_us);
            (
                p.mean + k * (q.mean - p.mean),
                p.var + k * (q.var - p.var),
                inside,
            )
        }
        _ => {
            let e = if t < a.exposure_us { a } else { b };
            (e.mean, e.var, inside)
        }
    }
}

/// Index of the variance peak when the curve has passed it: every later level lies
/// clearly (10 %) below. `None` while the variance still rises.
fn saturation_index(levels: &[Level]) -> Option<usize> {
    let (i, peak) = levels
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.variance_dn2.total_cmp(&b.1.variance_dn2))?;
    let after = &levels[i + 1..];
    (!after.is_empty()
        && after
            .iter()
            .all(|l| l.variance_dn2 < 0.9 * peak.variance_dn2))
    .then_some(i)
}

/// Evaluate a series. `darks`: LED-off captures, best one per exposure; the nearest
/// exposure is taken for each flat.
pub fn analyse(darks: &[Capture], flats: &[Capture]) -> Result<Ptc, String> {
    let m0 = &flats.first().ok_or("ptc: no flat capture")?.meta;
    for c in darks.iter().chain(flats) {
        let m = &c.meta;
        if (m.active_first, m.active_count, m.adc_bits, &m.polarity)
            != (m0.active_first, m0.active_count, m0.adc_bits, &m0.polarity)
        {
            return Err("ptc: the captures come from different sensor layouts".into());
        }
    }
    let mut warnings = Vec::new();
    let mut dark: Vec<Stat> = darks
        .iter()
        .enumerate()
        .map(|(i, c)| stat(c, &format!("dark {}", i + 1)))
        .collect::<Result<_, _>>()?;
    if dark.is_empty() {
        return Err("ptc: a dark capture is needed".into());
    }
    dark.sort_by(|a, b| a.exposure_us.total_cmp(&b.exposure_us));
    let mut far = false;
    let mut levels = Vec::new();
    for (i, c) in flats.iter().enumerate() {
        let f = stat(c, &format!("flat {}", i + 1))?;
        let (d_mean, d_var, inside) = dark_at(&dark, f.exposure_us);
        far |= !inside;
        levels.push(Level {
            exposure_us: f.exposure_us,
            frames: f.frames,
            signal_dn: f.mean - d_mean,
            variance_dn2: f.var - d_var,
            variance_total_dn2: f.var,
            in_fit: false,
        });
    }
    if far {
        warnings.push(
            "the dark captures do not span the exposures of the flats: the dark signal is not fully removed"
                .into(),
        );
    }
    levels.sort_by(|a, b| a.signal_dn.total_cmp(&b.signal_dn));
    let sat = saturation_index(&levels);
    let i_sat = sat.unwrap_or(levels.len() - 1);
    let sat_dn = levels[i_sat].signal_dn;
    if sat.is_none() {
        warnings.push(
            "the series does not reach saturation: the full well is a lower bound, add longer exposures"
                .into(),
        );
    } else if i_sat > 0 && levels[i_sat - 1].signal_dn < 0.9 * sat_dn {
        warnings.push("exposures near saturation are more than 10 % apart".into());
    }
    for l in &mut levels[..=i_sat] {
        l.in_fit = l.signal_dn > 0.0 && l.variance_dn2 > 0.0 && l.signal_dn <= FIT_MAX * sat_dn;
    }
    let fit: Vec<&Level> = levels.iter().filter(|l| l.in_fit).collect();
    if fit.len() < 3 {
        return Err(format!(
            "ptc: {} levels up to {:.0} % of saturation, 3 or more are needed",
            fit.len(),
            FIT_MAX * 100.0
        ));
    }
    // Line through the origin (the dark point is already subtracted). A variance estimate
    // has the same relative scatter at every level, hence weights 1/σ²_y.
    let a: Vec<f64> = fit
        .iter()
        .map(|l| l.signal_dn / l.variance_total_dn2)
        .collect();
    let b: Vec<f64> = fit
        .iter()
        .map(|l| l.variance_dn2 / l.variance_total_dn2)
        .collect();
    let r = lstsq(&a, &b, fit.len(), 1).ok_or("ptc: gain fit failed")?;
    let gain = r.x[0];
    let u_gain = (r.cov[0] * r.rss / (fit.len() - 1) as f64).sqrt();

    let var_dark = dark[0].var;
    let read = (var_dark - 1.0 / 12.0).max(0.0).sqrt() / gain;

    // Linearity: signal = a + b·exposure over 5…70 % of saturation, relative weights.
    let lin: Vec<&&Level> = fit
        .iter()
        .filter(|l| l.signal_dn >= LIN_MIN * sat_dn)
        .collect();
    let mut linearity = None;
    if lin.len() >= 3 {
        let mut a = Vec::new();
        for l in &lin {
            a.extend([1.0 / l.signal_dn, l.exposure_us / l.signal_dn]);
        }
        if let Some(q) = lstsq(&a, &vec![1.0; lin.len()], lin.len(), 2) {
            linearity = lin
                .iter()
                .map(|l| {
                    let y = q.x[0] + q.x[1] * l.exposure_us;
                    ((l.signal_dn - y) / y).abs() * 100.0
                })
                .max_by(f64::total_cmp);
        }
    }
    let full = sat_dn / gain;
    let last = &levels[levels.len() - 1];
    let plateau = (sat.is_some() && last.variance_dn2 < 0.05 * levels[i_sat].variance_dn2)
        .then_some(last.signal_dn / gain);
    Ok(Ptc {
        format: PTC_FORMAT.into(),
        source: combine_sources(darks.iter().chain(flats).map(|c| c.meta.source())),
        gain_dn_per_e: gain,
        u_gain_dn_per_e: u_gain,
        read_noise_e: read,
        saturation_dn: sat_dn,
        full_well_e: full,
        u_full_well_e: full * u_gain / gain,
        saturated: sat.is_some(),
        plateau_e: plateau,
        linearity_error_pct: linearity,
        levels,
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::SplitMix64;
    use crate::raw::{AuxRow, Meta, TCD1304_ACTIVE, TCD1304_ACTIVE_FIRST, TCD1304_ELEMENTS};

    /// Sensor with the linear model of EMVA 1288: Poisson electrons, Gaussian read noise,
    /// a hard full well, 3 % PRNU, inverted 12-bit output.
    struct Cam {
        k: f64,
        read_e: f64,
        full: f64,
        e_per_us: f64,
    }

    fn capture(c: &Cam, lit: bool, t_us: f64, n: usize, rng: &mut SplitMix64) -> Capture {
        let mut g = SplitMix64(99);
        let prnu: Vec<f64> = (0..TCD1304_ACTIVE)
            .map(|_| 1.0 + 0.03 * g.normal())
            .collect();
        let frames = (0..n)
            .map(|_| {
                (0..TCD1304_ELEMENTS)
                    .map(|i| {
                        let a = i.wrapping_sub(TCD1304_ACTIVE_FIRST);
                        let mu = if lit && a < TCD1304_ACTIVE {
                            c.e_per_us * t_us * prnu[a]
                        } else {
                            0.0
                        };
                        let e = rng.poisson(mu).min(c.full) + c.read_e * rng.normal();
                        (3100.0 - c.k * e).round().clamp(0.0, 4095.0) as u16
                    })
                    .collect()
            })
            .collect();
        let aux = (0..n)
            .map(|i| AuxRow {
                frame: i as u64,
                exposure_us: t_us,
                ..Default::default()
            })
            .collect();
        Capture {
            meta: Meta::tcd1304("sim"),
            frames,
            aux,
        }
    }

    const CAM: Cam = Cam {
        k: 745.0 / 100_000.0,
        read_e: 170.0,
        full: 100_000.0,
        e_per_us: 1000.0,
    };

    fn series(top: f64) -> Result<Ptc, String> {
        let mut rng = SplitMix64(13);
        let ts: Vec<f64> = [0.05, 0.1, 0.2, 0.3, 0.45, 0.6, 0.75, 0.85, 0.92, 1.1, 1.3]
            .iter()
            .filter(|f| **f <= top)
            .map(|f| f * 100.0)
            .collect();
        let dark = capture(&CAM, false, 10.0, 40, &mut rng);
        let flats: Vec<Capture> = ts
            .iter()
            .map(|t| capture(&CAM, true, *t, 20, &mut rng))
            .collect();
        analyse(&[dark], &flats)
    }

    // Reference: photon transfer, EMVA 1288 linear camera model (σ² = σ²_dark + K·μ) with
    // Poisson light; the expected gain, read noise and full well are the model's inputs.
    #[test]
    fn recovers_the_gain_read_noise_and_full_well_of_the_linear_camera_model() {
        let p = series(9.0).unwrap();
        assert!(p.saturated, "{:?}", p.levels);
        assert!((p.gain_dn_per_e / CAM.k - 1.0).abs() < 0.02, "{p:?}");
        assert!((p.gain_dn_per_e - CAM.k).abs() < 4.0 * p.u_gain_dn_per_e.max(0.002 * CAM.k));
        assert!((p.read_noise_e / CAM.read_e - 1.0).abs() < 0.05, "{p:?}");
        // The level just below saturation is at 92 %, so the peak is found within 10 %.
        assert!((p.full_well_e / CAM.full - 1.0).abs() < 0.10, "{p:?}");
        // All pixels full: the plateau is the full well itself.
        assert!(
            (p.plateau_e.unwrap() / CAM.full - 1.0).abs() < 0.02,
            "{p:?}"
        );
        assert!(p.linearity_error_pct.unwrap() < 0.5, "{p:?}");
        assert_eq!(p.source.as_deref(), Some("sim"));
    }

    // Reference: Poisson light, a full pixel stops fluctuating (EMVA 1288 R4.0 finds
    // saturation at the converter's end instead); a series that stops
    // below it can only bound the capacity from below.
    #[test]
    fn a_series_below_saturation_gives_a_lower_bound() {
        let p = series(0.8).unwrap();
        assert!(!p.saturated);
        assert!(p.full_well_e < CAM.full);
        assert_eq!(p.plateau_e, None);
        assert!(
            p.warnings.iter().any(|w| w.contains("lower bound")),
            "{p:?}"
        );
    }

    // Reference: docs/formats/ptc-v1.md, every key written is documented (as for #17).
    #[test]
    fn every_ptc_key_is_documented() {
        let doc = include_str!("../../../docs/formats/ptc-v1.md");
        let j: serde_json::Value = serde_json::from_str(&series(9.0).unwrap().to_json()).unwrap();
        for v in [&j, &j["levels"][0]] {
            for k in v.as_object().unwrap().keys() {
                assert!(doc.contains(&format!("`{k}`")), "ptc-v1.md lacks `{k}`");
            }
        }
    }

    // No outside reference: regression test of the input checks.
    #[test]
    fn refuses_too_few_levels_and_a_missing_dark() {
        assert!(series(0.1).is_err());
        let mut rng = SplitMix64(1);
        let f = capture(&CAM, true, 20.0, 2, &mut rng);
        assert!(analyse(&[], &[f]).is_err());
    }
}
