//! Roundness of a part without the error motion of the spindle that turns it (issue #213).
//!
//! The part is measured in the lathe's own spindle. One section therefore reads, at the
//! spindle angle θ,
//!
//! ```text
//! m(θ) = P(θ − α) + S(θ) + eccentricity
//! ```
//!
//! with `P` the part, `α` how far the part is turned in the chuck, and `S` the error motion
//! the spindle repeats every turn. One reading cannot tell `P` from `S`. Readings with the
//! part at several α can (multi-step error separation, a known method for roundness
//! instruments; the derivation here is our own). For k undulations per revolution, with
//! complex amplitudes and `w_j = exp(−i·k·α_j)`:
//!
//! ```text
//! m_j = P·w_j + S     →     P = Σ (w_j − w̄)*·(m_j − m̄) / Σ |w_j − w̄|²,   S = m̄ − P·w̄
//! ```
//!
//! (least squares). A k for which all `w_j` are nearly equal cannot be separated. **Turning
//! the part by 180° once leaves every even k open, the oval included**; steps of 120° leave
//! 3, 6, 9… open, the marks of a three-jaw chuck. The angles 0°, 20° and 320° separate all
//! of 2 to 15. k = 1 is the eccentricity of the clamping and belongs to neither.
//!
//! What the jaws do to the part stays with the jaws, so it is found in `S`.

use crate::raw::Source;
use crate::reference::{Reading, Series, MAX_HARMONIC};
use core::f64::consts::TAU;
use serde::{Deserialize, Serialize};

pub const ROUNDNESS_FORMAT: &str = "intuiscan-roundness-v1";
/// Below this share of 1 − |w̄|² a harmonic counts as not separable: its noise would grow
/// more than √10-fold against a perfect set of angles. This module's choice.
const MIN_SHARE: f64 = 0.1;
/// Angles that separate k = 2…15 well with three readings (degrees); the best on a 5° grid.
pub const GOOD_ANGLES_DEG: [f64; 3] = [0.0, 20.0, 320.0];

/// roundness-v1.json (`docs/formats/roundness-v1.md`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Roundness {
    pub format: String,
    pub calibration: String,
    pub method: String,
    pub source: Source,
    pub z_mm: f64,
    /// Mean radius over all readings (mm).
    pub r_mean: f64,
    /// How far the part was turned in the chuck for each reading.
    pub turned_deg: Vec<f64>,
    /// Peak-to-valley height of the part about its least-squares circle (µm).
    pub part_um: f64,
    /// The same of the spindle's repeating error motion (µm).
    pub spindle_um: f64,
    /// The same of every single reading, part and spindle together (µm).
    pub reading_um: Vec<f64>,
    /// Standard uncertainty (k = 1, µm) of one point of the part's curve.
    pub u_part_um: f64,
    /// RMS of what the model leaves over (µm), with three readings or more: a spindle that
    /// does not repeat, a wrong angle, a part that the jaws bend differently.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub misfit_um: Option<f64>,
    /// Undulations per revolution that these angles cannot separate. They are in neither
    /// `part` nor `spindle`.
    pub not_separated: Vec<usize>,
    /// Curves over the part's own angle and over the spindle angle, without k = 1.
    pub part: Series,
    pub spindle: Series,
    pub warnings: Vec<String>,
}

impl Roundness {
    pub fn to_json(&self) -> String {
        serde_json::to_string_pretty(self).expect("roundness serialises")
    }
}

/// Peak-to-valley height (mm) of `s` for k ≥ 2, on a 0.5° grid.
fn height(s: &Series) -> f64 {
    let mut s = s.clone();
    if let (Some(c), Some(d)) = (s.cos_mm.first_mut(), s.sin_mm.first_mut()) {
        (*c, *d) = (0.0, 0.0);
    }
    let (lo, hi) = (0..720)
        .map(|i| s.runout_at(i as f64 * TAU / 720.0))
        .fold((f64::MAX, f64::MIN), |(a, b), v| (a.min(v), b.max(v)));
    hi - lo
}

/// Separate part and spindle. `turned_deg[j]`: how far the part was turned in the chuck for
/// reading j (degrees). Positive is against the rotation: the scanner then sees a mark on the
/// part at a larger spindle angle. `source` says where the
/// readings come from.
pub fn separate(
    readings: &[Reading],
    turned_deg: &[f64],
    source: Source,
) -> Result<Roundness, String> {
    let n = readings.len();
    if n < 2 || n != turned_deg.len() {
        return Err(format!(
            "roundness: {n} readings and {} angles; two or more of each are needed",
            turned_deg.len()
        ));
    }
    if turned_deg.iter().any(|a| !a.is_finite()) {
        return Err("roundness: bad angle".into());
    }
    let z_mm = readings.iter().map(|r| r.z_mm).sum::<f64>() / n as f64;
    if let Some(r) = readings.iter().find(|r| (r.z_mm - z_mm).abs() > 0.5) {
        return Err(format!(
            "roundness: the readings are at different Z ({:.2} and {z_mm:.2} mm)",
            r.z_mm
        ));
    }
    let kmax = readings
        .iter()
        .map(|r| r.x.cos_mm.len())
        .min()
        .unwrap_or(0)
        .min(MAX_HARMONIC);
    if kmax < 2 {
        return Err("roundness: too few angles per turn to see an oval".into());
    }
    let mut part = Series {
        mean_mm: 0.0,
        cos_mm: vec![0.0; kmax],
        sin_mm: vec![0.0; kmax],
    };
    let mut spindle = part.clone();
    let mut not_separated = Vec::new();
    // variance of a cos or sin amplitude of one reading
    let var = readings
        .iter()
        .map(|r| 2.0 * r.rms_mm * r.rms_mm / r.n.max(1) as f64)
        .sum::<f64>()
        / n as f64;
    let (mut u2, mut rest, mut dof) = (0.0, 0.0, 0);
    for k in 2..=kmax {
        // a·cos kθ + b·sin kθ = Re (a − ib)·e^{ikθ}
        let m: Vec<(f64, f64)> = readings
            .iter()
            .map(|r| (r.x.cos_mm[k - 1], -r.x.sin_mm[k - 1]))
            .collect();
        let w: Vec<(f64, f64)> = turned_deg
            .iter()
            .map(|a| {
                let (s, c) = (-(k as f64) * a.to_radians()).sin_cos();
                (c, s)
            })
            .collect();
        let mean = |v: &[(f64, f64)]| {
            let s = v.iter().fold((0.0, 0.0), |s, x| (s.0 + x.0, s.1 + x.1));
            (s.0 / n as f64, s.1 / n as f64)
        };
        let (mm, wm) = (mean(&m), mean(&w));
        let d = n as f64 * (1.0 - wm.0 * wm.0 - wm.1 * wm.1);
        if d < MIN_SHARE * n as f64 {
            not_separated.push(k);
            continue;
        }
        let mut p = (0.0, 0.0);
        for (m, w) in m.iter().zip(&w) {
            let (a, b) = (w.0 - wm.0, w.1 - wm.1);
            let (c, e) = (m.0 - mm.0, m.1 - mm.1);
            p.0 += (a * c + b * e) / d;
            p.1 += (a * e - b * c) / d;
        }
        let s = (
            mm.0 - (p.0 * wm.0 - p.1 * wm.1),
            mm.1 - (p.0 * wm.1 + p.1 * wm.0),
        );
        for (m, w) in m.iter().zip(&w) {
            let r = (
                m.0 - s.0 - (p.0 * w.0 - p.1 * w.1),
                m.1 - s.1 - (p.0 * w.1 + p.1 * w.0),
            );
            rest += r.0 * r.0 + r.1 * r.1;
        }
        dof += 2 * (n - 2);
        u2 += 1.0 / d;
        (part.cos_mm[k - 1], part.sin_mm[k - 1]) = (p.0, -p.1);
        (spindle.cos_mm[k - 1], spindle.sin_mm[k - 1]) = (s.0, -s.1);
    }
    if u2 == 0.0 {
        return Err(
            "roundness: these angles separate nothing; turn the part by 20 and 320 deg".into(),
        );
    }
    let amp = (dof > 0).then_some(rest / dof as f64);
    let mut warnings = Vec::new();
    if !not_separated.is_empty() {
        warnings.push(format!(
            "{not_separated:?} undulations per turn cannot be separated with these angles and are left out; \
             0, 20 and 320 deg separate all of 2 to 15"
        ));
    }
    // more scatter than the noise of the frames explains (a factor 3 in the amplitude)
    if let Some(a) = amp.filter(|a| *a > 9.0 * var && a.sqrt() > 0.1e-3) {
        warnings.push(format!(
            "the readings do not fit together ({:.2} um per undulation): wrong angles, a spindle \
             that does not repeat, or jaws that bend the part differently",
            1e3 * a.sqrt()
        ));
    }
    Ok(Roundness {
        format: ROUNDNESS_FORMAT.into(),
        calibration: String::new(),
        method: String::new(),
        source,
        z_mm,
        r_mean: readings.iter().map(|r| r.x.mean_mm).sum::<f64>() / n as f64,
        turned_deg: turned_deg.to_vec(),
        part_um: 1e3 * height(&part),
        spindle_um: 1e3 * height(&spindle),
        reading_um: readings.iter().map(|r| 1e3 * height(&r.x)).collect(),
        u_part_um: 1e3 * (u2 * var.max(amp.unwrap_or(0.0))).sqrt(),
        misfit_um: amp.map(|a| 1e3 * a.sqrt()),
        not_separated,
        part,
        spindle,
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn part(t: f64) -> f64 {
        0.002 * (2.0 * t + 0.3).cos() + 0.001 * (3.0 * t).sin() + 0.0004 * (7.0 * t - 1.0).cos()
    }
    fn spindle(t: f64) -> f64 {
        0.0011 * (2.0 * t - 0.8).cos() + 0.0006 * (3.0 * t + 2.0).cos() + 0.0002 * (9.0 * t).sin()
    }

    /// m(θ) = P(θ − α) + S(θ) + eccentricity, as Fourier sums on 360 angles (exact there).
    fn read(alpha: f64, ecc: f64) -> Reading {
        let n = 360;
        let t = |i: usize| i as f64 * TAU / n as f64;
        let x: Vec<f64> = (0..n)
            .map(|i| part(t(i) - alpha.to_radians()) + spindle(t(i)) + ecc * t(i).cos())
            .collect();
        let sum = |k: usize, f: fn(f64) -> f64| {
            (0..n).map(|i| x[i] * f(k as f64 * t(i))).sum::<f64>() * 2.0 / n as f64
        };
        Reading {
            x: Series {
                mean_mm: 10.0,
                cos_mm: (1..=15).map(|k| sum(k, f64::cos)).collect(),
                sin_mm: (1..=15).map(|k| sum(k, f64::sin)).collect(),
            },
            z_mm: -20.0,
            n,
            outliers: 0,
            rms_mm: 0.4e-3,
            extrapolated: false,
        }
    }

    // Reference: closed form, m(θ) = P(θ − α) + S(θ): the given part and spindle come back,
    // whatever the eccentricity of each clamping.
    #[test]
    fn part_and_spindle_come_back() {
        let a = GOOD_ANGLES_DEG;
        let r: Vec<Reading> = a
            .iter()
            .zip([0.01, 0.03, 0.002])
            .map(|(a, e)| read(*a, e))
            .collect();
        let s = separate(&r, &a, Source::Sim).unwrap();
        assert!(s.not_separated.is_empty() && s.warnings.is_empty(), "{s:?}");
        for i in 0..90 {
            let t = i as f64 * TAU / 90.0;
            assert!((s.part.runout_at(t) - part(t)).abs() < 1e-9);
            assert!((s.spindle.runout_at(t) - spindle(t)).abs() < 1e-9);
        }
        assert!(s.misfit_um.unwrap() < 1e-6);
    }

    // Reference: closed form. Turned by half a turn, an even number of undulations looks the
    // same in both readings; steps of a third do that to 3, 6, 9...
    #[test]
    fn half_a_turn_leaves_the_oval_open() {
        let of = |a: &[f64]| {
            let r: Vec<Reading> = a.iter().map(|a| read(*a, 0.0)).collect();
            separate(&r, a, Source::Sim)
        };
        let s = of(&[0.0, 180.0]).unwrap();
        assert_eq!(s.not_separated, [2, 4, 6, 8, 10, 12, 14]);
        // k = 3 and 7 are still right
        assert!((s.part.sin_mm[2] - 0.001).abs() < 1e-9);
        assert_eq!(s.warnings.len(), 1);
        assert_eq!(
            of(&[0.0, 120.0, 240.0]).unwrap().not_separated,
            [3, 6, 9, 12, 15]
        );
        assert!(of(&[0.0, 0.0]).is_err());
    }

    // Reference: law of propagation of uncertainty (GUM, JCGM 100:2008, 5.1.2) worked by hand
    // for two readings 90 deg apart: 1 − |w̄|² is ½ for odd k, 1 for k = 2, 6, 10, 14, and 0
    // for 4, 8, 12. So Σ 1/(2·share) = 7·1 + 4·½ = 9 for k = 2..15, u = 3·0.4·√(2/360) µm.
    #[test]
    fn uncertainty_and_a_wrong_angle() {
        let a = [0.0, 90.0];
        let s = separate(&[read(0.0, 0.0), read(90.0, 0.0)], &a, Source::Sim).unwrap();
        assert!((s.u_part_um - 3.0 * 0.4 * (2.0f64 / 360.0).sqrt()).abs() < 1e-9);
        assert!(s.misfit_um.is_none());
        let a = GOOD_ANGLES_DEG;
        let r = [read(0.0, 0.0), read(20.0, 0.0), read(300.0, 0.0)];
        let s = separate(&r, &a, Source::Sim).unwrap();
        assert!(s.warnings[0].contains("do not fit"), "{s:?}");
    }

    // Reference: docs/formats/roundness-v1.md documents every key of the file.
    #[test]
    fn every_key_is_documented() {
        let doc = include_str!("../../../docs/formats/roundness-v1.md");
        let a = GOOD_ANGLES_DEG;
        let s = separate(&a.map(|a| read(a, 0.0)), &a, Source::Sim).unwrap();
        let j: serde_json::Value = serde_json::from_str(&s.to_json()).unwrap();
        for k in j.as_object().unwrap().keys() {
            assert!(
                doc.contains(&format!("`{k}`")),
                "roundness-v1.md lacks `{k}`"
            );
        }
    }
}
