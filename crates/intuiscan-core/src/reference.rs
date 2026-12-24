//! Reference surfaces on the spindle: a band on the chuck rim and a plate on the spindle
//! flange (issue #143, `docs/optics/reference-ring.md` §3b and §4).
//!
//! A head that sees one edge measures `r = X_edge − X_c`. It gets the axis `X_c` from a
//! surface whose radius over the spindle angle, `R(θ)`, was recorded once:
//!
//! ```text
//! X_c(θ) = X_band(θ) − R_band(θ)
//! ```
//!
//! What moves the band and the part alike (head temperature, headstock, mounts) is in both
//! readings and cancels.
//!
//! **Tables.** `R(θ)` is stored as a Fourier series up to 15 undulations per revolution, a
//! usual limit for roundness (ISO 12181-2, **unverified**), fitted by least squares: the
//! angles need not be evenly spaced and noise averages out. Frames far off the curve (a
//! chip) are left out and counted.
//!
//! **What a table contains.** The flange table is recorded against a mean axis position
//! (calibration or gauge pin), so it holds the runout of the plate *and* the error motion
//! that the spindle repeats every turn; the two cannot be told apart without a reversal
//! test. `X_c(θ)` is therefore the change since the table was recorded, not the error
//! motion itself.

use crate::calib::Calibration;
use crate::edge::{flags as ef, Method};
use crate::harmonic::max_gap;
use crate::math::lstsq;
use crate::pipeline::FrameEdges;
use core::f64::consts::{PI, TAU};
use serde::{Deserialize, Serialize};

pub const REFERENCE_FORMAT: &str = "intuiscan-reference-v1";
/// Highest harmonic of a table (undulations per revolution).
pub const MAX_HARMONIC: usize = 15;
/// Change of the runout that means "dirty" or "not seated" (mm), reference-ring.md §3b, §4.
pub const RUNOUT_LIMIT_MM: f64 = 2e-3;
/// Jump of the mean axis position against the last reading (mm), §4 step 2.
pub const JUMP_LIMIT_MM: f64 = 2e-3;
/// Change of the axis between the readings before and after a scan (mm), §4 step 4.
pub const DRIFT_LIMIT_MM: f64 = 1e-3;
/// Warm-up: band against flange must change by less than this per 10 min (mm), §3b.
pub const WARMUP_LIMIT_MM: f64 = 0.5e-3;
/// A reading must be taken at the Z of its table: the lands are 8 mm wide.
pub const Z_TOLERANCE_MM: f64 = 2.0;

/// `mean + Σ aₖ cos kθ + bₖ sin kθ` (mm).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Series {
    pub mean_mm: f64,
    pub cos_mm: Vec<f64>,
    pub sin_mm: Vec<f64>,
}

impl Series {
    pub fn at(&self, theta: f64) -> f64 {
        self.mean_mm + self.runout_at(theta)
    }

    /// Without the mean.
    pub fn runout_at(&self, theta: f64) -> f64 {
        self.cos_mm
            .iter()
            .zip(&self.sin_mm)
            .enumerate()
            .map(|(k, (a, b))| {
                let (s, c) = ((k + 1) as f64 * theta).sin_cos();
                a * c + b * s
            })
            .sum()
    }

    fn combine(&self, o: &Series, w: f64, wo: f64) -> Series {
        // Harmonics that one of the two could not resolve are not invented.
        let n = self.cos_mm.len().min(o.cos_mm.len());
        let mix = |a: &[f64], b: &[f64]| (0..n).map(|k| w * a[k] + wo * b[k]).collect();
        Series {
            mean_mm: w * self.mean_mm + wo * o.mean_mm,
            cos_mm: mix(&self.cos_mm, &o.cos_mm),
            sin_mm: mix(&self.sin_mm, &o.sin_mm),
        }
    }

    pub fn minus(&self, o: &Series) -> Series {
        self.combine(o, 1.0, -1.0)
    }

    pub fn average(&self, o: &Series) -> Series {
        self.combine(o, 0.5, 0.5)
    }

    /// Largest |value| without the mean, on a 1° grid.
    pub fn max_runout(&self) -> f64 {
        (0..360)
            .map(|d| self.runout_at(d as f64 * TAU / 360.0).abs())
            .fold(0.0, f64::max)
    }
}

/// One revolution read on a reference surface.
#[derive(Debug, Clone, PartialEq)]
pub struct Reading {
    pub x: Series,
    pub z_mm: f64,
    /// Frames used, and frames left out because they are far off the curve.
    pub n: usize,
    pub outliers: usize,
    /// RMS of what the series leaves over (mm).
    pub rms_mm: f64,
    /// Some edges lay outside the calibrated field: their X is extrapolated. The same
    /// error is in the table and in every later reading.
    pub extrapolated: bool,
}

/// X of the top silhouette edge of a frame, if it is a clean one.
fn top_edge(f: &FrameEdges, calib: &Calibration, m: Method) -> Option<(f64, bool)> {
    let e = f
        .edges
        .iter()
        .filter(|e| e.flags & !ef::OUTSIDE_CALIBRATION == 0)
        .filter(|e| e.polarity * calib.orientation > 0)
        .filter_map(|e| calib.apply(m, e.u_px, e.polarity))
        .max_by(|a, b| a.0.total_cmp(&b.0))?;
    let th = calib.thermal_offset_mm(m, f.temp_head_c);
    Some((e.0 - if th.is_finite() { th } else { 0.0 }, e.2))
}

/// Read a reference surface: at least one full turn at one Z.
pub fn read(frames: &[FrameEdges], calib: &Calibration, m: Method) -> Result<Reading, String> {
    let mut th = Vec::new();
    let mut x = Vec::new();
    let mut inside = true;
    for f in frames.iter().filter(|f| f.theta_rad.is_finite()) {
        if let Some((v, ok)) = top_edge(f, calib, m) {
            th.push(f.theta_rad);
            x.push(v);
            inside &= ok;
        }
    }
    if th.is_empty() {
        return Err("no frame with a clean top edge and a spindle angle".into());
    }
    let zs: Vec<f64> = frames
        .iter()
        .map(|f| f.z_mm)
        .filter(|z| z.is_finite())
        .collect();
    let z_mm = zs.iter().sum::<f64>() / zs.len().max(1) as f64;
    if zs.is_empty() || zs.iter().any(|z| (z - z_mm).abs() > 0.5) {
        return Err("the carriage must stand still at a known Z".into());
    }
    let (x, n, outliers, rms_mm) = fit(&th, &x)?;
    Ok(Reading {
        x,
        z_mm,
        n,
        outliers,
        rms_mm,
        extrapolated: !inside,
    })
}

/// Refits after leaving out far frames; settles in a few rounds.
const ROUNDS: usize = 20;

fn fit(th: &[f64], x: &[f64]) -> Result<(Series, usize, usize, f64), String> {
    let mut keep: Vec<usize> = (0..th.len()).collect();
    for round in 0..ROUNDS {
        let t: Vec<f64> = keep.iter().map(|&i| th[i]).collect();
        let gap = max_gap(&t);
        // k undulations need half a wave between neighbours, and two frames per unknown.
        let h = MAX_HARMONIC
            .min((PI / gap) as usize)
            .min((t.len().saturating_sub(2)) / 4);
        if h == 0 {
            return Err(format!(
                "{} frames with gaps up to {:.0} deg do not cover a revolution",
                t.len(),
                gap.to_degrees()
            ));
        }
        let p = 2 * h + 1;
        let mut a = Vec::with_capacity(p * t.len());
        for &t in &t {
            a.push(1.0);
            for k in 1..=h {
                let (s, c) = (k as f64 * t).sin_cos();
                a.extend_from_slice(&[c, s]);
            }
        }
        let b: Vec<f64> = keep.iter().map(|&i| x[i]).collect();
        let r = lstsq(&a, &b, t.len(), p).ok_or("reference: singular fit")?;
        let s = Series {
            mean_mm: r.x[0],
            cos_mm: (1..=h).map(|k| r.x[2 * k - 1]).collect(),
            sin_mm: (1..=h).map(|k| r.x[2 * k]).collect(),
        };
        let off: Vec<f64> = (0..th.len()).map(|i| (x[i] - s.at(th[i])).abs()).collect();
        let mut res: Vec<f64> = keep.iter().map(|&i| off[i]).collect();
        let done = Ok((
            s.clone(),
            keep.len(),
            th.len() - keep.len(),
            (r.rss / (t.len() - p).max(1) as f64).sqrt(),
        ));
        // Robust σ = 1.4826 MAD (Hampel identifier), but never below 0.2 µm.
        res.sort_by(f64::total_cmp);
        let lim = 5.0 * (1.4826 * res[res.len() / 2]).max(0.2e-3);
        // Only the worst go in one round: a chip bends the curve next to it, and those good
        // frames come back once it is out.
        let worst = res[res.len() - 1];
        let next: Vec<usize> = (0..th.len())
            .filter(|i| off[*i] <= lim || (keep.binary_search(i).is_ok() && off[*i] < 0.5 * worst))
            .collect();
        if next == keep || round + 1 == ROUNDS {
            return done;
        }
        keep = next;
    }
    unreachable!("the last round returns")
}

/// `R(θ)` of one surface.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Table {
    pub z_mm: f64,
    pub r: Series,
    pub n_frames: usize,
    pub rms_um: f64,
}

/// reference-v1.json (`docs/formats/reference-v1.md`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Reference {
    pub format: String,
    /// `id` of the calibration the tables were read with; they are valid only with it.
    pub calibration: String,
    pub method: String,
    pub flange: Table,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub band: Option<Table>,
    /// Mean axis position at the last accepted reading of band or flange (mm).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub last_x_c_mm: Option<f64>,
    /// Mean band radius minus mean flange radius as seen at the last check (mm).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub last_step_mm: Option<f64>,
    /// `sim` when a capture or the calibration was simulated.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source: Option<String>,
}

/// How the band sits against the flange ([`Reference::check`]).
#[derive(Debug, Clone, PartialEq)]
pub struct Check {
    /// Largest change of the band's runout against the flange's since the table (mm).
    pub runout_change_mm: f64,
    /// Change of (mean band − mean flange) since the last check (mm): axis tilt and growth
    /// while the machine warms up.
    pub step_change_mm: f64,
    pub step_mm: f64,
}

impl Check {
    pub fn seated(&self) -> bool {
        self.runout_change_mm <= RUNOUT_LIMIT_MM
    }
    /// Warm enough to scan, if the last check was `minutes` ago. Needs a wait long enough
    /// for the change to stand out: 5 min.
    pub fn warm(&self, minutes: f64) -> Option<bool> {
        (minutes >= 5.0).then(|| self.step_change_mm.abs() / minutes * 10.0 < WARMUP_LIMIT_MM)
    }
}

/// The surface a scan takes the axis from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Surface {
    /// The rim of the chuck: nearest to the part, open to chips, new table after every
    /// chuck change.
    Band,
    /// The ring on the spindle behind the chuck: sheltered by it, keeps its table.
    Flange,
}

/// The axis over the spindle angle for one scan.
#[derive(Debug, Clone, PartialEq)]
pub struct Axis {
    pub x_c: Series,
    pub z_mm: f64,
    /// Mean after minus mean before the scan (mm), when both were read.
    pub drift_mm: Option<f64>,
    /// Mean of the newest reading (mm), for `last_x_c_mm`.
    pub last_mm: f64,
    /// Why the datum must not be trusted; empty when all checks passed.
    pub problems: Vec<String>,
}

impl Axis {
    /// `X_c` at θ; the mean for a frame without an angle.
    pub fn at(&self, theta: f64) -> f64 {
        if theta.is_finite() {
            self.x_c.at(theta)
        } else {
            self.x_c.mean_mm
        }
    }
}

fn same_z(what: &str, r: &Reading, t: &Table) -> Result<(), String> {
    if (r.z_mm - t.z_mm).abs() > Z_TOLERANCE_MM {
        return Err(format!(
            "{what} was read at Z {:.2}, its table is for Z {:.2} mm",
            r.z_mm, t.z_mm
        ));
    }
    Ok(())
}

fn table(r: &Reading, x_c: &Series) -> Table {
    Table {
        z_mm: r.z_mm,
        r: r.x.minus(x_c),
        n_frames: r.n,
        rms_um: r.rms_mm * 1e3,
    }
}

impl Reference {
    /// Record the flange plate against a known mean axis position `x_c_mm` (0 when the
    /// calibration's own centerline still holds, else from a gauge pin read just before).
    pub fn from_flange(calib: &Calibration, m: Method, flange: &Reading, x_c_mm: f64) -> Self {
        let x_c = Series {
            mean_mm: x_c_mm,
            cos_mm: vec![0.0; MAX_HARMONIC],
            sin_mm: vec![0.0; MAX_HARMONIC],
        };
        Reference {
            format: REFERENCE_FORMAT.into(),
            calibration: calib.id.clone(),
            method: m.as_str().into(),
            flange: table(flange, &x_c),
            band: None,
            last_x_c_mm: None,
            last_step_mm: None,
            source: None,
        }
    }

    /// Record the chuck band from the flange, `R_band(θ) = X_band(θ) − X_c(θ)`, needed after
    /// every chuck change. No gauge pin is needed. With an older band table the result says
    /// how far the chuck's runout changed.
    pub fn record_band(
        &mut self,
        band: &Reading,
        flange: &Reading,
    ) -> Result<Option<Check>, String> {
        same_z("the flange", flange, &self.flange)?;
        let check = match &self.band {
            Some(b) if (b.z_mm - band.z_mm).abs() <= Z_TOLERANCE_MM => {
                Some(self.check(band, flange)?)
            }
            _ => None,
        };
        let x_c = flange.x.minus(&self.flange.r);
        self.last_x_c_mm = Some(x_c.mean_mm);
        self.last_step_mm = Some(band.x.mean_mm - flange.x.mean_mm);
        self.band = Some(table(band, &x_c));
        Ok(check)
    }

    /// Compare band and flange with the tables: seating and warm-up.
    pub fn check(&self, band: &Reading, flange: &Reading) -> Result<Check, String> {
        let t = self.band.as_ref().ok_or("no band table yet")?;
        same_z("the band", band, t)?;
        same_z("the flange", flange, &self.flange)?;
        let d = band.x.minus(&t.r).minus(&flange.x.minus(&self.flange.r));
        let step = band.x.mean_mm - flange.x.mean_mm;
        let last = self
            .last_step_mm
            .unwrap_or(t.r.mean_mm - self.flange.r.mean_mm);
        Ok(Check {
            runout_change_mm: d.max_runout(),
            step_change_mm: step - last,
            step_mm: step,
        })
    }

    /// Table of one of the two surfaces.
    fn surface(&self, s: Surface) -> Result<&Table, String> {
        match s {
            Surface::Flange => Ok(&self.flange),
            Surface::Band => self
                .band
                .as_ref()
                .ok_or("no band table: run `reference band` first".into()),
        }
    }

    /// The axis for a scan from one surface read before it and, better, also after it.
    pub fn axis(
        &self,
        on: Surface,
        before: &Reading,
        after: Option<&Reading>,
    ) -> Result<Axis, String> {
        let t = self.surface(on)?;
        let (name, moved) = match on {
            Surface::Band => ("band", "dirt, or the chuck moved"),
            Surface::Flange => ("flange", "dirt, or its nuts were tightened differently"),
        };
        let mut problems = Vec::new();
        let mut one = |r: &Reading, when: &str| -> Result<Series, String> {
            same_z(&format!("the {name} {when} the scan"), r, t)?;
            let x = r.x.minus(&t.r);
            let d = x.max_runout();
            if d > RUNOUT_LIMIT_MM {
                problems.push(format!(
                    "{name} {when} the scan: runout differs from its table by {:.1} um ({moved})",
                    d * 1e3
                ));
            }
            if r.outliers * 10 > r.n {
                problems.push(format!(
                    "{name} {when} the scan: {} of {} frames off the curve (dirt)",
                    r.outliers,
                    r.n + r.outliers
                ));
            }
            Ok(x)
        };
        let a = one(before, "before")?;
        let b = after.map(|r| one(r, "after")).transpose()?;
        if let Some(l) = self.last_x_c_mm {
            let j = a.mean_mm - l;
            if j.abs() > JUMP_LIMIT_MM {
                problems.push(format!(
                    "axis moved by {:+.1} um since the last reading (dirt, a bumped head, or not warm yet)",
                    j * 1e3
                ));
            }
        }
        let drift_mm = b.as_ref().map(|b| b.mean_mm - a.mean_mm);
        if let Some(d) = drift_mm {
            if d.abs() > DRIFT_LIMIT_MM {
                problems.push(format!("axis moved by {:+.1} um during the scan", d * 1e3));
            }
        }
        let last_mm = b.as_ref().unwrap_or(&a).mean_mm;
        Ok(Axis {
            last_mm,
            x_c: b.map_or(a.clone(), |b| a.average(&b)),
            z_mm: t.z_mm,
            drift_mm,
            problems,
        })
    }

    /// Refuse tables that were read with another calibration or method.
    pub fn belongs_to(&self, calib: &Calibration, m: Method) -> Result<(), String> {
        if self.calibration != calib.id || self.method != m.as_str() {
            return Err(format!(
                "the reference tables belong to calibration {} (method {}), not {} (method {})",
                self.calibration,
                self.method,
                calib.id,
                m.as_str()
            ));
        }
        Ok(())
    }

    pub fn to_json(&self) -> String {
        serde_json::to_string_pretty(self).expect("reference serialises")
    }

    pub fn parse(s: &str) -> Result<Self, String> {
        let r: Reference = serde_json::from_str(s).map_err(|e| format!("reference.json: {e}"))?;
        if r.format != REFERENCE_FORMAT {
            return Err(format!("reference.json: format {:?}", r.format));
        }
        for t in core::iter::once(&r.flange).chain(&r.band) {
            if t.r.cos_mm.len() != t.r.sin_mm.len() {
                return Err("reference.json: cos_mm and sin_mm differ in length".into());
            }
        }
        Ok(r)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A reading of a surface `r(θ)` on an axis at `xc`, 125 frames of one turn.
    fn reading(z: f64, f: impl Fn(f64) -> f64) -> Reading {
        let th: Vec<f64> = (0..125).map(|i| i as f64 * TAU / 125.0 + 0.3).collect();
        let x: Vec<f64> = th.iter().map(|&t| f(t)).collect();
        let (x, n, outliers, rms_mm) = fit(&th, &x).unwrap();
        Reading {
            x,
            z_mm: z,
            n,
            outliers,
            rms_mm,
            extrapolated: false,
        }
    }
    fn flange(t: f64) -> f64 {
        48.0 + 0.004 * (t - 0.4).cos() + 0.001 * (3.0 * t).sin()
    }
    fn band(t: f64) -> f64 {
        49.8 + 0.021 * (t + 1.1).cos() + 0.0015 * (2.0 * t).cos()
    }
    fn reference() -> Reference {
        let mut r = Reference {
            format: REFERENCE_FORMAT.into(),
            calibration: "cal-x".into(),
            method: "fit".into(),
            flange: table(
                &reading(-62.0, flange),
                &Series {
                    mean_mm: 0.0,
                    cos_mm: vec![0.0; MAX_HARMONIC],
                    sin_mm: vec![0.0; MAX_HARMONIC],
                },
            ),
            band: None,
            last_x_c_mm: None,
            last_step_mm: None,
            source: None,
        };
        // the axis stands elsewhere when the band is recorded; the flange tells
        r.record_band(
            &reading(2.0, |t| band(t) + 0.0123),
            &reading(-62.0, |t| flange(t) + 0.0123),
        )
        .unwrap();
        r
    }

    // Reference: closed form (docs/optics/reference-ring.md §1, §3b): X = X_c + R(θ), so
    // X_c = X_band − R_band whatever the runout, and the band table made from the flange is
    // the band's true R(θ), not shifted by where the axis was.
    #[test]
    fn the_flange_hands_the_axis_to_the_band() {
        let r = reference();
        let t = &r.band.as_ref().unwrap().r;
        for d in 0..36 {
            let th = d as f64 * TAU / 36.0;
            assert!((t.at(th) - band(th)).abs() < 1e-9);
        }
        let mut r2 = r.clone();
        r2.last_x_c_mm = None;
        let ax = r2
            .axis(
                Surface::Band,
                &reading(2.0, |t| band(t) - 0.0070),
                Some(&reading(2.0, |t| band(t) - 0.0066)),
            )
            .unwrap();
        assert!((ax.at(1.0) + 0.0068).abs() < 1e-9 && (ax.at(f64::NAN) + 0.0068).abs() < 1e-9);
        assert!((ax.drift_mm.unwrap() - 0.0004).abs() < 1e-9);
        assert!(ax.problems.is_empty(), "{:?}", ax.problems);
        assert_eq!(Reference::parse(&r.to_json()).unwrap(), r);
    }

    // Reference: the limits of docs/optics/reference-ring.md §3b and §4: 2 µm runout change
    // (seating, dirt), 2 µm jump, 1 µm drift during a scan, 0.5 µm per 10 min warm-up.
    #[test]
    fn limits_of_the_scan_sequence() {
        let r = reference();
        let at = |e: f64| reading(2.0, move |t| band(t) + 0.0123 + e);
        assert!(r
            .axis(Surface::Band, &at(0.0019), None)
            .unwrap()
            .problems
            .is_empty());
        assert_eq!(
            r.axis(Surface::Band, &at(0.0021), None)
                .unwrap()
                .problems
                .len(),
            1
        );
        assert!(r
            .axis(Surface::Band, &at(0.0), Some(&at(0.0009)))
            .unwrap()
            .problems
            .is_empty());
        assert_eq!(
            r.axis(Surface::Band, &at(0.0), Some(&at(0.0011)))
                .unwrap()
                .problems
                .len(),
            1
        );
        let fl = reading(-62.0, flange);
        // a chuck that sits 1.9 or 2.1 µm off centre
        for (e, ok) in [(0.0019, true), (0.0021, false)] {
            let c = r
                .check(&reading(2.0, |t| band(t) + e * (t - 2.0).cos()), &fl)
                .unwrap();
            assert_eq!(c.seated(), ok);
            assert!((c.runout_change_mm - e).abs() < 1e-6);
            assert!(c.step_change_mm.abs() < 1e-9);
        }
        let c = r.check(&reading(2.0, |t| band(t) + 0.0007), &fl).unwrap();
        assert!((c.step_change_mm - 0.0007).abs() < 1e-9);
        assert_eq!(c.warm(10.0), Some(false));
        assert_eq!(c.warm(20.0), Some(true));
        assert_eq!(c.warm(1.0), None);
        // the wrong surface under the beam
        assert!(r
            .axis(Surface::Band, &reading(-62.0, flange), None)
            .is_err());
    }

    // Reference: closed form, X_c = X_flange − R_flange(θ), needs no band table; limits as above.
    // On the Intui lathe the ring sits behind the chuck, so it is read before every scan (issue #150).
    #[test]
    fn the_flange_alone_carries_the_axis() {
        let mut r = reference();
        r.band = None;
        let at = |e: f64| reading(-62.0, move |t| flange(t) + 0.0123 + e);
        let ax = r
            .axis(Surface::Flange, &at(0.0004), Some(&at(0.0008)))
            .unwrap();
        assert!((ax.at(2.0) - 0.0129).abs() < 1e-9 && ax.problems.is_empty());
        assert_eq!(ax.z_mm, -62.0);
        let ax = r.axis(Surface::Flange, &at(0.0021), None).unwrap();
        assert_eq!(ax.problems.len(), 1);
        assert!(r.axis(Surface::Band, &at(0.0), None).is_err());
    }

    // Reference: closed form; a chip that lifts the edge by 30 µm over 4 of 125 frames must
    // not move the axis (Hampel identifier, 5 robust σ).
    #[test]
    fn a_chip_is_left_out() {
        let r = reference();
        let chip = reading(2.0, |t| {
            band(t) + 0.0123 + if (2.0..2.2).contains(&t) { 0.030 } else { 0.0 }
        });
        assert_eq!(chip.outliers, 4);
        let ax = r.axis(Surface::Band, &chip, None).unwrap();
        assert!((ax.x_c.mean_mm - 0.0123).abs() < 1e-7);
        assert!(ax.problems.is_empty());
        // half a turn is not a revolution
        let th: Vec<f64> = (0..60).map(|i| i as f64 * PI / 70.0).collect();
        assert!(fit(&th, &vec![1.0; 60]).is_err());
    }
}
