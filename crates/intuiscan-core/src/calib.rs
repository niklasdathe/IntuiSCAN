//! Calibration: sensor position `u` → physical radius `X`, centerline and edge-side
//! bias, fitted on certified artifacts and frozen as `calib-v1.json`.
//!
//! Model (per refinement method):
//!
//! ```text
//! ũ = (u − u_ref)/u_half,   u_ref = (N−1)/2,  u_half = N/2      (N active pixels)
//! x_h(u) = Σ_{k=1..d} a_k ũ^k                head coordinate, x_h(u_ref) = 0
//! X = x_h(u) − X_c − s·b                     s = +1 top-type edge (bright side at larger X),
//!                                            s = −1 bottom-type edge
//! ```
//!
//! `X_c` is the spindle centerline in head coordinates, `b` the edge-side bias of the
//! estimator (e.g. the diffraction shift of the 50 % point into the shadow, which has
//! opposite sign in u for the two edge sides). `b` is only estimated when both edge
//! sides are observed (small pins with both edges in view); otherwise it is fixed at 0
//! and absorbed into `X_c` (valid for top edges only).
//!
//! Observation equations: a pin of certified diameter D centred at X₀ (0 on the
//! spindle) gives `X = X₀ + D/2` for its top edge and `X₀ − D/2` for its bottom edge,
//! using the θ-mean (first-harmonic fit) of u over full revolutions so that the pin's
//! own run-out cancels. Rows are weighted by 1/σ with σ² = u(artifact)² + (|dX/du|·σ_u)²
//! + σ_floor². The degree d is chosen by leave-one-capture-out cross-validation
//!   (Hastie, Tibshirani & Friedman, Elements of Statistical Learning 2nd ed., §7.10):
//!   the smallest d whose CV RMS is within 5 % (+0.01 µm) of the minimum. A held-out
//!   edge outside the u range of its training edges is not scored: the map is never
//!   applied there (OUTSIDE_CALIBRATION), and such extrapolation errors chose the
//!   degree by noise (issue #42). Where the widest gap is next to an end edge (which CV
//!   cannot score), the degree is capped at the smallest one whose χ²_red is within the
//!   95 % quantile of χ²_ν/ν (issue #60).

use crate::edge::{Edge, Method, Template};
use crate::harmonic::fit_first_harmonic;
use crate::math::{lstsq, median};
use crate::pipeline::{median_light, FrameEdges};
use crate::preprocess::NoiseModel;
use crate::sweep::fit_sweep_map;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

pub const CALIB_FORMAT: &str = "intuiscan-calib-v1";
pub const ARTIFACTS_FORMAT: &str = "intuiscan-artifacts-v1";
/// Highest polynomial degree tried.
pub const MAX_DEGREE: usize = 9;
/// Absolute tolerance in the degree choice (µm): differences below it are numerical.
pub const CV_TOL_UM: f64 = 0.01;
/// Noise floor added to every observation σ (mm): 0.1 µm. Assumed.
pub const SIGMA_FLOOR_MM: f64 = 1e-4;

/// A certified artifact (gauge pin per DIN 2269 / ISO 286 class, or a knife edge at a
/// known position).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Artifact {
    pub id: String,
    /// "pin" or "edge".
    #[serde(default = "default_kind")]
    pub kind: String,
    /// Certified diameter of a pin (mm).
    #[serde(default)]
    pub diameter_mm: f64,
    /// Standard uncertainty (k = 1) of the diameter, µm.
    #[serde(default)]
    pub u_diameter_um: f64,
    /// Radial position of the pin centre (mm); 0 = on the spindle axis.
    #[serde(default)]
    pub center_x_mm: f64,
    /// For kind = "edge": the known X of the edge (mm) and its standard uncertainty.
    #[serde(default)]
    pub x_mm: f64,
    #[serde(default)]
    pub u_x_um: f64,
    /// For kind = "edge": +1 top-type (bright at larger X), −1 bottom-type.
    #[serde(default = "one")]
    pub side: i8,
    #[serde(default)]
    pub certificate: String,
}

fn default_kind() -> String {
    "pin".into()
}
fn one() -> i8 {
    1
}

/// `artifacts.json`.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct ArtifactSet {
    pub format: String,
    pub artifacts: Vec<Artifact>,
    /// Capture directory name (last path component) → artifact id. Captures not listed
    /// fall back to `meta.json` `artifact_id`.
    #[serde(default)]
    pub captures: BTreeMap<String, String>,
    /// Sign of dX/du (+1: X grows with u). Determined from the data when absent.
    #[serde(default)]
    pub orientation: Option<i8>,
}

impl ArtifactSet {
    pub fn parse(s: &str) -> Result<Self, String> {
        let a: ArtifactSet = serde_json::from_str(s).map_err(|e| format!("artifacts.json: {e}"))?;
        if a.format != ARTIFACTS_FORMAT {
            return Err(format!(
                "artifacts.json: format {:?}, expected {ARTIFACTS_FORMAT:?}",
                a.format
            ));
        }
        Ok(a)
    }
    pub fn get(&self, id: &str) -> Option<&Artifact> {
        self.artifacts.iter().find(|a| a.id == id)
    }
}

/// JSON has no NaN: serde_json writes it as `null`, and this reads it back.
fn nan_if_null<'de, D: serde::Deserializer<'de>>(d: D) -> Result<f64, D::Error> {
    Ok(Option::<f64>::deserialize(d)?.unwrap_or(f64::NAN))
}

/// One averaged observation used in the fit.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Observation {
    pub capture: String,
    pub artifact: String,
    /// "top" or "bottom".
    pub edge: String,
    pub u_px: f64,
    pub u_se_px: f64,
    pub x_mm: f64,
    pub u_x_um: f64,
    pub n_frames: usize,
    /// First-harmonic amplitude of u over θ (px), NaN without encoder.
    #[serde(deserialize_with = "nan_if_null")]
    pub ecc_px: f64,
    #[serde(deserialize_with = "nan_if_null")]
    pub temp_head_c: f64,
    #[serde(deserialize_with = "nan_if_null")]
    pub temp_lens_c: f64,
    /// Mean Z of the capture (mm): where the centerline was measured (issue #83).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub z_mm: Option<f64>,
    /// Residual of the frozen fit (µm).
    #[serde(default)]
    pub resid_um: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct DegreeScore {
    pub degree: usize,
    pub cv_rms_um: f64,
    pub fit_rms_um: f64,
}

/// Map of one method.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct MethodMap {
    pub degree: usize,
    /// a_1..a_d (mm).
    pub coeffs: Vec<f64>,
    /// Centerline X_c in head coordinates (mm).
    pub x_c_mm: f64,
    /// Edge-side bias b (mm); 0 when not estimable.
    pub side_bias_mm: f64,
    pub side_bias_estimated: bool,
    /// Covariance of (a_1..a_d, X_c[, b]) (mm²), row-major.
    pub cov: Vec<f64>,
    pub fit_rms_um: f64,
    pub cv_rms_um: f64,
    pub chi2_red: f64,
    pub degree_scan: Vec<DegreeScore>,
    pub observations: Vec<Observation>,
    /// Fine map from swept pins, added to the polynomial (issue #103).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub field: Option<FieldMap>,
}

/// Fine correction of the map from swept pins ([`crate::sweep`]):
/// `x_h(u) = polynomial + Σ c_j B_j(u)`, uniform cubic B-splines with knots at
/// `u0_px + k·step_px`.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct FieldMap {
    pub u0_px: f64,
    pub step_px: f64,
    /// Spline coefficients (mm), three more than intervals.
    pub c_mm: Vec<f64>,
    /// Standard uncertainty of X (mm) at each knot, certificates and datum included.
    pub u_mm: Vec<f64>,
    /// Prior σ of the third differences of `c_mm` that the data chose (mm).
    pub smoothness_mm: f64,
    /// Pitches (mm) of a map error the set of pins cannot see; not contained in `u_mm`.
    pub blind_pitch_mm: Vec<[f64; 2]>,
    /// Two-edge frames used.
    pub n_frames: usize,
    /// Capture names of the sweeps.
    pub sweeps: Vec<String>,
}

/// Frozen calibration (calib-v1.json).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Calibration {
    pub format: String,
    pub id: String,
    #[serde(default)]
    pub created: String,
    #[serde(default)]
    pub params_version: String,
    pub active_count: usize,
    pub u_ref: f64,
    pub u_half: f64,
    /// Sign of dX/du.
    pub orientation: i8,
    /// Calibrated range of u (px): outside → edges-v1 bit 5.
    pub u_range: [f64; 2],
    pub maps: BTreeMap<String, MethodMap>,
    #[serde(default)]
    pub template: Option<Template>,
    #[serde(default)]
    pub noise: Option<NoiseModel>,
    pub artifacts: Vec<Artifact>,
    #[serde(default)]
    pub warnings: Vec<String>,
    /// Head temperature coefficient of the centerline (issue #7); absent in older files.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thermal: Option<Thermal>,
    /// raw-v1 `source` of the calibration captures: `sim` as soon as one of them was
    /// simulated (issue #84); absent in older files or when no capture says.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source: Option<String>,
    /// Open-beam signal of the calibration captures (counts, median): the sensor's charge
    /// transfer loss shifts edges when the light later differs (issues #141, #152). Absent
    /// in older files.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub signal_counts: Option<f64>,
}

/// Head temperature coefficient of the centerline, fitted from a thermal step on a
/// datum pin (both edges in view): `X ← X − k·(T_head − T_ref)` for every edge.
///
/// Model: the dominant predicted error of the one-edge reading is the datum (the
/// mid-point of the head's view of the spindle axis) moving with head temperature
/// (docs/sim/report.md §8: −3.2 µm/K on X, −6.4 µm/K on D); the scale change is an
/// order of magnitude smaller and not modelled. The mid-point of a pin's two edges is
/// independent of its diameter, so its drift is the centerline drift. `k` is the slope
/// of an ordinary least-squares line through (mean head temperature, mean mid-point)
/// of each thermal capture (two or more captures).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Thermal {
    /// Head temperature of the map (mean over the calibration observations), °C.
    pub temp_ref_head_c: f64,
    /// Capture names of the thermal step.
    pub captures: Vec<String>,
    /// Per method: coefficient and the data it was fitted on.
    pub coeffs: BTreeMap<String, ThermalCoef>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct ThermalCoef {
    /// dX_mid/dT_head (mm/K).
    pub k_mm_per_k: f64,
    /// Standard uncertainty of k (mm/K); absent with only two captures.
    #[serde(default)]
    pub u_k_mm_per_k: Option<f64>,
    /// Per capture: mean head temperature (°C) and mean two-edge mid-point (mm).
    pub temps_c: Vec<f64>,
    pub mids_mm: Vec<f64>,
}

/// Smallest head temperature span of a thermal step (K). Assumed: 10× the 0.1 K
/// resolution of the head sensor (params/tls1.yaml), so that k is good to ~10 %.
pub const THERMAL_MIN_SPAN_K: f64 = 1.0;

impl Calibration {
    /// Z (mm) of the calibrated centerline: the mean over the observations of `m`.
    /// `None` for files written before issue #83.
    pub fn datum_z_mm(&self, m: Method) -> Option<f64> {
        let z: Option<Vec<f64>> = self.map(m)?.observations.iter().map(|o| o.z_mm).collect();
        let z = z.filter(|z| !z.is_empty())?;
        Some(z.iter().sum::<f64>() / z.len() as f64)
    }

    /// Centerline correction (mm) to subtract from X at head temperature `temp_c`:
    /// `k·(T − T_ref)`; 0 without a thermal term, NaN when the temperature is unknown.
    pub fn thermal_offset_mm(&self, m: Method, temp_c: f64) -> f64 {
        let Some(th) = &self.thermal else {
            return 0.0;
        };
        let key = if th.coeffs.contains_key(m.as_str()) {
            m.as_str()
        } else {
            "fit"
        };
        match th.coeffs.get(key) {
            Some(c) => c.k_mm_per_k * (temp_c - th.temp_ref_head_c),
            None => 0.0,
        }
    }

    /// Mean two-edge mid-point X (mm) of a capture under this calibration, and its mean
    /// head temperature: frames with exactly two clean edges of opposite polarity.
    /// Used by the thermal step and the re-zero on a datum pin. No thermal correction.
    pub fn capture_midpoint(&self, m: Method, frames: &[FrameEdges]) -> Option<(f64, f64, usize)> {
        let mut mids = Vec::new();
        let mut temps = Vec::new();
        for f in frames {
            let es: Vec<&Edge> = f.edges.iter().filter(|e| e.flags == 0).collect();
            if es.len() != 2 || es[0].polarity == es[1].polarity {
                continue;
            }
            let (Some(a), Some(b)) = (
                self.apply(m, es[0].u_px, es[0].polarity),
                self.apply(m, es[1].u_px, es[1].polarity),
            ) else {
                continue;
            };
            if !(a.2 && b.2) {
                continue;
            }
            mids.push(0.5 * (a.0 + b.0));
            if f.temp_head_c.is_finite() {
                temps.push(f.temp_head_c);
            }
        }
        if mids.is_empty() {
            return None;
        }
        let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
        let t = if temps.is_empty() {
            f64::NAN
        } else {
            mean(&temps)
        };
        Some((mean(&mids), t, mids.len()))
    }

    /// Fit the thermal term from captures of one datum pin at two or more head
    /// temperatures (each `(name, edges per method)`), and recompute the id.
    pub fn fit_thermal(
        &mut self,
        steps: &[(String, BTreeMap<Method, Vec<FrameEdges>>)],
    ) -> Result<(), String> {
        let t_ref = {
            let v: Vec<f64> = self
                .maps
                .values()
                .flat_map(|m| m.observations.iter().map(|o| o.temp_head_c))
                .filter(|t| t.is_finite())
                .collect();
            if v.is_empty() {
                return Err("thermal: calibration captures carry no head temperature".into());
            }
            v.iter().sum::<f64>() / v.len() as f64
        };
        if steps.len() < 2 {
            return Err("thermal: at least two captures at different head temperatures".into());
        }
        let mut coeffs = BTreeMap::new();
        for key in self.maps.keys().cloned().collect::<Vec<_>>() {
            let Some(m) = Method::parse(&key) else {
                continue;
            };
            let mut ts = Vec::new();
            let mut xs = Vec::new();
            for (name, per) in steps {
                let frames = per
                    .get(&m)
                    .ok_or(format!("thermal: {name}: no {key} edges"))?;
                let (x, t, _) = self.capture_midpoint(m, frames).ok_or(format!(
                    "thermal: {name}: no frame with two clean edges ({key})"
                ))?;
                if !t.is_finite() {
                    return Err(format!("thermal: {name}: no head temperature in aux.csv"));
                }
                ts.push(t);
                xs.push(x);
            }
            let n = ts.len() as f64;
            let tm = ts.iter().sum::<f64>() / n;
            let xm = xs.iter().sum::<f64>() / n;
            let stt: f64 = ts.iter().map(|t| (t - tm).powi(2)).sum();
            let span = ts.iter().cloned().fold(f64::NEG_INFINITY, f64::max)
                - ts.iter().cloned().fold(f64::INFINITY, f64::min);
            if span < THERMAL_MIN_SPAN_K {
                return Err(format!(
                    "thermal: head temperature span {span:.2} K < {THERMAL_MIN_SPAN_K} K"
                ));
            }
            let k: f64 = ts
                .iter()
                .zip(&xs)
                .map(|(t, x)| (t - tm) * (x - xm))
                .sum::<f64>()
                / stt;
            let u_k = if ts.len() > 2 {
                let rss: f64 = ts
                    .iter()
                    .zip(&xs)
                    .map(|(t, x)| (x - xm - k * (t - tm)).powi(2))
                    .sum();
                Some((rss / (n - 2.0) / stt).sqrt())
            } else {
                None
            };
            coeffs.insert(
                key,
                ThermalCoef {
                    k_mm_per_k: k,
                    u_k_mm_per_k: u_k,
                    temps_c: ts,
                    mids_mm: xs,
                },
            );
        }
        self.thermal = Some(Thermal {
            temp_ref_head_c: t_ref,
            captures: steps.iter().map(|s| s.0.clone()).collect(),
            coeffs,
        });
        let id_src = serde_json::to_string(&(&self.maps, &self.thermal)).unwrap_or_default();
        self.id = format!("cal-{:016x}", fnv1a(id_src.as_bytes()));
        Ok(())
    }

    pub fn parse(s: &str) -> Result<Self, String> {
        let c: Calibration = serde_json::from_str(s).map_err(|e| format!("calib.json: {e}"))?;
        if c.format != CALIB_FORMAT {
            return Err(format!(
                "calib.json: format {:?}, expected {CALIB_FORMAT:?}",
                c.format
            ));
        }
        Ok(c)
    }

    pub fn to_json(&self) -> String {
        serde_json::to_string_pretty(self).expect("calibration serialises")
    }

    pub fn map(&self, m: Method) -> Option<&MethodMap> {
        self.maps.get(m.as_str()).or_else(|| {
            if m == Method::Tpl {
                self.maps.get("fit")
            } else {
                None
            }
        })
    }

    fn basis(&self, u: f64, d: usize) -> (Vec<f64>, f64) {
        let x = (u - self.u_ref) / self.u_half;
        let mut g = Vec::with_capacity(d);
        let mut dg = 0.0;
        let mut p = 1.0;
        for k in 1..=d {
            dg += k as f64 * p; // derivative factor of ũ^k w.r.t. ũ is k ũ^{k-1}
            p *= x;
            g.push(p);
        }
        let _ = dg;
        (g, x)
    }

    /// Apply: returns (X mm, dX/du mm/px, inside calibrated range).
    pub fn apply(&self, m: Method, u: f64, polarity: i8) -> Option<(f64, f64, bool)> {
        let map = self.map(m)?;
        let d = map.degree;
        let (g, x) = self.basis(u, d);
        let xh: f64 = g.iter().zip(&map.coeffs).map(|(a, b)| a * b).sum();
        let mut slope = 0.0;
        let mut p = 1.0;
        for (k, a) in map.coeffs.iter().enumerate() {
            slope += (k + 1) as f64 * a * p;
            p *= x;
        }
        slope /= self.u_half;
        let (c, dc) = map.field.as_ref().map_or((0.0, 0.0), |f| f.eval(u));
        let (xh, slope) = (xh + c, slope + dc);
        let side = (polarity * self.orientation) as f64;
        let xv = xh - map.x_c_mm - side * map.side_bias_mm;
        let inside = u >= self.u_range[0] && u <= self.u_range[1];
        Some((xv, slope, inside))
    }

    /// Standard uncertainty (mm) of X at u from the fit covariance.
    pub fn map_uncertainty(&self, m: Method, u: f64, polarity: i8) -> Option<f64> {
        let map = self.map(m)?;
        if let Some(f) = &map.field {
            return Some(f.uncertainty_mm(u));
        }
        let d = map.degree;
        let (mut g, _) = self.basis(u, d);
        g.push(-1.0);
        if map.side_bias_estimated {
            g.push(-((polarity * self.orientation) as f64));
        }
        let n = g.len();
        if map.cov.len() != n * n {
            return None;
        }
        let mut v = 0.0;
        for i in 0..n {
            for j in 0..n {
                v += g[i] * map.cov[i * n + j] * g[j];
            }
        }
        Some(v.max(0.0).sqrt())
    }
}

/// Input to the calibration: one capture of one artifact, edges per method.
pub struct CalCapture<'a> {
    pub name: String,
    pub artifact: &'a Artifact,
    pub edges: BTreeMap<Method, Vec<FrameEdges>>,
    /// The pin moves across the field during the capture ([`crate::sweep`]); otherwise it
    /// stands or turns at the known `center_x_mm`.
    pub sweep: bool,
}

/// Find orientation from single-edge frames: the top edge of a pin that covers the low
/// end of the field has its shadow on the axis side, so its polarity equals sign(dX/du).
pub fn infer_orientation(caps: &[CalCapture]) -> Option<i8> {
    let mut votes = 0i64;
    for c in caps {
        // a swept pin may leave the field on either side, so its lone edges say nothing
        if c.artifact.kind != "pin" || c.sweep {
            continue;
        }
        if let Some(fr) = c
            .edges
            .get(&Method::Fit)
            .or_else(|| c.edges.values().next())
        {
            for f in fr {
                let clean: Vec<&Edge> = f.edges.iter().filter(|e| e.flags == 0).collect();
                if clean.len() == 1 {
                    votes += clean[0].polarity as i64;
                }
            }
        }
    }
    match votes.signum() {
        1 => Some(1),
        -1 => Some(-1),
        _ => None,
    }
}

/// Orientation from a pin on the spindle axis with both edges in view: the head looks at
/// one side of the part (field about −5…53 mm), so the axis lies near the low-X end.
fn axis_side(caps: &[CalCapture], u_ref: f64) -> Option<i8> {
    let mut s = 0.0;
    for c in caps
        .iter()
        .filter(|c| !c.sweep && c.artifact.kind == "pin" && c.artifact.center_x_mm == 0.0)
    {
        for f in c.edges.values().next()? {
            if f.edges.len() == 2 {
                s += (u_ref - 0.5 * (f.edges[0].u_px + f.edges[1].u_px)).signum();
            }
        }
    }
    (s != 0.0).then_some(if s > 0.0 { 1 } else { -1 })
}

/// Pick the top (and bottom) edge of a pin in one frame for orientation `o`.
fn pick_edges(edges: &[Edge], o: i8) -> (Option<&Edge>, Option<&Edge>) {
    let mut sorted: Vec<&Edge> = edges.iter().filter(|e| e.flags == 0).collect();
    sorted.sort_by(|a, b| a.u_px.partial_cmp(&b.u_px).unwrap());
    if o < 0 {
        sorted.reverse();
    }
    // In "X-ascending" order the top edge is the last edge of polarity o (dark→bright in
    // X), and the bottom edge the edge just before it, of opposite polarity.
    let ti = sorted.iter().rposition(|e| e.polarity == o);
    match ti {
        Some(ti) => {
            let bottom = if ti > 0 && sorted[ti - 1].polarity == -o {
                Some(sorted[ti - 1])
            } else {
                None
            };
            (Some(sorted[ti]), bottom)
        }
        None => (None, None),
    }
}

fn mean_finite(v: impl Iterator<Item = f64>) -> f64 {
    let (s, n) = v
        .filter(|x| x.is_finite())
        .fold((0.0, 0usize), |(s, n), x| (s + x, n + 1));
    if n == 0 {
        f64::NAN
    } else {
        s / n as f64
    }
}

/// Average u of one edge over a capture (θ first-harmonic mean when θ covers the
/// circle, else the plain mean). Returns (u, se, n, ecc).
fn average_u(samples: &[(f64, f64)]) -> Option<(f64, f64, usize, f64)> {
    let n = samples.len();
    if n == 0 {
        return None;
    }
    let th: Vec<f64> = samples.iter().map(|s| s.0).collect();
    let u: Vec<f64> = samples.iter().map(|s| s.1).collect();
    if th.iter().all(|t| t.is_finite()) {
        if let Some(h) = fit_first_harmonic(&th, &u, core::f64::consts::FRAC_PI_2) {
            return Some((h.mean, h.se_mean.max(1e-6), n, h.ecc));
        }
    }
    let m = u.iter().sum::<f64>() / n as f64;
    let sd = if n > 1 {
        (u.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (n - 1) as f64).sqrt()
    } else {
        0.0
    };
    Some((m, (sd / (n as f64).sqrt()).max(1e-6), n, f64::NAN))
}

/// Build observations of one method.
pub fn observations(caps: &[CalCapture], m: Method, o: i8) -> Vec<Observation> {
    let mut out = Vec::new();
    for c in caps.iter().filter(|c| !c.sweep) {
        let Some(frames) = c.edges.get(&m) else {
            continue;
        };
        let a = c.artifact;
        let mut top = Vec::new();
        let mut bot = Vec::new();
        for f in frames {
            let (t, b) = pick_edges(&f.edges, o);
            if let Some(t) = t {
                top.push((f.theta_rad, t.u_px));
            }
            if let Some(b) = b {
                bot.push((f.theta_rad, b.u_px));
            }
        }
        let th_c = mean_finite(frames.iter().map(|f| f.temp_head_c));
        let tl_c = mean_finite(frames.iter().map(|f| f.temp_lens_c));
        let z = Some(mean_finite(frames.iter().map(|f| f.z_mm))).filter(|z| z.is_finite());
        let (x_top, x_bot, ux) = if a.kind == "edge" {
            let x = a.x_mm;
            if a.side >= 0 {
                (Some(x), None, a.u_x_um)
            } else {
                (None, Some(x), a.u_x_um)
            }
        } else {
            let r = 0.5 * a.diameter_mm;
            (
                Some(a.center_x_mm + r),
                Some(a.center_x_mm - r),
                0.5 * a.u_diameter_um,
            )
        };
        // At least half of the frames must show the edge.
        let min_n = (frames.len() / 2).max(1);
        if let (Some(x), true) = (x_top, top.len() >= min_n) {
            if let Some((u, se, n, ecc)) = average_u(&top) {
                out.push(Observation {
                    capture: c.name.clone(),
                    artifact: a.id.clone(),
                    edge: "top".into(),
                    u_px: u,
                    u_se_px: se,
                    x_mm: x,
                    u_x_um: ux,
                    n_frames: n,
                    ecc_px: ecc,
                    temp_head_c: th_c,
                    temp_lens_c: tl_c,
                    z_mm: z,
                    resid_um: 0.0,
                });
            }
        }
        if let (Some(x), true) = (x_bot, bot.len() >= min_n) {
            if let Some((u, se, n, ecc)) = average_u(&bot) {
                out.push(Observation {
                    capture: c.name.clone(),
                    artifact: a.id.clone(),
                    edge: "bottom".into(),
                    u_px: u,
                    u_se_px: se,
                    x_mm: x,
                    u_x_um: ux,
                    n_frames: n,
                    ecc_px: ecc,
                    temp_head_c: th_c,
                    temp_lens_c: tl_c,
                    z_mm: z,
                    resid_um: 0.0,
                });
            }
        }
    }
    out
}

struct Solved {
    coeffs: Vec<f64>,
    x_c: f64,
    bias: f64,
    cov: Vec<f64>,
    rss_w: f64,
}

fn design_row(u: f64, side: f64, d: usize, u_ref: f64, u_half: f64, with_bias: bool) -> Vec<f64> {
    let x = (u - u_ref) / u_half;
    let mut row = Vec::with_capacity(d + 2);
    let mut p = 1.0;
    for _ in 0..d {
        p *= x;
        row.push(p);
    }
    row.push(-1.0);
    if with_bias {
        row.push(-side);
    }
    row
}

fn solve(
    obs: &[&Observation],
    sig: &[f64],
    d: usize,
    u_ref: f64,
    u_half: f64,
    with_bias: bool,
) -> Option<Solved> {
    let np = d + 1 + with_bias as usize;
    if obs.len() < np {
        return None;
    }
    let mut a = Vec::with_capacity(obs.len() * np);
    let mut b = Vec::with_capacity(obs.len());
    for (o, s) in obs.iter().zip(sig) {
        let side = if o.edge == "top" { 1.0 } else { -1.0 };
        let row = design_row(o.u_px, side, d, u_ref, u_half, with_bias);
        a.extend(row.iter().map(|v| v / s));
        b.push(o.x_mm / s);
    }
    let r = lstsq(&a, &b, obs.len(), np)?;
    // Reject numerically singular fits.
    if r.cov.iter().any(|v| !v.is_finite()) {
        return None;
    }
    Some(Solved {
        coeffs: r.x[..d].to_vec(),
        x_c: r.x[d],
        bias: if with_bias { r.x[d + 1] } else { 0.0 },
        cov: r.cov,
        rss_w: r.rss,
    })
}

fn predict(s: &Solved, o: &Observation, u_ref: f64, u_half: f64) -> f64 {
    let x = (o.u_px - u_ref) / u_half;
    let mut p = 1.0;
    let mut xh = 0.0;
    for a in &s.coeffs {
        p *= x;
        xh += a * p;
    }
    let side = if o.edge == "top" { 1.0 } else { -1.0 };
    xh - s.x_c - side * s.bias
}

/// Fit one method's map with degree selection.
pub fn fit_map(
    mut obs: Vec<Observation>,
    u_ref: f64,
    u_half: f64,
    warnings: &mut Vec<String>,
    label: &str,
) -> Option<MethodMap> {
    if obs.len() < 2 {
        warnings.push(format!("{label}: fewer than 2 observations, no map"));
        return None;
    }
    let has_top = obs.iter().any(|o| o.edge == "top");
    let has_bot = obs.iter().any(|o| o.edge == "bottom");
    // b needs both sides, from at least two artifacts or positions (else degenerate
    // with the scale: one pin's top/bottom pair fixes only X_c and the local scale).
    let n_bot_caps = {
        let mut v: Vec<&str> = obs
            .iter()
            .filter(|o| o.edge == "bottom")
            .map(|o| o.capture.as_str())
            .collect();
        v.sort();
        v.dedup();
        v.len()
    };
    let with_bias = has_top && has_bot && obs.len() >= 4 && n_bot_caps >= 2;
    if has_bot && !with_bias {
        warnings.push(format!("{label}: edge-side bias not estimable (needs bottom edges from ≥ 2 captures); fixed at 0"));
    }
    let mut caps: Vec<String> = obs.iter().map(|o| o.capture.clone()).collect();
    caps.sort();
    caps.dedup();
    let nominal_slope = 0.016_f64;
    let sigmas = |obs: &[&Observation], slope: f64| -> Vec<f64> {
        obs.iter()
            .map(|o| {
                let su = slope * o.u_se_px;
                ((o.u_x_um * 1e-3).powi(2) + su * su + SIGMA_FLOOR_MM * SIGMA_FLOOR_MM).sqrt()
            })
            .collect()
    };
    let all: Vec<&Observation> = obs.iter().collect();
    let sig_all = sigmas(&all, nominal_slope);
    let mut scan = Vec::new();
    // χ²_red of the full fit and its degrees of freedom, per degree.
    let mut gof: Vec<(f64, f64)> = Vec::new();
    for d in 1..=MAX_DEGREE {
        let np = d + 1 + with_bias as usize;
        if all.len() < np + 1 {
            break;
        }
        let Some(full) = solve(&all, &sig_all, d, u_ref, u_half, with_bias) else {
            break;
        };
        let fit_rms = (all
            .iter()
            .map(|o| (predict(&full, o, u_ref, u_half) - o.x_mm).powi(2))
            .sum::<f64>()
            / all.len() as f64)
            .sqrt();
        // Leave-one-capture-out CV.
        let mut se = 0.0;
        let mut ne = 0usize;
        let mut ok = true;
        if caps.len() >= 3 {
            for cname in &caps {
                let train: Vec<&Observation> = all
                    .iter()
                    .copied()
                    .filter(|o| &o.capture != cname)
                    .collect();
                let test: Vec<&Observation> = all
                    .iter()
                    .copied()
                    .filter(|o| &o.capture == cname)
                    .collect();
                let wb = with_bias
                    && train.iter().any(|o| o.edge == "bottom")
                    && train.iter().any(|o| o.edge == "top");
                let sig = sigmas(&train, nominal_slope);
                match solve(&train, &sig, d, u_ref, u_half, wb) {
                    Some(s) if train.len() > d + 1 + wb as usize => {
                        // Score interpolation only: a held-out edge outside the u range
                        // of the training edges is an extrapolation of a degree-d
                        // polynomial, which the map never does in use (such edges get
                        // OUTSIDE_CALIBRATION), and its error grows ~ (Δu)^d so that it
                        // decides the degree by noise (issue #42).
                        let (tlo, thi) = train
                            .iter()
                            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), o| {
                                (a.min(o.u_px), b.max(o.u_px))
                            });
                        for o in test.into_iter().filter(|o| o.u_px >= tlo && o.u_px <= thi) {
                            se += (predict(&s, o, u_ref, u_half) - o.x_mm).powi(2);
                            ne += 1;
                        }
                    }
                    _ => {
                        ok = false;
                        break;
                    }
                }
            }
        } else {
            ok = false;
        }
        let cv = if ok && ne > 0 {
            (se / ne as f64).sqrt() * 1e3
        } else {
            f64::INFINITY
        };
        let nu = (all.len() - np) as f64;
        gof.push((full.rss_w / nu, nu));
        scan.push(DegreeScore {
            degree: d,
            cv_rms_um: cv,
            fit_rms_um: fit_rms * 1e3,
        });
    }
    if scan.is_empty() {
        warnings.push(format!(
            "{label}: not enough observations for a degree-1 map"
        ));
        return None;
    }
    let best_cv = scan
        .iter()
        .map(|s| s.cv_rms_um)
        .fold(f64::INFINITY, f64::min);
    let degree = if best_cv.is_finite() {
        scan.iter()
            .find(|s| s.cv_rms_um <= 1.05 * best_cv + CV_TOL_UM)
            .unwrap()
            .degree
    } else {
        warnings.push(format!("{label}: cross-validation impossible (< 3 captures or degenerate folds); degree 1 used"));
        1
    };
    // Goodness-of-fit cap (issue #60), only where the widest gap between edges is next
    // to an end edge: CV cannot see that gap (its fold extrapolates and is not scored),
    // and there an extra degree that the data do not need swings by µm. No higher degree
    // than the smallest one whose weighted residuals are consistent with the
    // observation σ, χ²_red ≤ the 95 % quantile of χ²_ν/ν (Bevington & Robinson, Data
    // Reduction and Error Analysis 3rd ed., §11.1). Not applied everywhere: the σ
    // includes the certificate uncertainty (assumed 0.25 µm on X), so on a dense set it
    // would hold the degree below what the distortion needs.
    let degree = if end_gap_unscored(&all) {
        gof.iter()
            .zip(&scan)
            .find(|((c, nu), _)| *c <= chi2_q95(*nu))
            .map_or(degree, |(_, s)| s.degree.min(degree))
    } else {
        degree
    };
    // Final fit; re-weight with the fitted slope.
    let mut s = solve(&all, &sig_all, degree, u_ref, u_half, with_bias)?;
    let slope = (s.coeffs[0] / u_half).abs().max(1e-6);
    let sig2 = sigmas(&all, slope);
    s = solve(&all, &sig2, degree, u_ref, u_half, with_bias)?;
    let np = degree + 1 + with_bias as usize;
    let dof = (all.len() as f64 - np as f64).max(1.0);
    let chi2_red = s.rss_w / dof;
    let cov: Vec<f64> = s.cov.iter().map(|v| v * chi2_red.max(1.0)).collect();
    let resid: Vec<f64> = all
        .iter()
        .map(|o| (o.x_mm - predict(&s, o, u_ref, u_half)) * 1e3)
        .collect();
    let fit_rms = (resid.iter().map(|r| r * r).sum::<f64>() / resid.len() as f64).sqrt();
    for (o, r) in obs.iter_mut().zip(&resid) {
        o.resid_um = *r;
    }
    let cv = scan
        .iter()
        .find(|x| x.degree == degree)
        .map(|x| x.cv_rms_um)
        .unwrap_or(f64::NAN);
    Some(MethodMap {
        degree,
        coeffs: s.coeffs,
        x_c_mm: s.x_c,
        side_bias_mm: s.bias,
        side_bias_estimated: with_bias,
        cov,
        fit_rms_um: fit_rms,
        cv_rms_um: if cv.is_finite() { cv } else { -1.0 },
        chi2_red,
        degree_scan: scan
            .into_iter()
            .map(|mut x| {
                if !x.cv_rms_um.is_finite() {
                    x.cv_rms_um = -1.0;
                }
                x
            })
            .collect(),
        observations: obs,
        field: None,
    })
}

/// True when the widest gap between neighbouring edges (in u) is next to an end edge:
/// its leave-one-out fold extrapolates and is not scored, so CV says nothing about how a
/// degree behaves in that gap (issue #60).
fn end_gap_unscored(obs: &[&Observation]) -> bool {
    let mut u: Vec<f64> = obs.iter().map(|o| o.u_px).collect();
    u.sort_by(f64::total_cmp);
    if u.len() < 4 {
        return false;
    }
    let g: Vec<f64> = u.windows(2).map(|w| w[1] - w[0]).collect();
    let end = g[0].max(g[g.len() - 1]);
    let inner = g[1..g.len() - 1].iter().cloned().fold(0.0, f64::max);
    end > inner
}

/// 95 % quantile of χ²_ν/ν by the Wilson–Hilferty cube-root approximation (Wilson &
/// Hilferty, PNAS 17, 1931; Abramowitz & Stegun 26.4.17), z₀.₉₅ = 1.6449.
pub fn chi2_q95(nu: f64) -> f64 {
    let a = 2.0 / (9.0 * nu.max(1.0));
    (1.0 - a + 1.644_853_627 * a.sqrt()).powi(3)
}

/// FNV-1a 64-bit hash (Fowler–Noll–Vo), for a content-derived calibration id.
pub fn fnv1a(bytes: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in bytes {
        h ^= *b as u64;
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    h
}

/// Full calibration from captures (edges already detected per method).
#[allow(clippy::too_many_arguments)]
pub fn calibrate(
    caps: &[CalCapture],
    set: &ArtifactSet,
    active_count: usize,
    template: Option<Template>,
    noise: Option<NoiseModel>,
    params_version: &str,
    created: &str,
    mut warnings: Vec<String>,
) -> Result<Calibration, String> {
    let u_ref = (active_count as f64 - 1.0) / 2.0;
    let u_half = active_count as f64 / 2.0;
    let o = match set.orientation {
        Some(o) => o.signum(),
        None => match infer_orientation(caps).or_else(|| axis_side(caps, u_ref)) {
            Some(o) => o,
            None => {
                warnings.push(
                    "orientation not determinable from single-edge frames; +1 assumed".into(),
                );
                1
            }
        },
    };
    let mut maps = BTreeMap::new();
    let mut umin = f64::INFINITY;
    let mut umax = f64::NEG_INFINITY;
    let methods: Vec<Method> = caps
        .first()
        .map(|c| c.edges.keys().copied().collect())
        .unwrap_or_default();
    for m in methods {
        let obs = observations(caps, m, o);
        for ob in &obs {
            umin = umin.min(ob.u_px);
            umax = umax.max(ob.u_px);
        }
        let map = if caps.iter().any(|c| c.sweep) {
            let map = fit_sweep_map(caps, m, o, obs, u_ref, u_half, &mut warnings);
            if let Some(f) = map.as_ref().and_then(|m| m.field.as_ref()) {
                umin = umin.min(f.u0_px);
                umax = umax.max(f.u0_px + f.step_px * (f.u_mm.len() - 1) as f64);
            }
            map
        } else {
            fit_map(obs, u_ref, u_half, &mut warnings, m.as_str())
        };
        if let Some(map) = map {
            maps.insert(m.as_str().to_string(), map);
        }
    }
    if maps.is_empty() {
        return Err("calibration failed: no method produced a map (see warnings)".into());
    }
    // Calibrated range: the observed u span, extended by 2 % of the field each way
    // (the polynomial is not trusted for extrapolation further than that).
    let margin = 0.02 * active_count as f64;
    let signal: Vec<f64> = caps
        .iter()
        .filter_map(|c| median_light(c.edges.get(&Method::Fit)?))
        .map(|l| l.1)
        .collect();
    let signal_counts = (!signal.is_empty()).then(|| median(&signal));
    let id_src = serde_json::to_string(&maps).unwrap_or_default();
    let id = format!("cal-{:016x}", fnv1a(id_src.as_bytes()));
    Ok(Calibration {
        format: CALIB_FORMAT.into(),
        id,
        created: created.into(),
        params_version: params_version.into(),
        active_count,
        u_ref,
        u_half,
        orientation: o,
        u_range: [
            (umin - margin).max(0.0),
            (umax + margin).min(active_count as f64 - 1.0),
        ],
        maps,
        template,
        noise,
        artifacts: set.artifacts.clone(),
        warnings,
        thermal: None,
        source: None,
        signal_counts,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn obs(cap: &str, edge: &str, u: f64, x: f64) -> Observation {
        Observation {
            capture: cap.into(),
            artifact: cap.into(),
            edge: edge.into(),
            u_px: u,
            u_se_px: 0.001,
            x_mm: x,
            u_x_um: 0.1,
            n_frames: 100,
            ecc_px: f64::NAN,
            temp_head_c: 20.0,
            temp_lens_c: 20.0,
            z_mm: Some(-10.0),
            resid_um: 0.0,
        }
    }

    /// Closed-form distortion: X(u) = X₀ + k·(u − u_ref)·(1 + κ ũ²) − b·s, i.e. scale
    /// 16 µm/px with a cubic (barrel/pincushion-type) term κ, plus a side bias.
    fn truth(u: f64, side: f64) -> f64 {
        let (u_ref, u_half) = (1823.5, 1824.0);
        let x = (u - u_ref) / u_half;
        let k = 0.016;
        let kappa = 2e-3; // 0.2 % → 58 µm at the field edge
        25.0 + k * u_half * x * (1.0 + kappa * x * x) - side * 0.0015
    }

    #[test]
    fn degree_capped_where_residuals_match_the_noise() {
        // Reference: closed form — the degree-5 distortion of
        // `degree_choice_scores_interpolation_only`, at the 11 calibration edges of set A
        // on simulated build 1 (its Ø100 master is outside the field, so Ø80 is the last
        // capture and the 674-px gap after Ø60 is never a scored CV fold), with normal
        // noise of the stated observation σ (u_x 0.25 µm). χ²_red of the degree-5 fit then
        // follows χ²_ν/ν, so by its 95 % quantile the map must stay at degree 5 in ≥ 90 %
        // of 200 draws, and the 90th percentile of |ΔD| at Ø75 (u = 2759, between Ø60 and
        // Ø80) must be within 20 % of that of an oracle fit at the true degree (issue #60;
        // without the cap: 181 of 200 at degree 5, p90 2.2 µm against the oracle's 1.5).
        let (u_ref, u_half) = (1823.5, 1824.0);
        let f = |u: f64| {
            let x = (u - u_ref) / u_half;
            -23.47 + 0.016 * u_half * x * (1.0 + 0.01 * x * x + 0.003 * x.powi(4))
        };
        let pts: [(&str, &str, f64); 11] = [
            ("pin1", "top", 262.86),
            ("pin1", "bottom", 189.56),
            ("pin3", "top", 334.94),
            ("pin3", "bottom", 115.89),
            ("pin6", "top", 441.80),
            ("pin10", "top", 582.32),
            ("pin16", "top", 789.62),
            ("pin25", "top", 1094.86),
            ("pin40", "top", 1594.55),
            ("pin60", "top", 2256.23),
            ("pin80", "top", 2929.76),
        ];
        let x75 = (2759.0 - u_ref) / u_half;
        // Top edge: X = Σ a_k ũ^k − X_c − b (Calibration::apply, orientation +1).
        let d_err = |coeffs: &[f64], x_c: f64, b: f64| {
            let xh: f64 = coeffs
                .iter()
                .enumerate()
                .map(|(i, a)| a * x75.powi(i as i32 + 1))
                .sum();
            2.0 * (xh - x_c - b - f(2759.0)) * 1e3
        };
        let mut rng = crate::math::SplitMix64(7);
        let (mut at5, mut ae, mut ae_oracle) = (0, Vec::new(), Vec::new());
        for _ in 0..200 {
            let v: Vec<Observation> = pts
                .iter()
                .map(|(c, e, u)| {
                    let mut o = obs(c, e, *u, f(*u) + 2.5e-4 * rng.normal());
                    o.u_x_um = 0.25;
                    o
                })
                .collect();
            // Oracle: the true degree, same weights as fit_map's first pass.
            let refs: Vec<&Observation> = v.iter().collect();
            let sig = vec![
                (0.25e-3f64.powi(2) + (0.016e-3f64).powi(2) + SIGMA_FLOOR_MM.powi(2))
                    .sqrt();
                refs.len()
            ];
            let o5 = solve(&refs, &sig, 5, u_ref, u_half, true).unwrap();
            ae_oracle.push(d_err(&o5.coeffs, o5.x_c, o5.bias).abs());
            let mut w = Vec::new();
            let m = fit_map(v, u_ref, u_half, &mut w, "tpl").unwrap();
            at5 += (m.degree == 5) as usize;
            ae.push(d_err(&m.coeffs, m.x_c_mm, m.side_bias_mm).abs());
        }
        let (q, q_o) = (
            crate::math::quantile(&ae, 0.9),
            crate::math::quantile(&ae_oracle, 0.9),
        );
        assert!(at5 >= 180, "{at5} of 200 at degree 5");
        assert!(q <= 1.2 * q_o, "Ø75 |ΔD| p90 {q} µm vs oracle {q_o} µm");
    }

    #[test]
    fn dense_set_keeps_the_degree_its_distortion_needs() {
        // Reference: closed form — a distortion with a degree-7 term (0.05 % of the
        // field, 0.09 µm rms left by a degree-5 fit) at 22 edges spread over the
        // field with the end gaps no wider than the inner ones (like the dense set B),
        // edge noise 0.02 µm, stated σ 0.25 µm. CV sees every gap, so the goodness-of-fit
        // cap must not apply (it would accept degree 5 under the stated σ): the map must
        // reach degree ≥ 7 and fit to < 0.05 µm rms (issue #60).
        let (u_ref, u_half) = (1823.5, 1824.0);
        let f = |u: f64| {
            let x = (u - u_ref) / u_half;
            -23.4
                + 0.016 * u_half * x * (1.0 + 0.01 * x * x + 0.003 * x.powi(4) + 0.0005 * x.powi(6))
        };
        let mut rng = crate::math::SplitMix64(3);
        let v: Vec<Observation> = (0..22)
            .map(|i| {
                let u = 150.0 + 160.0 * i as f64 - if i == 21 { 40.0 } else { 0.0 };
                let mut o = obs(&format!("p{i}"), "top", u, f(u) + 2e-5 * rng.normal());
                o.u_x_um = 0.25;
                o
            })
            .collect();
        let mut w = Vec::new();
        let m = fit_map(v, u_ref, u_half, &mut w, "fit").unwrap();
        assert!(m.degree >= 7, "{:?}", m.degree_scan);
        assert!(m.fit_rms_um < 0.05, "{}", m.fit_rms_um);
    }

    #[test]
    fn degree_choice_scores_interpolation_only() {
        // Reference: closed form — a degree-5 distortion polynomial (cubic 1 % and quintic
        // 0.3 % terms, the size of the TLS-1 trace, docs/sim/report.md item 9) sampled at
        // the 13 calibration edges of the 10-pin set A of the simulated build 2
        // (sim/e2e/study_tpl.py), plus 0.5 µm rms normal noise (the per-capture scatter
        // of the old `tpl` edges). The best degree-3 fit of the quintic term alone leaves
        // ≈ 5 µm (Chebyshev: x⁵ − its best cubic = T₅/16), so every draw must get degree
        // ≥ 5. Leave-one-out folds that drop an end capture extrapolate a degree-d
        // polynomial over hundreds of pixels; scoring them picked degree < 5 in 74 of 200
        // such draws and degree 3 (4.5 µm residuals) on build 2 (issue #42).
        let (u_ref, u_half) = (1823.5, 1824.0);
        let f = |u: f64| {
            let x = (u - u_ref) / u_half;
            -23.4 + 0.016 * u_half * x * (1.0 + 0.01 * x * x + 0.003 * x.powi(4))
        };
        let pts: [(&str, &str, f64); 13] = [
            ("pin1", "top", 344.27),
            ("pin1", "bottom", 274.95),
            ("pin3", "top", 412.51),
            ("pin3", "bottom", 205.36),
            ("pin6", "top", 513.78),
            ("pin6", "bottom", 99.48),
            ("pin10", "top", 647.11),
            ("pin16", "top", 844.08),
            ("pin25", "top", 1134.50),
            ("pin40", "top", 1610.47),
            ("pin60", "top", 2240.60),
            ("pin80", "top", 2880.41),
            ("pin100", "top", 3553.41),
        ];
        let mut rng = crate::math::SplitMix64(42);
        for k in 0..100 {
            let v: Vec<Observation> = pts
                .iter()
                .map(|(c, e, u)| obs(c, e, *u, f(*u) + 5e-4 * rng.normal()))
                .collect();
            let mut w = Vec::new();
            let m = fit_map(v, u_ref, u_half, &mut w, "tpl").unwrap();
            assert!(m.degree >= 5, "draw {k}: {:?}", m.degree_scan);
        }
    }

    #[test]
    fn polynomial_calibration_recovers_known_cubic_distortion() {
        // Reference: closed-form distortion (see `truth`), exact radii from it. The map
        // must reproduce X(u) to < 0.05 µm over the calibrated range, choose degree 3,
        // and recover X_c = −25 mm (axis 25 mm below the optical axis, tls1.yaml) and
        // b = 1.5 µm.
        let mut v = Vec::new();
        // 12 pins of radius 5..50 mm (top edge only) — solve u from X by bisection.
        let inv = |x: f64, side: f64| {
            let (mut lo, mut hi) = (-200.0, 3900.0);
            for _ in 0..200 {
                let m = 0.5 * (lo + hi);
                if truth(m, side) < x {
                    lo = m
                } else {
                    hi = m
                }
            }
            0.5 * (lo + hi)
        };
        for (i, r) in [
            5.0, 8.0, 12.0, 16.0, 20.0, 24.0, 28.0, 32.0, 36.0, 40.0, 45.0, 50.0,
        ]
        .iter()
        .enumerate()
        {
            v.push(obs(&format!("p{i}"), "top", inv(*r, 1.0), *r));
        }
        // Small pins with both edges (r = 1, 2, 3 mm).
        for (i, r) in [1.0, 2.0, 3.0].iter().enumerate() {
            let name = format!("s{i}");
            v.push(obs(&name, "top", inv(*r, 1.0), *r));
            v.push(obs(&name, "bottom", inv(-*r, -1.0), -*r));
        }
        let mut w = Vec::new();
        let m = fit_map(v, 1823.5, 1824.0, &mut w, "fit").unwrap();
        assert_eq!(m.degree, 3, "{:?}", m.degree_scan);
        assert!(m.side_bias_estimated);
        assert!((m.x_c_mm + 25.0).abs() < 1e-6, "{}", m.x_c_mm);
        assert!((m.side_bias_mm - 0.0015).abs() < 1e-6, "{}", m.side_bias_mm);
        let cal = Calibration {
            format: CALIB_FORMAT.into(),
            id: "t".into(),
            created: String::new(),
            params_version: String::new(),
            active_count: 3648,
            u_ref: 1823.5,
            u_half: 1824.0,
            orientation: 1,
            u_range: [0.0, 3647.0],
            maps: [("fit".to_string(), m)].into_iter().collect(),
            template: None,
            noise: None,
            artifacts: vec![],
            warnings: vec![],
            thermal: None,
            source: Some("sim".into()),
            signal_counts: None,
        };
        assert_eq!(cal.datum_z_mm(Method::Fit), Some(-10.0));
        for u in (100..3380).step_by(50) {
            let u = u as f64;
            let (x, slope, _) = cal.apply(Method::Fit, u, 1).unwrap();
            assert!(
                (x - truth(u, 1.0)).abs() < 5e-5,
                "u={u}: {}",
                (x - truth(u, 1.0)) * 1e3
            );
            assert!((slope - 0.016).abs() < 0.016 * 0.01);
        }
        // Bottom edge near the axis.
        let u = inv(-1.5, -1.0);
        let (x, _, _) = cal.apply(Method::Fit, u, -1).unwrap();
        assert!((x + 1.5).abs() < 5e-5);
        // Reference: docs/formats/calib-v1.md (issue #17) — every key the runtime writes
        // is documented there, at the top level and in a map and an observation.
        let doc = include_str!("../../../docs/formats/calib-v1.md");
        let mut cal = cal;
        cal.thermal = Some(Thermal {
            temp_ref_head_c: 21.0,
            captures: vec![],
            coeffs: BTreeMap::new(),
        });
        cal.template = Some(Template {
            step_px: 0.1,
            d0_px: -1.0,
            esf: vec![0.0; 21],
            sigma_px: 2.0,
            n_edges: 2,
            width_u_px: vec![100.0, 3000.0],
            width_px: vec![2.0, 2.5],
        });
        let j: serde_json::Value = serde_json::from_str(&cal.to_json()).unwrap();
        let mut keys: Vec<String> = j.as_object().unwrap().keys().cloned().collect();
        keys.extend(j["maps"]["fit"].as_object().unwrap().keys().cloned());
        keys.extend(
            j["maps"]["fit"]["observations"][0]
                .as_object()
                .unwrap()
                .keys()
                .cloned(),
        );
        keys.extend(j["template"].as_object().unwrap().keys().cloned());
        for k in keys {
            assert!(doc.contains(&format!("`{k}`")), "calib-v1.md lacks `{k}`");
        }
    }

    #[test]
    fn artifacts_v1_doc_example_parses() {
        // Reference: docs/formats/artifacts-v1.md (issue #17): the example in the format
        // document must be accepted by the parser and mean what the table says.
        let doc = include_str!("../../../docs/formats/artifacts-v1.md");
        let a = doc.find("```json").unwrap() + 7;
        let b = a + doc[a..].find("```").unwrap();
        let set = ArtifactSet::parse(&doc[a..b]).unwrap();
        assert_eq!(set.artifacts.len(), 2);
        let p = set.get("p4.5").unwrap();
        assert_eq!(
            (p.kind.as_str(), p.diameter_mm, p.center_x_mm),
            ("pin", 4.5012, 0.0)
        );
        let e = set.get("blade1").unwrap();
        assert_eq!((e.kind.as_str(), e.x_mm, e.side), ("edge", 41.25, 1));
        assert_eq!(set.captures["cal_p4.5"], "p4.5");
        assert_eq!(set.orientation, Some(1));
    }

    #[test]
    fn orientation_negative_picks_mirrored_edges() {
        // Reference: geometry — with dX/du < 0 the top edge (bright at larger X) is the
        // lowest-u edge and is bright→dark in u (polarity −1).
        let mk = |u: f64, p: i8| Edge {
            u_px: u,
            sigma_px: 0.01,
            polarity: p,
            method: Method::Fit,
            flags: 0,
            width_px: 2.0,
            contrast: p as f64,
            level: 0.0,
            chi2_red: 1.0,
            paired: false,
        };
        let e = vec![mk(100.0, -1), mk(300.0, 1)];
        let (t, b) = pick_edges(&e, -1);
        assert_eq!(t.unwrap().u_px, 100.0);
        assert_eq!(b.unwrap().u_px, 300.0);
        let (t, b) = pick_edges(&e, 1);
        assert_eq!(t.unwrap().u_px, 300.0);
        assert_eq!(b.unwrap().u_px, 100.0);
    }
}
