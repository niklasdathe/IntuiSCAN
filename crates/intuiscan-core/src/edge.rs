//! Sub-pixel edge estimator.
//!
//! Pipeline per frame (corrected transmittance `t`, see [`crate::preprocess`]):
//!
//! 1. **Coarse localisation** — a 3-pixel running mean of `t` is segmented with a
//!    hysteresis comparator (low 0.3, high 0.7); every low↔high transition is one edge
//!    candidate with polarity `+1` (dark→bright with increasing u) or `−1`. Narrow dips
//!    or bumps that never cross both levels (a wire or gap thinner than the blur) are
//!    found as runs below 0.85 (above 0.15) bounded by the opposite state, and become
//!    edge pairs.
//! 2. **Refinement**, one of
//!    * `thr` — linear interpolation of the 50 % level between the local plateaus;
//!    * `fit` — Levenberg–Marquardt fit of the pixel-integrated erf edge-spread
//!      function (ESF of a Gaussian line-spread function),
//!      `m(u) = c + a·s·[G((u+½−u₀)/s) − G((u−½−u₀)/s)]`, `G(x) = xΦ(x) + φ(x)`;
//!    * `tpl` — the same fit with a measured ESF template `E` from calibration,
//!      `m(u) = c + a·E(u − u₀)`.
//!
//!    Edges of opposite polarity closer than [`PAIR_WIDTHS`] ESF widths are fitted
//!    jointly with a two-edge model `m = c + a·(P(u;u₁) − P(u;u₂))` sharing `s`.
//! 3. **Uncertainty** — σ(u₀) = √[(JᵀWJ)⁻¹]₀₀, scaled by the reduced χ² when the
//!    weights are relative only (Press et al., Numerical Recipes 3rd ed., §15.5;
//!    Kay, Fundamentals of Statistical Signal Processing Vol. 1, §3.9 for the bound).

use crate::math::{
    cholesky_solve, levenberg_marquardt, lstsq, median, norm_cdf, norm_cdf_integral, norm_pdf,
    LmOptions,
};
use crate::preprocess::{Corrected, NoiseModel};
use serde::{Deserialize, Serialize};

/// edges-v1 flag bits.
pub mod flags {
    pub const SATURATED: u32 = 1 << 0;
    pub const LOW_CONTRAST: u32 = 1 << 1;
    pub const NOT_CONVERGED: u32 = 1 << 2;
    pub const NEAR_FIELD_END: u32 = 1 << 3;
    pub const TOO_MANY_EDGES: u32 = 1 << 4;
    pub const OUTSIDE_CALIBRATION: u32 = 1 << 5;
    pub const CONTAMINATION: u32 = 1 << 6;
}

/// Ratio of the 10–90 % width of an erf ESF to its σ: 2·Φ⁻¹(0.9) = 2.5631.
pub const ESF_WIDTH_PER_SIGMA: f64 = 2.563_103_131;
/// Edge pairs closer than this many ESF (10–90 %) widths are fitted with the two-edge
/// model.
pub const PAIR_WIDTHS: f64 = 4.0;
/// Open-beam check of each frame (issue #4): pixels farther than this many ESF widths
/// from an edge on its bright side are compared with their plateau. Assumed value.
pub const PLATEAU_EXCL_WIDTHS: f64 = 2.0;
/// Outer end (px from the edge) of the checked bright-side span: 1.3 mm in the object at
/// 16 µm/px, twice the ±0.6 mm range in which a window speck biases the edge
/// (sim/e2e/study_imaging.py windows_contamination), so the wing model is anchored
/// beyond the speck. Assumed value.
pub const PLATEAU_SPAN_PX: usize = 80;
/// Relative dip (or bump) of the 5-px mean plateau residual that flags contamination,
/// together with 5 σ of the temporal noise of that mean. Assumed value.
pub const PLATEAU_FLOOR: f64 = 0.01;
/// Edges this close to either end of the active field are flagged (edges-v1 bit 3).
pub const FIELD_END_PX: f64 = 8.0;

/// Refinement method.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Hash, PartialOrd, Ord)]
#[serde(rename_all = "lowercase")]
pub enum Method {
    /// Interpolated 50 % threshold.
    Thr,
    /// Pixel-integrated erf ESF fit.
    Fit,
    /// Measured ESF template fit.
    Tpl,
}

impl Method {
    pub fn as_str(&self) -> &'static str {
        match self {
            Method::Thr => "thr",
            Method::Fit => "fit",
            Method::Tpl => "tpl",
        }
    }
    pub fn parse(s: &str) -> Option<Self> {
        match s {
            "thr" => Some(Method::Thr),
            "fit" | "erf" => Some(Method::Fit),
            "tpl" | "template" => Some(Method::Tpl),
            _ => None,
        }
    }
}

/// Measured, pixel-sampled ESF template (rising, 0 → 1), `esf[k] = E(d0 + k·step)`.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Template {
    pub step_px: f64,
    pub d0_px: f64,
    pub esf: Vec<f64>,
    /// σ of the erf fits the template was built from (px).
    pub sigma_px: f64,
    /// Number of edge samples that went into it.
    pub n_edges: usize,
    /// Field-dependent ESF width (issue #42): erf widths `width_px[i]` (px) measured on
    /// the calibration edges at `width_u_px[i]` (ascending). The template is stored for
    /// width `sigma_px`; at field position u it is used stretched to the interpolated
    /// width, `E(d · sigma_px / w(u))`. Empty: one width over the whole field.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub width_u_px: Vec<f64>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub width_px: Vec<f64>,
}

/// Knot spacing of the template P-spline (px). Assumed: a fifth of the narrowest ESF σ
/// seen in the simulation (2.1 px) is far finer than the ESF's own detail.
pub const TEMPLATE_KNOT_PX: f64 = 0.5;
/// Second-difference penalty of the template P-spline, per sample per coefficient.
/// Assumed; chosen on sim/e2e/study_tpl.py (issue #42).
pub const TEMPLATE_LAMBDA: f64 = 1e-3;
/// Calibration edges closer than this in u (px) are one field position of the width
/// table (one capture's edge wanders by its run-out, < 1 px).
pub const WIDTH_CLUSTER_PX: f64 = 5.0;

/// One normalised ESF sample for template building: pixel at `d = k − u` from an edge at
/// `u` (px) whose erf fit gave width `width` (px) and level/contrast `t = (t_k − c)/a`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EsfSample {
    pub u: f64,
    pub d: f64,
    pub t: f64,
    pub width: f64,
}

impl Template {
    /// E(d) and dE/dd by Catmull–Rom cubic interpolation (clamped beyond the ends).
    pub fn eval(&self, d: f64) -> (f64, f64) {
        let n = self.esf.len();
        let x = (d - self.d0_px) / self.step_px;
        if x <= 0.0 {
            return (self.esf[0], 0.0);
        }
        if x >= (n - 1) as f64 {
            return (self.esf[n - 1], 0.0);
        }
        let i = x.floor() as usize;
        let f = x - i as f64;
        let g = |k: isize| self.esf[(k.clamp(0, n as isize - 1)) as usize];
        let (p0, p1, p2, p3) = (
            g(i as isize - 1),
            g(i as isize),
            g(i as isize + 1),
            g(i as isize + 2),
        );
        let a = -0.5 * p0 + 1.5 * p1 - 1.5 * p2 + 0.5 * p3;
        let b = p0 - 2.5 * p1 + 2.0 * p2 - 0.5 * p3;
        let c = -0.5 * p0 + 0.5 * p2;
        let v = ((a * f + b) * f + c) * f + p1;
        let dv = ((3.0 * a * f + 2.0 * b) * f + c) / self.step_px;
        (v, dv)
    }

    /// Width scale at field position `u`: `sigma_px / w(u)` (1 without a width table).
    pub fn scale_at(&self, u: f64) -> f64 {
        let (us, ws) = (&self.width_u_px, &self.width_px);
        if us.is_empty() || us.len() != ws.len() || !self.sigma_px.is_finite() {
            return 1.0;
        }
        let w = if u <= us[0] {
            ws[0]
        } else if u >= us[us.len() - 1] {
            ws[ws.len() - 1]
        } else {
            let r = us.partition_point(|&x| x <= u);
            let f = (u - us[r - 1]) / (us[r] - us[r - 1]);
            ws[r - 1] + f * (ws[r] - ws[r - 1])
        };
        if w > 0.0 {
            self.sigma_px / w
        } else {
            1.0
        }
    }

    /// Build a template from the ESF samples of clean erf-fitted calibration edges
    /// (issue #42):
    ///
    /// * each sample's offset is rescaled to the median width, `d · σ̃ / w_edge`, so that
    ///   edges from field positions with different blur (field curvature, 2.1–2.6 px in
    ///   the TLS-1 simulation) add up to one shape instead of a blurred average; the
    ///   per-position widths go into the width table (see [`Template::scale_at`]);
    /// * the shape is a penalised cubic B-spline least-squares fit (P-spline: Eilers &
    ///   Marx, "Flexible smoothing with B-splines and penalties", Statistical Science
    ///   11(2), 1996, §2–3) with knots every [`TEMPLATE_KNOT_PX`] and a second-difference
    ///   penalty, sampled every `step` px on `[−half, +half]`. Plain binning, as in the
    ///   oversampled ESF of ISO 12233:2017 §6, inherits the uneven subpixel-phase cover
    ///   of a calibration set (one capture covers ~0.15 px of phase) as a ripple in `E`
    ///   that the fit then locks to.
    ///
    /// `None` when a knot span of the central ±3 σ̃ holds fewer than 4 samples (too few
    /// phases to define the slope).
    pub fn build(samples: &[EsfSample], half_px: f64, step: f64) -> Option<Self> {
        let widths: Vec<f64> = samples
            .iter()
            .map(|s| s.width)
            .filter(|w| w.is_finite() && *w > 0.0)
            .collect();
        if widths.is_empty() {
            return None;
        }
        let sigma = median(&widths);
        // Width table: cluster edges by u.
        let mut eu: Vec<(f64, f64)> = samples
            .iter()
            .filter(|s| s.width.is_finite() && s.width > 0.0)
            .map(|s| (s.u, s.width))
            .collect();
        eu.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
        eu.dedup(); // one entry per edge (all its samples share u and width)
        let (mut wu, mut ww) = (Vec::new(), Vec::new());
        let mut i = 0;
        while i < eu.len() {
            let mut j = i + 1;
            while j < eu.len() && eu[j].0 - eu[j - 1].0 < WIDTH_CLUSTER_PX {
                j += 1;
            }
            let us: Vec<f64> = eu[i..j].iter().map(|x| x.0).collect();
            let ws: Vec<f64> = eu[i..j].iter().map(|x| x.1).collect();
            wu.push(median(&us));
            ww.push(median(&ws));
            i = j;
        }
        let norm: Vec<(f64, f64)> = samples
            .iter()
            .filter(|s| s.width.is_finite() && s.width > 0.0)
            .map(|s| (s.d * sigma / s.width, s.t))
            .collect();
        let mut t = pspline_esf(
            &norm,
            half_px,
            step,
            TEMPLATE_KNOT_PX,
            TEMPLATE_LAMBDA,
            sigma,
        )?;
        t.n_edges = eu.len();
        if wu.len() >= 2 {
            t.width_u_px = wu;
            t.width_px = ww;
        }
        Some(t)
    }
}

/// P-spline fit of normalised samples `(d, t̂)`, see [`Template::build`].
fn pspline_esf(
    samples: &[(f64, f64)],
    half_px: f64,
    step: f64,
    knot_px: f64,
    lambda: f64,
    sigma_px: f64,
) -> Option<Template> {
    let nseg = (2.0 * half_px / knot_px).round().max(1.0) as usize;
    let h = 2.0 * half_px / nseg as f64;
    let nc = nseg + 3;
    let d0 = -half_px;
    let basis = |d: f64| -> (usize, [f64; 4]) {
        let x = ((d - d0) / h).clamp(0.0, nseg as f64 - 1e-12);
        let i = x.floor() as usize;
        let t = x - i as f64;
        let t2 = t * t;
        let t3 = t2 * t;
        (
            i,
            [
                (1.0 - t).powi(3) / 6.0,
                (3.0 * t3 - 6.0 * t2 + 4.0) / 6.0,
                (-3.0 * t3 + 3.0 * t2 + 3.0 * t + 1.0) / 6.0,
                t3 / 6.0,
            ],
        )
    };
    let mut a = vec![0.0; nc * nc];
    let mut b = vec![0.0; nc];
    let mut per_span = vec![0usize; nseg];
    let mut n = 0usize;
    for &(d, tv) in samples {
        if !(d >= -half_px && d <= half_px) || !tv.is_finite() {
            continue;
        }
        let (i, w) = basis(d);
        per_span[i] += 1;
        n += 1;
        for r in 0..4 {
            b[i + r] += w[r] * tv;
            for c in 0..4 {
                a[(i + r) * nc + i + c] += w[r] * w[c];
            }
        }
    }
    let s3 = if sigma_px.is_finite() {
        3.0 * sigma_px
    } else {
        3.0
    };
    let central = (0..nseg).filter(|&i| {
        let c = d0 + (i as f64 + 0.5) * h;
        c.abs() <= s3
    });
    if n == 0 || central.clone().count() == 0 || central.into_iter().any(|i| per_span[i] < 4) {
        return None;
    }
    let lam = lambda * n as f64 / nc as f64;
    for j in 0..nc - 2 {
        let dcoef = [1.0, -2.0, 1.0];
        for r in 0..3 {
            for c in 0..3 {
                a[(j + r) * nc + j + c] += lam * dcoef[r] * dcoef[c];
            }
        }
    }
    let coef = cholesky_solve(&a, &b, nc)?;
    let nb = (2.0 * half_px / step).round() as usize + 1;
    let esf = (0..nb)
        .map(|k| {
            let (i, w) = basis(d0 + k as f64 * step);
            (0..4).map(|r| w[r] * coef[i + r]).sum()
        })
        .collect();
    Some(Template {
        step_px: step,
        d0_px: d0,
        esf,
        sigma_px,
        n_edges: 0,
        width_u_px: Vec::new(),
        width_px: Vec::new(),
    })
}

/// Options of the edge detector.
#[derive(Debug, Clone)]
pub struct DetectOptions {
    pub method: Method,
    /// Prior ESF σ in pixels (start value of the fit, pairing distance).
    pub sigma_prior_px: f64,
    /// Half-width of the fit window in pixels (0 → automatic: max(10, 5σ)).
    pub window_half_px: f64,
    /// More edges than this in one frame set edges-v1 bit 4.
    pub max_edges: usize,
    /// Step amplitude |a| below this (in t units) sets bit 1.
    pub min_contrast: f64,
    pub hyst_low: f64,
    pub hyst_high: f64,
    /// Model pixel integration (pixel = 1 px wide box, 100 % fill factor in u).
    pub pixel_integration: bool,
    /// Optional noise model for weighting (iteratively re-weighted on the model).
    pub noise: Option<NoiseModel>,
}

impl Default for DetectOptions {
    fn default() -> Self {
        DetectOptions {
            method: Method::Fit,
            sigma_prior_px: 2.0,
            window_half_px: 0.0,
            max_edges: 2,
            min_contrast: 0.3,
            hyst_low: 0.3,
            hyst_high: 0.7,
            pixel_integration: true,
            noise: None,
        }
    }
}

impl DetectOptions {
    pub fn window(&self) -> f64 {
        if self.window_half_px > 0.0 {
            self.window_half_px
        } else {
            (5.0 * self.sigma_prior_px).max(10.0).ceil()
        }
    }
}

/// One detected edge.
#[derive(Debug, Clone, PartialEq)]
pub struct Edge {
    /// Position in active-pixel units (0 = centre of the first active pixel).
    pub u_px: f64,
    /// 1-σ statistical uncertainty of `u_px` (px).
    pub sigma_px: f64,
    /// +1 dark→bright with increasing u, −1 bright→dark.
    pub polarity: i8,
    pub method: Method,
    pub flags: u32,
    /// Fitted ESF σ (px); NaN for `thr`.
    pub width_px: f64,
    /// Step amplitude (t units, signed) and dark-side level.
    pub contrast: f64,
    /// Model level at u → −∞ (`c`), t units.
    pub level: f64,
    /// Reduced χ² of the fit (NaN for `thr`).
    pub chi2_red: f64,
    /// Fitted jointly with its neighbour (two-edge model).
    pub paired: bool,
}

/// A coarse edge candidate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Coarse {
    pub u: f64,
    pub polarity: i8,
    /// Came from a partial dip/bump (both edges of a sub-resolution feature).
    pub partial: bool,
}

/// Coarse localisation (step 1 of the module doc).
pub fn coarse_edges(t: &[f64], lo: f64, hi: f64) -> Vec<Coarse> {
    let n = t.len();
    if n < 4 {
        return Vec::new();
    }
    let sm: Vec<f64> = (0..n)
        .map(|i| {
            let a = i.saturating_sub(1);
            let b = (i + 2).min(n);
            t[a..b].iter().sum::<f64>() / (b - a) as f64
        })
        .collect();
    let mid = 0.5 * (lo + hi);
    let mut out = Vec::new();
    // State: 0 low, 1 high, -1 undetermined.
    let mut state: i8 = -1;
    let mut last_idx = 0usize; // last index that was in the current state
    let mut states = vec![-1i8; n];
    for i in 0..n {
        let s = if sm[i] < lo {
            0
        } else if sm[i] > hi {
            1
        } else {
            -1
        };
        if s >= 0 {
            if state >= 0 && s != state {
                // Transition between last_idx and i: find the mid crossing.
                let mut u = 0.5 * (last_idx + i) as f64;
                for k in last_idx..i {
                    let (a, b) = (sm[k], sm[k + 1]);
                    if (a - mid) * (b - mid) <= 0.0 && a != b {
                        u = k as f64 + (mid - a) / (b - a);
                        break;
                    }
                }
                out.push(Coarse {
                    u,
                    polarity: if s == 1 { 1 } else { -1 },
                    partial: false,
                });
            }
            state = s;
            last_idx = i;
        }
        states[i] = state;
    }
    // Partial dips (in high regions) and bumps (in low regions).
    for (invert, level) in [(false, 0.85), (true, 0.15)] {
        let want_state: i8 = if invert { 0 } else { 1 };
        let mut i = 0;
        while i < n {
            let inside = |k: usize| if invert { sm[k] > level } else { sm[k] < level };
            if states[i] == want_state && inside(i) {
                let start = i;
                while i < n && states[i] == want_state && inside(i) {
                    i += 1;
                }
                let end = i; // exclusive
                             // Bounded on both sides by the same state, and not at a field end.
                if start > 2
                    && end < n - 2
                    && states[start - 1] == want_state
                    && !inside(start - 1)
                    && states[end] == want_state
                {
                    let (u1, u2) = (start as f64 - 0.5, end as f64 - 0.5);
                    let pol: i8 = if invert { 1 } else { -1 };
                    out.push(Coarse {
                        u: u1,
                        polarity: pol,
                        partial: true,
                    });
                    out.push(Coarse {
                        u: u2,
                        polarity: -pol,
                        partial: true,
                    });
                }
            } else {
                i += 1;
            }
        }
    }
    out.sort_by(|a, b| a.u.partial_cmp(&b.u).unwrap());
    out
}

/// Pixel-integrated (or point-sampled) unit erf ESF and its derivatives with respect to
/// `u0` and `s`: returns (P, ∂P/∂u0, ∂P/∂s).
#[inline]
pub fn erf_esf(u: f64, u0: f64, s: f64, integrate: bool) -> (f64, f64, f64) {
    if integrate {
        let xp = (u + 0.5 - u0) / s;
        let xm = (u - 0.5 - u0) / s;
        let p = s * (norm_cdf_integral(xp) - norm_cdf_integral(xm));
        let du0 = -(norm_cdf(xp) - norm_cdf(xm));
        let ds = norm_pdf(xp) - norm_pdf(xm);
        (p, du0, ds)
    } else {
        let x = (u - u0) / s;
        let ph = norm_pdf(x);
        (norm_cdf(x), -ph / s, -ph * x / s)
    }
}

/// Weighting of the fit.
#[derive(Clone, Copy)]
enum Weights<'a> {
    Uniform,
    /// Per-pixel variances (t units²).
    Var(&'a [f64]),
}

struct FitOut {
    p: Vec<f64>,
    var_u: Vec<f64>,
    chi2_red: f64,
    converged: bool,
}

/// Generic window fit. `model(p, u) -> (m, grad)` with grad in parameter order.
fn fit_window<M>(
    t: &[f64],
    idx: core::ops::Range<usize>,
    p0: &[f64],
    weights: Weights,
    noise: Option<(&NoiseModel, &[f64])>,
    pos_params: &[usize],
    model: M,
) -> FitOut
where
    M: Fn(&[f64], f64, &mut [f64]) -> f64,
{
    let np = p0.len();
    let us: Vec<usize> = idx.collect();
    let m = us.len();
    let mut w: Vec<f64> = match weights {
        Weights::Uniform => vec![1.0; m],
        Weights::Var(v) => us.iter().map(|&i| 1.0 / v[i].max(1e-12)).collect(),
    };
    let mut grad = vec![0.0; np];
    let mut p = p0.to_vec();
    let mut res = None;
    // IRLS: with a noise model, re-weight on the fitted model (Poisson ML ≈ IRLS,
    // McCullagh & Nelder, Generalized Linear Models 2nd ed., §2.5).
    let passes = if noise.is_some() { 3 } else { 1 };
    for pass in 0..passes {
        if pass > 0 {
            if let Some((nm, scale)) = noise {
                for (k, &i) in us.iter().enumerate() {
                    let mv = model(&p, i as f64, &mut grad);
                    let l = mv * scale[i];
                    w[k] = scale[i] * scale[i] / nm.var(l);
                }
            }
        }
        let r = levenberg_marquardt(
            |q, r, j| {
                let mut g = vec![0.0; np];
                for (k, &i) in us.iter().enumerate() {
                    let mv = model(q, i as f64, &mut g);
                    let sw = w[k].sqrt();
                    r[k] = sw * (t[i] - mv);
                    for a in 0..np {
                        j[k * np + a] = sw * g[a];
                    }
                }
            },
            &p,
            m,
            LmOptions::default(),
        );
        p = r.p.clone();
        res = Some(r);
    }
    let r = res.unwrap();
    let dof = (m as f64 - np as f64).max(1.0);
    let chi2_red = r.chi2 / dof;
    // With a trusted noise model the weights are absolute and (JᵀWJ)⁻¹ is already the
    // covariance of the estimate; scaling by χ²_red is only right when the weights are
    // relative (Press et al., Numerical Recipes 3rd ed., §15.4.1/§15.5). Here χ²_red > 1
    // comes from ESF model mismatch (a fixed residual shape, not noise), and scaling by
    // it made sigma 2–5× the frame-to-frame spread (issue #6).
    let scale = if noise.is_some() || matches!(weights, Weights::Var(_)) {
        1.0
    } else {
        chi2_red
    };
    let var_u = pos_params
        .iter()
        .map(|&k| r.cov[k * np + k] * scale)
        .collect();
    FitOut {
        p,
        var_u,
        chi2_red,
        converged: r.converged,
    }
}

fn plateau(t: &[f64], a: usize, b: usize) -> f64 {
    median(&t[a..b.max(a + 1).min(t.len())])
}

/// Detect and refine all edges of one corrected frame.
///
/// `template` is used by `Method::Tpl` (falls back to `fit` when absent);
/// `contamination` is the per-pixel mask of the corrector (may be empty).
pub fn detect(
    c: &Corrected,
    opts: &DetectOptions,
    template: Option<&Template>,
    contamination: &[bool],
) -> Vec<Edge> {
    let t = &c.t;
    let n = t.len();
    let coarse = coarse_edges(t, opts.hyst_low, opts.hyst_high);
    let w = opts.window();
    let pair_dist = PAIR_WIDTHS * ESF_WIDTH_PER_SIGMA * opts.sigma_prior_px;
    let method = if opts.method == Method::Tpl && template.is_none() {
        Method::Fit
    } else {
        opts.method
    };
    let weights = match &c.var {
        Some(v) => Weights::Var(v),
        None => Weights::Uniform,
    };
    let noise = opts.noise.as_ref().map(|nm| (nm, c.scale.as_slice()));
    let mut edges = Vec::new();
    let mut i = 0;
    while i < coarse.len() {
        let e = coarse[i];
        let prev_u = if i > 0 {
            coarse[i - 1].u
        } else {
            f64::NEG_INFINITY
        };
        let pair = i + 1 < coarse.len()
            && coarse[i + 1].polarity == -e.polarity
            && (coarse[i + 1].u - e.u < pair_dist || (e.partial && coarse[i + 1].partial));
        if pair && method != Method::Thr {
            let e2 = coarse[i + 1];
            let next_u = if i + 2 < coarse.len() {
                coarse[i + 2].u
            } else {
                f64::INFINITY
            };
            let lo_f = (e.u - w).max(0.5 * (prev_u + e.u)).max(0.0);
            let hi_f = (e2.u + w).min(0.5 * (e2.u + next_u)).min((n - 1) as f64);
            let (lo, hi) = (lo_f.ceil() as usize, hi_f.floor() as usize + 1);
            if hi > lo + 6 {
                edges.extend(fit_pair(
                    c,
                    lo..hi,
                    e,
                    e2,
                    method,
                    opts,
                    template,
                    weights,
                    noise,
                ));
                i += 2;
                continue;
            }
        }
        let next_u = if i + 1 < coarse.len() {
            coarse[i + 1].u
        } else {
            f64::INFINITY
        };
        let lo_f = (e.u - w).max(0.5 * (prev_u + e.u)).max(0.0);
        let hi_f = (e.u + w).min(0.5 * (e.u + next_u)).min((n - 1) as f64);
        let (lo, hi) = (lo_f.ceil() as usize, hi_f.floor() as usize + 1);
        if hi > lo + 4 {
            edges.push(fit_single(
                c,
                lo..hi,
                e,
                method,
                opts,
                template,
                weights,
                noise,
            ));
        }
        i += 1;
    }
    // Common flags.
    let too_many = edges.len() > opts.max_edges;
    for e in edges.iter_mut() {
        let wlo = (e.u_px - w).floor().max(0.0) as usize;
        let whi = ((e.u_px + w).ceil() as usize + 1).min(n);
        if wlo < whi {
            if c.saturated[wlo..whi].iter().any(|&s| s) {
                e.flags |= flags::SATURATED;
            }
            if !contamination.is_empty() && contamination[wlo..whi].iter().any(|&s| s) {
                e.flags |= flags::CONTAMINATION;
            }
        }
        if plateau_disturbed(c, e, &coarse) {
            e.flags |= flags::CONTAMINATION;
        }
        if e.u_px < FIELD_END_PX || e.u_px > (n - 1) as f64 - FIELD_END_PX {
            e.flags |= flags::NEAR_FIELD_END;
        }
        if e.contrast.abs() < opts.min_contrast {
            e.flags |= flags::LOW_CONTRAST;
        }
        if too_many {
            e.flags |= flags::TOO_MANY_EDGES;
        }
    }
    edges
}

/// In-measurement contamination check (issue #4): a speck or film that arrived after
/// the flat frame shows as a dip or bump of the open beam next to the edge, which the
/// flat does not remove. On the edge's bright side, from [`PLATEAU_EXCL_WIDTHS`] ESF
/// widths out to [`PLATEAU_SPAN_PX`] pixels (and short of any other edge), `t(d)` is
/// fitted with the smooth wing model `p + q/d + r·d` (the slow 1/d approach of a real
/// edge to the open beam, plus a gradient); a 5-px mean residual beyond
/// max([`PLATEAU_FLOOR`], 5 σ of the mean) is reported. A speck shadow is a 23-px
/// top hat (see the test), which this model cannot follow.
fn plateau_disturbed(c: &Corrected, e: &Edge, coarse: &[Coarse]) -> bool {
    let t = &c.t;
    let n = t.len() as isize;
    let dir: isize = if e.polarity > 0 { 1 } else { -1 };
    let width = if e.width_px.is_finite() && e.width_px > 0.0 {
        e.width_px
    } else {
        2.0
    };
    let excl = (PLATEAU_EXCL_WIDTHS * ESF_WIDTH_PER_SIGMA * width).ceil() as isize;
    // The plateau ends half-way to the next edge on the bright side, or at the field end.
    let other = coarse
        .iter()
        .map(|k| (k.u - e.u_px) * dir as f64)
        .filter(|&d| d > 1.0)
        .fold(f64::INFINITY, f64::min);
    let end = (0.5 * other).min((excl + PLATEAU_SPAN_PX as isize) as f64) as isize;
    let pos = |d: isize| e.u_px + (dir * d) as f64;
    let ds: Vec<isize> = (excl..end)
        .filter(|&d| {
            let k = (e.u_px.round() as isize) + dir * d;
            (0..n).contains(&k)
        })
        .collect();
    if ds.len() < 30 {
        return false;
    }
    let k_of = |d: isize| ((e.u_px.round() as isize) + dir * d) as usize;
    let y: Vec<f64> = ds.iter().map(|&d| t[k_of(d)]).collect();
    let m = ds.len();
    let mut a = Vec::with_capacity(3 * m);
    for &d in &ds {
        let dd = (pos(d) - e.u_px).abs().max(1.0);
        a.extend_from_slice(&[1.0, 1.0 / dd, dd / PLATEAU_SPAN_PX as f64]);
    }
    let Some(fit) = lstsq(&a, &y, m, 3) else {
        return false;
    };
    let x = &fit.x;
    let res: Vec<f64> = (0..m)
        .map(|i| y[i] - (a[3 * i] * x[0] + a[3 * i + 1] * x[1] + a[3 * i + 2] * x[2]))
        .collect();
    let sig_px = match &c.var {
        Some(v) => {
            let vv: Vec<f64> = ds.iter().map(|&d| v[k_of(d)]).collect();
            median(&vv).sqrt()
        }
        None => {
            // Robust σ of the pixel noise from first differences (√2 · σ).
            let dif: Vec<f64> = y.windows(2).map(|w| (w[1] - w[0]).abs()).collect();
            1.4826 * median(&dif) / core::f64::consts::SQRT_2
        }
    };
    let level = median(&y).abs().max(1e-6);
    let thr = (5.0 * sig_px / 5f64.sqrt()).max(PLATEAU_FLOOR * level);
    res.windows(5)
        .any(|w| (w.iter().sum::<f64>() / 5.0).abs() > thr)
}

#[allow(clippy::too_many_arguments)]
fn fit_single(
    c: &Corrected,
    idx: core::ops::Range<usize>,
    e: Coarse,
    method: Method,
    opts: &DetectOptions,
    template: Option<&Template>,
    weights: Weights,
    noise: Option<(&NoiseModel, &[f64])>,
) -> Edge {
    let t = &c.t;
    let (lo, hi) = (idx.start, idx.end);
    let left = plateau(t, lo, lo + 3);
    let right = plateau(t, hi - 3, hi);
    let a0 = right - left;
    match method {
        Method::Thr => threshold(c, lo..hi, e, left, right),
        Method::Fit => {
            let integ = opts.pixel_integration;
            let p0 = [e.u, opts.sigma_prior_px.ln(), left, a0];
            let f = fit_window(t, lo..hi, &p0, weights, noise, &[0], |p, u, g| {
                let s = p[1].exp();
                let (pv, du0, ds) = erf_esf(u, p[0], s, integ);
                g[0] = p[3] * du0;
                g[1] = p[3] * ds * s;
                g[2] = 1.0;
                g[3] = pv;
                p[2] + p[3] * pv
            });
            let s = f.p[1].exp();
            let mut fl = 0;
            if !f.converged
                || f.p[0] < lo as f64
                || f.p[0] > (hi - 1) as f64
                || !(0.05..=(hi - lo) as f64).contains(&s)
            {
                fl |= flags::NOT_CONVERGED;
            }
            Edge {
                u_px: f.p[0],
                sigma_px: f.var_u[0].sqrt(),
                polarity: if f.p[3] >= 0.0 { 1 } else { -1 },
                method,
                flags: fl,
                width_px: s,
                contrast: f.p[3],
                level: f.p[2],
                chi2_red: f.chi2_red,
                paired: false,
            }
        }
        Method::Tpl => {
            let tp = template.expect("template checked by caller");
            let p0 = [e.u, left, a0];
            let k = tp.scale_at(e.u);
            let f = fit_window(t, lo..hi, &p0, weights, noise, &[0], |p, u, g| {
                let (ev, de) = tp.eval((u - p[0]) * k);
                g[0] = -p[2] * de * k;
                g[1] = 1.0;
                g[2] = ev;
                p[1] + p[2] * ev
            });
            let mut fl = 0;
            if !f.converged || f.p[0] < lo as f64 || f.p[0] > (hi - 1) as f64 {
                fl |= flags::NOT_CONVERGED;
            }
            Edge {
                u_px: f.p[0],
                sigma_px: f.var_u[0].sqrt(),
                polarity: if f.p[2] >= 0.0 { 1 } else { -1 },
                method,
                flags: fl,
                width_px: tp.sigma_px / k,
                contrast: f.p[2],
                level: f.p[1],
                chi2_red: f.chi2_red,
                paired: false,
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn fit_pair(
    c: &Corrected,
    idx: core::ops::Range<usize>,
    e1: Coarse,
    e2: Coarse,
    method: Method,
    opts: &DetectOptions,
    template: Option<&Template>,
    weights: Weights,
    noise: Option<(&NoiseModel, &[f64])>,
) -> Vec<Edge> {
    let t = &c.t;
    let (lo, hi) = (idx.start, idx.end);
    let outside = 0.5 * (plateau(t, lo, lo + 3) + plateau(t, hi - 3, hi));
    let mid_lo = (e1.u.max(lo as f64) as usize).min(hi - 1);
    let mid_hi = ((e2.u.ceil() as usize) + 1).clamp(mid_lo + 1, hi);
    let inside = plateau(t, mid_lo, mid_hi);
    // m = c + a·(P(u;u1) − P(u;u2)): c = outside level, c + a = inside level.
    let a0 = if e1.partial {
        // Sub-resolution feature: inside plateau never reached; assume full contrast.
        if e1.polarity < 0 {
            -outside
        } else {
            1.0 - outside
        }
    } else {
        inside - outside
    };
    let (u1, u2) = (e1.u, e2.u.max(e1.u + 0.5));
    let mk = |pp: &[f64],
              var: &[f64],
              chi: f64,
              conv: bool,
              s: f64,
              contrast: f64,
              lvl: f64,
              m: Method| {
        let mut fl = 0;
        if !conv || pp[0] < lo as f64 || pp[1] > (hi - 1) as f64 || pp[1] <= pp[0] {
            fl |= flags::NOT_CONVERGED;
        }
        let pol1: i8 = if contrast >= 0.0 { 1 } else { -1 };
        vec![
            Edge {
                u_px: pp[0],
                sigma_px: var[0].sqrt(),
                polarity: pol1,
                method: m,
                flags: fl,
                width_px: s,
                contrast,
                level: lvl,
                chi2_red: chi,
                paired: true,
            },
            Edge {
                u_px: pp[1],
                sigma_px: var[1].sqrt(),
                polarity: -pol1,
                method: m,
                flags: fl,
                width_px: s,
                contrast: -contrast,
                level: lvl + contrast,
                chi2_red: chi,
                paired: true,
            },
        ]
    };
    match method {
        Method::Tpl => {
            let tp = template.expect("template checked by caller");
            let p0 = [u1, u2, outside, a0];
            let k = tp.scale_at(0.5 * (u1 + u2));
            let f = fit_window(t, lo..hi, &p0, weights, noise, &[0, 1], |p, u, g| {
                let (e1v, d1) = tp.eval((u - p[0]) * k);
                let (e2v, d2) = tp.eval((u - p[1]) * k);
                g[0] = -p[3] * d1 * k;
                g[1] = p[3] * d2 * k;
                g[2] = 1.0;
                g[3] = e1v - e2v;
                p[2] + p[3] * (e1v - e2v)
            });
            mk(
                &f.p,
                &f.var_u,
                f.chi2_red,
                f.converged,
                tp.sigma_px / k,
                f.p[3],
                f.p[2],
                method,
            )
        }
        _ => {
            let integ = opts.pixel_integration;
            let run = |q0: &[f64], fix_s: Option<f64>| {
                if let Some(s) = fix_s {
                    let p0 = [q0[0], q0[1], q0[3], q0[4]];
                    let f = fit_window(t, lo..hi, &p0, weights, noise, &[0, 1], |p, u, g| {
                        let (p1, d1, _) = erf_esf(u, p[0], s, integ);
                        let (p2, d2, _) = erf_esf(u, p[1], s, integ);
                        g[0] = p[3] * d1;
                        g[1] = -p[3] * d2;
                        g[2] = 1.0;
                        g[3] = p1 - p2;
                        p[2] + p[3] * (p1 - p2)
                    });
                    let pp = vec![f.p[0], f.p[1], s.ln(), f.p[2], f.p[3]];
                    (pp, f)
                } else {
                    let f = fit_window(t, lo..hi, q0, weights, noise, &[0, 1], |p, u, g| {
                        let s = p[2].exp();
                        let (p1, d1, s1) = erf_esf(u, p[0], s, integ);
                        let (p2, d2, s2) = erf_esf(u, p[1], s, integ);
                        g[0] = p[4] * d1;
                        g[1] = -p[4] * d2;
                        g[2] = p[4] * (s1 - s2) * s;
                        g[3] = 1.0;
                        g[4] = p1 - p2;
                        p[3] + p[4] * (p1 - p2)
                    });
                    (f.p.clone(), f)
                }
            };
            let q0 = [u1, u2, opts.sigma_prior_px.ln(), outside, a0];
            // A feature narrower than ~2σ is degenerate in (width, σ, contrast): hold σ
            // at the prior there.
            let fix = if u2 - u1 < 2.0 * opts.sigma_prior_px || e1.partial {
                Some(opts.sigma_prior_px)
            } else {
                None
            };
            let (pp, f) = run(&q0, fix);
            let s = pp[2].exp();
            mk(
                &[pp[0], pp[1]],
                &f.var_u,
                f.chi2_red,
                f.converged,
                s,
                pp[4],
                pp[3],
                Method::Fit,
            )
        }
    }
}

fn threshold(
    c: &Corrected,
    idx: core::ops::Range<usize>,
    e: Coarse,
    left: f64,
    right: f64,
) -> Edge {
    let t = &c.t;
    let (lo, hi) = (idx.start, idx.end);
    let level = 0.5 * (left + right);
    let mut best: Option<(f64, usize, f64)> = None;
    for k in lo..hi - 1 {
        let (a, b) = (t[k], t[k + 1]);
        if (a - level) * (b - level) <= 0.0 && a != b {
            let f = (level - a) / (b - a);
            let u = k as f64 + f;
            let d = (u - e.u).abs();
            if best.is_none_or(|(bd, _, _)| d < bd) {
                best = Some((d, k, f));
            }
        }
    }
    let n_end = 4.min((hi - lo) / 2);
    // Noise σ_t: from the model if known, else from the plateau scatter (MAD → σ).
    let sig_t = |k: usize| -> f64 {
        if let Some(v) = &c.var {
            v[k].sqrt()
        } else {
            let mut d: Vec<f64> = t[lo..lo + n_end].iter().map(|x| x - left).collect();
            d.extend(t[hi - n_end..hi].iter().map(|x| x - right));
            let mad = median(&d.iter().map(|x| x.abs()).collect::<Vec<_>>());
            1.4826 * mad
        }
    };
    match best {
        Some((_, k, f)) => {
            let slope = t[k + 1] - t[k];
            let s0 = sig_t(k);
            let s1 = sig_t(k + 1);
            // The 50 % level is the mean of two 3-px plateau medians; the variance of
            // the median of 3 normal variates is 0.4487 σ² (Teichroew 1956, tabulated in
            // David & Nagaraja, Order Statistics 3rd ed.). Leaving it out made sigma
            // about 0.8× the observed spread (issue #6).
            let (sl, sr) = (sig_t(lo), sig_t(hi - 1));
            let var_level = 0.25 * 0.4487 * (sl * sl + sr * sr);
            let su = ((s0 * (1.0 - f)).powi(2) + (s1 * f).powi(2) + var_level).sqrt()
                / slope.abs().max(1e-9);
            Edge {
                u_px: k as f64 + f,
                sigma_px: su,
                polarity: if right >= left { 1 } else { -1 },
                method: Method::Thr,
                flags: 0,
                width_px: f64::NAN,
                contrast: right - left,
                level: left,
                chi2_red: f64::NAN,
                paired: false,
            }
        }
        None => Edge {
            u_px: e.u,
            sigma_px: f64::NAN,
            polarity: e.polarity,
            method: Method::Thr,
            flags: flags::NOT_CONVERGED,
            width_px: f64::NAN,
            contrast: right - left,
            level: left,
            chi2_red: f64::NAN,
            paired: false,
        },
    }
}

/// Collect normalised ESF samples `(k − u₀, (t_k − c)/a)` around a fitted erf edge for
/// template building ([`Template::build`]).
pub fn esf_samples(t: &[f64], e: &Edge, half: f64, out: &mut Vec<EsfSample>) {
    let lo = (e.u_px - half).ceil().max(0.0) as usize;
    let hi = ((e.u_px + half).floor() as usize + 1).min(t.len());
    if e.contrast.abs() < 1e-9 {
        return;
    }
    for (k, &tv) in t.iter().enumerate().take(hi).skip(lo) {
        let d = k as f64 - e.u_px;
        out.push(EsfSample {
            u: e.u_px,
            d,
            t: (tv - e.level) / e.contrast,
            width: e.width_px,
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::SplitMix64;

    /// Closed-form pixel-integrated erf edge: pixel k integrates the Gaussian-blurred
    /// step over [k−½, k+½]: t_k = c + a·s·[G((k+½−u₀)/s) − G((k−½−u₀)/s)].
    fn closed_form_edge(n: usize, u0: f64, s: f64, c: f64, a: f64) -> Vec<f64> {
        (0..n)
            .map(|k| {
                let k = k as f64;
                c + a
                    * s
                    * (norm_cdf_integral((k + 0.5 - u0) / s)
                        - norm_cdf_integral((k - 0.5 - u0) / s))
            })
            .collect()
    }

    fn corrected(t: Vec<f64>, var: Option<Vec<f64>>) -> Corrected {
        let n = t.len();
        Corrected {
            t,
            var,
            saturated: vec![false; n],
            scale: vec![1.0; n],
        }
    }

    #[test]
    fn pixel_integrated_esf_is_the_box_average_of_phi() {
        // Reference: closed form ∫Φ = xΦ(x) + φ(x); check against midpoint quadrature
        // of Φ((u − u0)/s) over the pixel (1e5 sub-samples).
        let (u, u0, s) = (10.0, 10.3, 1.7);
        let (p, _, _) = erf_esf(u, u0, s, true);
        let m = 100_000;
        let q: f64 = (0..m)
            .map(|i| norm_cdf((u - 0.5 + (i as f64 + 0.5) / m as f64 - u0) / s))
            .sum::<f64>()
            / m as f64;
        assert!((p - q).abs() < 1e-9);
        // Derivatives by central differences of the closed form.
        let h = 1e-6;
        let (_, du0, ds) = erf_esf(u, u0, s, true);
        let nd_u0 = (erf_esf(u, u0 + h, s, true).0 - erf_esf(u, u0 - h, s, true).0) / (2.0 * h);
        let nd_s = (erf_esf(u, u0, s + h, true).0 - erf_esf(u, u0, s - h, true).0) / (2.0 * h);
        assert!((du0 - nd_u0).abs() < 1e-7);
        assert!((ds - nd_s).abs() < 1e-7);
    }

    #[test]
    fn erf_fit_noiseless_bias_across_subpixel_phases() {
        // Reference: closed-form synthetic edge (Gaussian LSF ⊗ step, box-integrated per
        // pixel) with known u₀; the ML/LS estimate on noiseless data must return u₀.
        // Requirement: |bias| < 0.005 px at every phase.
        let mut max_bias: f64 = 0.0;
        for pol in [1.0, -1.0] {
            for s in [1.0, 2.0, 3.5] {
                for k in 0..20 {
                    let phase = k as f64 / 20.0;
                    let u0 = 500.0 + phase;
                    let (c, a) = if pol > 0.0 {
                        (0.02, 0.95)
                    } else {
                        (0.97, -0.95)
                    };
                    let t = closed_form_edge(1000, u0, s, c, a);
                    let opts = DetectOptions {
                        sigma_prior_px: 2.0,
                        ..Default::default()
                    };
                    let es = detect(&corrected(t, None), &opts, None, &[]);
                    assert_eq!(es.len(), 1, "s={s} phase={phase}");
                    let e = &es[0];
                    max_bias = max_bias.max((e.u_px - u0).abs());
                    assert!(
                        (e.u_px - u0).abs() < 0.005,
                        "s={s} phase={phase}: bias {}",
                        e.u_px - u0
                    );
                    assert!((e.width_px - s).abs() < 1e-3);
                    assert_eq!(e.polarity as f64, pol);
                    assert_eq!(e.flags, 0);
                }
            }
        }
        eprintln!("max |bias| over 120 phase/width/polarity cases = {max_bias:e} px");
    }

    /// Fisher information for u₀ with nuisance (s, c, a) — Kay, Fundamentals of
    /// Statistical Signal Processing Vol. 1 (1993), eq. 3.31 (Gaussian, known variance
    /// per sample: I = Σ ∂μ∂μᵀ/σᵢ²); for Poisson data the same form with σᵢ² = μᵢ
    /// (Kay Vol. 1, Problem 3.x / standard Poisson Fisher information Σ ∂μ∂μᵀ/μᵢ).
    fn crlb_u0(
        mu_and_grad: &dyn Fn(f64) -> (f64, [f64; 4], f64),
        range: core::ops::Range<usize>,
    ) -> f64 {
        let mut fim = [0.0; 16];
        for k in range {
            let (_, g, var) = mu_and_grad(k as f64);
            for a in 0..4 {
                for b in 0..4 {
                    fim[a * 4 + b] += g[a] * g[b] / var;
                }
            }
        }
        let inv = crate::math::spd_inverse(&fim, 4).unwrap();
        inv[0]
    }

    #[test]
    fn erf_fit_variance_attains_cramer_rao_bound_gaussian_noise() {
        // Reference: Cramér–Rao lower bound, Kay Vol. 1 §3.7–3.9; the LS (= ML for
        // white Gaussian noise) estimate is asymptotically efficient, so its Monte-Carlo
        // variance must lie within the sampling interval of the CRLB.
        let (s, c, a, sig) = (2.0, 0.0, 1.0, 0.01);
        let n = 200;
        let u_true: f64 = 100.37;
        let w = 10.0;
        let lo = (u_true - w).ceil() as usize;
        let hi = (u_true + w).floor() as usize + 1;
        let crlb = crlb_u0(
            &|u| {
                let (p, du0, ds) = erf_esf(u, u_true, s, true);
                (c + a * p, [a * du0, a * ds, 1.0, p], sig * sig)
            },
            lo..hi,
        );
        let mut rng = SplitMix64(42);
        let trials = 2000;
        let mut est = Vec::new();
        let mut sig_rep = Vec::new();
        let base = closed_form_edge(n, u_true, s, c, a);
        let opts = DetectOptions {
            window_half_px: w,
            ..Default::default()
        };
        for _ in 0..trials {
            let t: Vec<f64> = base.iter().map(|v| v + sig * rng.normal()).collect();
            let es = detect(&corrected(t, None), &opts, None, &[]);
            assert_eq!(es.len(), 1);
            est.push(es[0].u_px);
            sig_rep.push(es[0].sigma_px);
        }
        let mean = est.iter().sum::<f64>() / trials as f64;
        let var = est.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (trials - 1) as f64;
        let ratio = var / crlb;
        // Sampling 95 % interval of a variance from 2000 samples: ±6.2 %; allow 15 %.
        eprintln!(
            "gaussian: var/CRLB = {ratio:.3}, sqrt(CRLB) = {:.5} px",
            crlb.sqrt()
        );
        assert!((0.85..1.15).contains(&ratio), "var/CRLB = {ratio}");
        assert!((mean - u_true).abs() < 4.0 * (crlb / trials as f64).sqrt());
        // Reported σ agrees with the bound.
        let s_mean = sig_rep.iter().sum::<f64>() / trials as f64;
        assert!(
            (s_mean / crlb.sqrt() - 1.0).abs() < 0.1,
            "σ_rep/√CRLB = {}",
            s_mean / crlb.sqrt()
        );
    }

    #[test]
    fn erf_fit_variance_attains_cramer_rao_bound_poisson_noise() {
        // Reference: Poisson Fisher information I = Σ (∂μᵢ)(∂μᵢ)ᵀ/μᵢ (Kay Vol. 1,
        // §3.9 general form; e.g. Ober, Ram & Ward, Biophys. J. 86 (2004) eq. 5 for
        // photon-limited localisation). IRLS on the model variance approximates ML.
        let (s, n_open, n_dark) = (2.0, 4000.0, 50.0); // electrons per pixel
        let n = 200;
        let u_true: f64 = 100.61;
        let w = 10.0;
        let lo = (u_true - w).ceil() as usize;
        let hi = (u_true + w).floor() as usize + 1;
        // Model in t units with scale = n_open: μ_e = n_open·t, var_t = μ_e/n_open².
        let c = n_dark / n_open;
        let a = 1.0 - c;
        let crlb = crlb_u0(
            &|u| {
                let (p, du0, ds) = erf_esf(u, u_true, s, true);
                let mu = c + a * p;
                (mu, [a * du0, a * ds, 1.0, p], mu / n_open)
            },
            lo..hi,
        );
        let nm = NoiseModel {
            read_var: 0.0,
            gain: 1.0,
        };
        let base = closed_form_edge(n, u_true, s, c, a);
        let mut rng = SplitMix64(1234);
        let trials = 2000;
        let mut est = Vec::new();
        let opts = DetectOptions {
            window_half_px: w,
            noise: Some(nm),
            ..Default::default()
        };
        for _ in 0..trials {
            let e: Vec<f64> = base.iter().map(|v| rng.poisson(v * n_open)).collect();
            let t: Vec<f64> = e.iter().map(|v| v / n_open).collect();
            let var: Vec<f64> = e.iter().map(|v| v.max(1.0) / (n_open * n_open)).collect();
            let mut cc = corrected(t, Some(var));
            cc.scale = vec![n_open; n];
            let es = detect(&cc, &opts, None, &[]);
            assert_eq!(es.len(), 1);
            est.push(es[0].u_px);
        }
        let mean = est.iter().sum::<f64>() / trials as f64;
        let var = est.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (trials - 1) as f64;
        let ratio = var / crlb;
        eprintln!(
            "poisson: var/CRLB = {ratio:.3}, sqrt(CRLB) = {:.5} px",
            crlb.sqrt()
        );
        assert!(
            (0.85..1.2).contains(&ratio),
            "var/CRLB = {ratio}, crlb σ = {}",
            crlb.sqrt()
        );
        assert!(
            (mean - u_true).abs() < 4.0 * (crlb / trials as f64).sqrt(),
            "bias {}",
            mean - u_true
        );
    }

    #[test]
    fn two_edge_model_resolves_thin_wire() {
        // Reference: closed form — a wire shadow of width w is the difference of two
        // pixel-integrated erf edges, t = 1 − [P(u;u₁) − P(u;u₂)]; a 0.1 mm wire at the
        // 16 µm object pixel of params/tls1.yaml is 6.25 px wide.
        let s = 2.0;
        for (u1, u2) in [(300.2, 306.45), (300.0, 312.0), (300.7, 304.2)] {
            let t: Vec<f64> = (0..700)
                .map(|k| {
                    let k = k as f64;
                    1.0 - (erf_esf(k, u1, s, true).0 - erf_esf(k, u2, s, true).0)
                })
                .collect();
            let opts = DetectOptions::default();
            let es = detect(&corrected(t, None), &opts, None, &[]);
            assert_eq!(es.len(), 2, "{u1} {u2}: {es:?}");
            assert!((es[0].u_px - u1).abs() < 0.005, "{:?}", es[0]);
            assert!((es[1].u_px - u2).abs() < 0.005, "{:?}", es[1]);
            assert_eq!(es[0].polarity, -1);
            assert_eq!(es[1].polarity, 1);
            assert!(es[0].paired);
        }
    }

    #[test]
    fn threshold_method_on_linear_ramp_is_exact() {
        // Reference: closed form — on a linear ramp the interpolated 50 % crossing is
        // exact; ramp from 0 to 1 over pixels 100..110 has its 50 % point at 105.0+φ.
        for k in 0..10 {
            let ph = k as f64 / 10.0;
            let t: Vec<f64> = (0..300)
                .map(|i| ((i as f64 - 100.0 - ph) / 10.0).clamp(0.0, 1.0))
                .collect();
            let opts = DetectOptions {
                method: Method::Thr,
                window_half_px: 12.0,
                ..Default::default()
            };
            let es = detect(&corrected(t, None), &opts, None, &[]);
            assert_eq!(es.len(), 1);
            assert!((es[0].u_px - (105.0 + ph)).abs() < 1e-9, "{}", es[0].u_px);
        }
    }

    #[test]
    fn template_fit_matches_erf_when_template_is_erf() {
        // Reference: closed form — a template sampled from the same pixel-integrated
        // erf ESF must reproduce the erf fit (interpolation error only, < 0.005 px).
        let s = 2.0;
        let step = 0.05;
        let half = 12.0;
        let nb = (2.0 * half / step) as usize + 1;
        let esf: Vec<f64> = (0..nb)
            .map(|k| erf_esf(-half + k as f64 * step, 0.0, s, true).0)
            .collect();
        let tp = Template {
            step_px: step,
            d0_px: -half,
            esf,
            sigma_px: s,
            n_edges: 1,
            width_u_px: Vec::new(),
            width_px: Vec::new(),
        };
        let opts = DetectOptions {
            method: Method::Tpl,
            ..Default::default()
        };
        for k in 0..10 {
            let u0 = 250.0 + k as f64 / 10.0;
            let t = closed_form_edge(600, u0, s, 1.0, -1.0);
            let es = detect(&corrected(t, None), &opts, Some(&tp), &[]);
            assert_eq!(es.len(), 1);
            assert_eq!(es[0].method, Method::Tpl);
            assert!((es[0].u_px - u0).abs() < 0.005, "{}", es[0].u_px - u0);
        }
    }

    #[test]
    fn template_build_from_sparse_phases_and_varying_width() {
        // Reference: closed form — pixel-integrated erf edges (`closed_form_edge`) at 10
        // field positions whose σ runs linearly from 2.1 to 2.6 px (the range of the TLS-1
        // trace, docs/sim/report.md item 9). Like a calibration capture, each position
        // covers only ±0.07 px of subpixel phase (pin run-out over one revolution, 125
        // frames). Issue #42: the template must match the erf ESF of the median σ to
        // ≤ 0.003 (stretching a pixel-integrated ESF changes its variance by
        // (1/12)(1 − σ̃²/σ²) ≤ 0.02 px², ≤ 0.001 in E), and a `tpl` fit of fresh edges
        // between the calibration positions, at any phase, must land within 0.005 px.
        let sig = |u: f64| 2.1 + 0.5 * (u - 100.0) / 3400.0;
        let mut samples = Vec::new();
        for i in 0..10 {
            let base = 100.0 + 377.0 * i as f64 + (0.618 * i as f64).fract();
            for f in 0..125 {
                let u0 = base + 0.07 * (f as f64 * core::f64::consts::TAU / 125.0).sin();
                let s = sig(base);
                let t = closed_form_edge(3700, u0, s, 0.1, 0.8);
                let e = Edge {
                    u_px: u0,
                    sigma_px: 0.0,
                    polarity: 1,
                    method: Method::Fit,
                    flags: 0,
                    width_px: s,
                    contrast: 0.8,
                    level: 0.1,
                    chi2_red: 1.0,
                    paired: false,
                };
                esf_samples(&t, &e, 12.0, &mut samples);
            }
        }
        let tp = Template::build(&samples, 12.0, 0.1).expect("template");
        assert_eq!(tp.width_px.len(), 10);
        let sm = tp.sigma_px;
        for k in 0..=240 {
            let d = -12.0 + 0.1 * k as f64;
            let want = erf_esf(d, 0.0, sm, true).0;
            assert!(
                (tp.eval(d).0 - want).abs() < 3e-3,
                "d {d}: {} vs {want}",
                tp.eval(d).0
            );
        }
        let opts = DetectOptions {
            method: Method::Tpl,
            ..Default::default()
        };
        for k in 0..10 {
            let u0 = 1990.0 + k as f64 / 10.0;
            assert!((tp.sigma_px / tp.scale_at(u0) - sig(u0)).abs() < 0.01);
            let t = closed_form_edge(3700, u0, sig(u0), 0.1, 0.8);
            let es = detect(&corrected(t, None), &opts, Some(&tp), &[]);
            assert_eq!(es.len(), 1);
            assert!((es[0].u_px - u0).abs() < 0.005, "{}", es[0].u_px - u0);
        }
    }

    /// Edge of a pin (dark below u0) with an opaque speck on the receiver window that
    /// arrived after the flat: it removes fz of the light over its blur disc of 23 px
    /// centred `off` px from the edge (geometric model; 50 µm speck at Y = 62 mm, NA 0.003,
    /// 0.1 mm slot, 16 µm per object pixel: fz = 50/(100 + 2·0.003·62000) = 10.6 %).
    fn speck_frame(n: usize, u0: f64, off: f64) -> Vec<f64> {
        let fz = 50.0 / (100.0 + 2.0 * 0.003 * 62_000.0);
        let s = 2.0;
        let edge = closed_form_edge(n, u0, s, 0.0, 1.0);
        let (a, b) = (u0 + off - 11.5, u0 + off + 11.5);
        (0..n)
            .map(|k| {
                let k = k as f64;
                edge[k as usize] * (1.0 - fz * (norm_cdf((k - a) / s) - norm_cdf((k - b) / s)))
            })
            .collect()
    }

    #[test]
    fn speck_after_flat_is_flagged_when_it_biases_the_edge() {
        // Reference: closed-form pixel-integrated erf edge times a blurred top-hat speck
        // shadow (geometric optics; speck size and window distance from
        // sim/e2e/study_imaging.py, issue #4). Every speck position that moves the fitted
        // edge by more than 0.03 px (0.5 µm at 16 µm/px) must set bit 6, except a speck
        // centred 1–14 px on the dark side: its shadow covers the transition from the
        // dark side and ends within 10 px into the bright side, where the real ESF wing
        // still rises, and one frame cannot tell it from a shifted edge (fitted width
        // changes < 3 %; issue #38: caught across frames by crate::temporal). Without a speck
        // and with shot noise of 0.3 % (≈ 1e5 e⁻ open beam, the predicted full well) the
        // flag may fire in at most 1 % of frames.
        let n = 400;
        let u0 = 200.37;
        let opts = DetectOptions::default();
        let clean = detect(&corrected(speck_frame(n, u0, 1e9), None), &opts, None, &[]);
        assert_eq!(clean.len(), 1);
        assert_eq!(clean[0].flags, 0);
        let mut worst_unflagged: f64 = 0.0;
        let mut worst_blind: f64 = 0.0;
        for off in -40..=40 {
            let e = detect(
                &corrected(speck_frame(n, u0, off as f64), None),
                &opts,
                None,
                &[],
            );
            assert_eq!(e.len(), 1, "off {off}");
            let bias = e[0].u_px - clean[0].u_px;
            if e[0].flags & flags::CONTAMINATION == 0 {
                if (-14..=-1).contains(&off) {
                    worst_blind = worst_blind.max(bias.abs());
                } else {
                    worst_unflagged = worst_unflagged.max(bias.abs());
                }
            }
        }
        assert!(
            worst_unflagged < 0.03,
            "unflagged bias {worst_unflagged} px"
        );
        // The blind zone is reported, not hidden: 0.31 px = 5.0 µm at 16 µm/px.
        assert!(worst_blind < 0.32, "blind-zone bias {worst_blind} px");
        let mut rng = SplitMix64(3);
        let sig = 0.003;
        let mut alarms = 0;
        for _ in 0..1000 {
            let t: Vec<f64> = speck_frame(n, u0, 1e9)
                .iter()
                .map(|v| v + sig * v.max(0.05).sqrt() * rng.normal())
                .collect();
            let var: Vec<f64> = t.iter().map(|v| sig * sig * v.max(0.05)).collect();
            let e = detect(&corrected(t, Some(var)), &opts, None, &[]);
            if e.iter().any(|e| e.flags & flags::CONTAMINATION != 0) {
                alarms += 1;
            }
        }
        assert!(alarms <= 10, "{alarms} false alarms in 1000 frames");
    }

    #[test]
    fn reported_sigma_matches_spread_with_esf_mismatch() {
        // Reference: Monte-Carlo spread of the estimate (the definition of its standard
        // deviation) and Numerical Recipes 3rd ed. §15.4.1: with absolute weights the
        // covariance is (JᵀWJ)⁻¹ and must not be scaled by χ²_red. The edge has a slow
        // wing the erf model cannot follow, t = Φ((u−u0)/s)·(1 − 0.15·s/(s + |u−u0|)) on
        // the bright side (shape of the simulated real-ray ESF, issue #6), so χ²_red ≫ 1
        // while the noise (σ = 0.003, known) sets the spread. Reported σ / observed std
        // must lie in 0.85–1.15 for `fit` and `thr` (sampling error of the std from 1000
        // trials: ±4.5 % at 95 %).
        let (s, sig, u0) = (2.0, 0.003, 100.37);
        let n = 200;
        let base: Vec<f64> = closed_form_edge(n, u0, s, 0.0, 1.0)
            .iter()
            .enumerate()
            .map(|(k, v)| {
                let d = (k as f64 - u0).max(0.0);
                v * (1.0 - 0.15 * s / (s + d))
            })
            .collect();
        for method in [Method::Fit, Method::Thr] {
            let opts = DetectOptions {
                method,
                ..Default::default()
            };
            let mut rng = SplitMix64(9);
            let (mut est, mut rep, mut chi) = (Vec::new(), Vec::new(), Vec::new());
            for _ in 0..1000 {
                let t: Vec<f64> = base.iter().map(|v| v + sig * rng.normal()).collect();
                let var = vec![sig * sig; n];
                let es = detect(&corrected(t, Some(var)), &opts, None, &[]);
                assert_eq!(es.len(), 1);
                est.push(es[0].u_px);
                rep.push(es[0].sigma_px);
                chi.push(es[0].chi2_red);
            }
            let m = est.iter().sum::<f64>() / est.len() as f64;
            let sd = (est.iter().map(|x| (x - m).powi(2)).sum::<f64>() / 999.0).sqrt();
            let ratio = median(&rep) / sd;
            if method == Method::Fit {
                assert!(
                    median(&chi) > 2.0,
                    "mismatch too small: χ² {}",
                    median(&chi)
                );
            }
            assert!(
                (0.85..1.15).contains(&ratio),
                "{method:?}: σ_rep/std = {ratio}"
            );
        }
    }
}
