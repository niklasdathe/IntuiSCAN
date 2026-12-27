//! Swept-pin calibration (issue #103): a fine map of the field from certified pins that
//! are moved across it to positions nobody has to know.
//!
//! Each frame that shows both edges of a pin gives one equation, free of the position:
//!
//! ```text
//! x_h(u_top) − x_h(u_bottom) − 2b − δ = D
//! ```
//!
//! with `b` the edge-side bias and `δ` the error of the certificate (one per artifact,
//! prior N(0, u_D)). The ordinary captures of pins on the spindle axis fix the
//! centerline: `x_h(u) − X_c − s·b − s·δ/2 = X₀ ± D/2`. The map is a straight line plus a
//! uniform cubic B-spline with one knot per millimetre, held smooth by a prior on its
//! third differences (P-spline, Eilers & Marx, Statistical Science 11, 1996). The size of
//! that prior is the one with the largest marginal likelihood (Bishop, Pattern
//! Recognition and Machine Learning, §3.5).
//!
//! A pin of diameter D cannot see a map error whose period divides D: both edges move
//! alike. Nothing in the data shows such an error, and the smoothness prior then takes the
//! field for smooth, so the stated uncertainty does **not** contain it. The set of pins is
//! therefore checked by itself ([`blind_pitches`]) and a gap is reported as a warning.

use crate::calib::{Artifact, CalCapture, FieldMap, MethodMap, Observation, Pin, SIGMA_FLOOR_MM};
use crate::edge::{Edge, Method};
use crate::math::{cholesky_solve, median, spd_inverse};

/// Knot spacing (px): 1 mm on the object at 16 µm/px.
pub const KNOT_PX: f64 = 62.0;
/// Prior standard deviation of the edge-side bias (mm). Assumed: 5 µm, above every
/// predicted bias (docs/sim/report.md §4).
const SIGMA_BIAS_MM: f64 = 5e-3;
/// Standard uncertainty of X (µm) above which the calibration warns: half of 3 µm on the
/// diameter at k = 2.
pub const WARN_U_UM: f64 = 0.75;

/// Uniform cubic B-spline basis at `t` in units of knots, for `n` intervals: the first
/// index and the four values with their derivatives (de Boor, A Practical Guide to
/// Splines). Beyond the ends the spline continues as a straight line.
fn basis(t: f64, n: usize) -> (usize, [f64; 4], [f64; 4]) {
    let c = t.clamp(0.0, n as f64);
    let i = (c.floor() as usize).min(n - 1);
    let x = c - i as f64;
    let y = 1.0 - x;
    let d = [
        -y * y / 2.0,
        (3.0 * x * x - 4.0 * x) / 2.0,
        (-3.0 * x * x + 2.0 * x + 1.0) / 2.0,
        x * x / 2.0,
    ];
    let mut v = [
        y * y * y / 6.0,
        (3.0 * x * x * x - 6.0 * x * x + 4.0) / 6.0,
        (-3.0 * x * x * x + 3.0 * x * x + 3.0 * x + 1.0) / 6.0,
        x * x * x / 6.0,
    ];
    for (a, b) in v.iter_mut().zip(d) {
        *a += (t - c) * b;
    }
    (i, v, d)
}

impl FieldMap {
    /// Correction (mm) and its derivative (mm/px) at `u`.
    pub fn eval(&self, u: f64) -> (f64, f64) {
        let n = self.c_mm.len() - 3;
        let (i, v, d) = basis((u - self.u0_px) / self.step_px, n);
        let dot = |w: [f64; 4]| {
            w.iter()
                .zip(&self.c_mm[i..])
                .map(|(a, b)| a * b)
                .sum::<f64>()
        };
        (dot(v), dot(d) / self.step_px)
    }

    /// Standard uncertainty of X (mm) at `u`, interpolated between the knots.
    pub fn uncertainty_mm(&self, u: f64) -> f64 {
        let n = self.u_mm.len() - 1;
        let t = ((u - self.u0_px) / self.step_px).clamp(0.0, n as f64);
        let i = (t.floor() as usize).min(n - 1);
        self.u_mm[i] + (t - i as f64) * (self.u_mm[i + 1] - self.u_mm[i])
    }
}

/// Smallest gain of a usable set of pins, see [`blind_pitches`].
const MIN_GAIN: f64 = 0.5;

/// Pitches (mm, 5–60, where the waviness of glass lies) that swept pins of these
/// diameters hardly see. A ripple `A sin(2πx/p)` changes the distance of the two edges by
/// at most `2A |sin(πD/p)|`; a pitch is blind when that gain is below 0.5 for every pin.
/// Returned as ranges.
pub fn blind_pitches(diameters: &[f64]) -> Vec<[f64; 2]> {
    let mut out: Vec<[f64; 2]> = Vec::new();
    let mut open = false;
    for i in 0..=1100 {
        let p = 5.0 + 0.05 * i as f64;
        let g = diameters
            .iter()
            .map(|d| 2.0 * (core::f64::consts::PI * d / p).sin().abs())
            .fold(0.0, f64::max);
        if g < MIN_GAIN {
            match out.last_mut().filter(|_| open) {
                Some(r) => r[1] = p,
                None => out.push([p, p]),
            }
        }
        open = g < MIN_GAIN;
    }
    out
}

/// One frame of a sweep: positions of the two edges and the σ of their distance (px).
struct Pair {
    top: f64,
    bottom: f64,
    sigma_px: f64,
    artifact: usize,
}

fn pairs(caps: &[CalCapture], m: Method, o: i8, ids: &[&Artifact]) -> Vec<Pair> {
    let mut out = Vec::new();
    for c in caps.iter().filter(|c| c.sweep) {
        let Some(k) = ids.iter().position(|a| a.id == c.artifact.id) else {
            continue;
        };
        for f in c.edges.get(&m).into_iter().flatten() {
            let e: Vec<&Edge> = f.edges.iter().filter(|e| e.flags == 0).collect();
            if e.len() != 2 || f.edges.len() != 2 || e[0].polarity == e[1].polarity {
                continue;
            }
            let (t, b) = if e[0].polarity == o {
                (e[0], e[1])
            } else {
                (e[1], e[0])
            };
            // The shadow lies between the edges: the top edge is on the side of larger X.
            if (t.u_px - b.u_px) * (o as f64) <= 0.0 {
                continue;
            }
            let s = t.sigma_px.hypot(b.sigma_px);
            out.push(Pair {
                top: t.u_px,
                bottom: b.u_px,
                sigma_px: if s.is_finite() { s } else { 0.0 },
                artifact: k,
            });
        }
    }
    out
}

/// Normal equations `A x = r` with the sum of squares of the right-hand side.
struct Normal {
    n: usize,
    a: Vec<f64>,
    r: Vec<f64>,
    yy: f64,
}

impl Normal {
    fn add(&mut self, row: &[(usize, f64)], y: f64, sigma: f64) {
        let w = 1.0 / (sigma * sigma);
        for &(i, vi) in row {
            for &(j, vj) in row {
                self.a[i * self.n + j] += w * vi * vj;
            }
            self.r[i] += w * vi * y;
        }
        self.yy += w * y * y;
    }
}

/// ln det of a symmetric positive definite matrix.
fn ln_det(a: &[f64], n: usize) -> Option<f64> {
    let mut l = a.to_vec();
    let mut s = 0.0;
    for k in 0..n {
        let p = l[k * n + k];
        if p <= 0.0 || !p.is_finite() {
            return None;
        }
        s += p.ln();
        for i in k + 1..n {
            let f = l[i * n + k] / p;
            for j in k + 1..n {
                l[i * n + j] -= f * l[k * n + j];
            }
        }
    }
    Some(s)
}

/// Fit the map of one method from the axis observations `obs` and the sweeps in `caps`.
pub fn fit_sweep_map(
    caps: &[CalCapture],
    m: Method,
    o: i8,
    mut obs: Vec<Observation>,
    u_ref: f64,
    u_half: f64,
    warnings: &mut Vec<String>,
) -> Option<MethodMap> {
    let label = m.as_str();
    let mut ids: Vec<&Artifact> = Vec::new();
    let mut pins: Vec<&Pin> = Vec::new();
    for a in caps.iter().map(|c| c.artifact) {
        if let (Some(p), false) = (a.pin(), ids.iter().any(|b| b.id == a.id)) {
            ids.push(a);
            pins.push(p);
        }
    }
    let ps = pairs(caps, m, o, &ids);
    if ps.len() < 10 || obs.is_empty() {
        warnings.push(format!(
            "{label}: sweep calibration needs 10 or more two-edge frames and a pin on the axis, no map"
        ));
        return None;
    }
    // Straight line: scale from the pins, zero at u_ref.
    let k0 = median(
        &ps.iter()
            .map(|p| pins[p.artifact].diameter_mm / (p.top - p.bottom))
            .collect::<Vec<_>>(),
    );
    let all_u = || {
        ps.iter()
            .flat_map(|p| [p.top, p.bottom])
            .chain(obs.iter().map(|o| o.u_px))
    };
    let u0 = all_u().fold(f64::INFINITY, f64::min);
    let u1 = all_u().fold(f64::NEG_INFINITY, f64::max);
    let nk = ((u1 - u0) / KNOT_PX).ceil().max(4.0) as usize;
    let step = (u1 - u0) / nk as f64;
    let ns = nk + 3;
    let (ix, ib, id) = (ns, ns + 1, ns + 2);
    let n = id + ids.len();
    let spline = |u: f64, f: f64| -> [(usize, f64); 4] {
        let (i, v, _) = basis((u - u0) / step, nk);
        core::array::from_fn(|k| (i + k, f * v[k]))
    };

    let mut h = Normal {
        n,
        a: vec![0.0; n * n],
        r: vec![0.0; n],
        yy: 0.0,
    };
    for p in &ps {
        let mut row = spline(p.top, 1.0).to_vec();
        row.extend(spline(p.bottom, -1.0));
        row.extend([(ib, -2.0), (id + p.artifact, -1.0)]);
        let y = pins[p.artifact].diameter_mm - k0 * (p.top - p.bottom);
        h.add(
            &row,
            y,
            (k0 * p.sigma_px).hypot(SIGMA_FLOOR_MM * core::f64::consts::SQRT_2),
        );
    }
    let axis_row = |ob: &Observation| -> (Vec<(usize, f64)>, f64, f64) {
        let s = if ob.edge == "top" { 1.0 } else { -1.0 };
        let mut row = spline(ob.u_px, 1.0).to_vec();
        row.extend([(ix, -1.0), (ib, -s)]);
        let mut sigma = (k0 * ob.u_se_px).hypot(SIGMA_FLOOR_MM);
        match ids.iter().position(|a| a.id == ob.artifact) {
            Some(k) => row.push((id + k, -0.5 * s)),
            None => sigma = sigma.hypot(ob.u_x_um * 1e-3),
        }
        (row, ob.x_mm - k0 * (ob.u_px - u_ref), sigma)
    };
    for ob in &obs {
        let (row, y, s) = axis_row(ob);
        h.add(&row, y, s);
    }
    // x_h(u_ref) = 0 only fixes how a constant is shared with X_c.
    h.add(&spline(u_ref, 1.0), 0.0, 1e-5);
    h.add(&[(ib, 1.0)], 0.0, SIGMA_BIAS_MM);
    for (k, p) in pins.iter().enumerate() {
        h.add(
            &[(id + k, 1.0)],
            0.0,
            (p.u_diameter_um * 1e-3).max(SIGMA_FLOOR_MM * 0.1),
        );
    }

    // Smoothness prior, its size by marginal likelihood.
    let with_prior = |tau: f64| {
        let mut a = h.a.clone();
        let w = 1.0 / (tau * tau);
        for i in 0..ns - 3 {
            let d = [-1.0, 3.0, -3.0, 1.0];
            for p in 0..4 {
                for q in 0..4 {
                    a[(i + p) * n + i + q] += w * d[p] * d[q];
                }
            }
        }
        a
    };
    let mut best: Option<(f64, f64, Vec<f64>, Vec<f64>)> = None;
    for e in 0..=20 {
        let tau = 10f64.powf(-7.0 + 0.25 * e as f64);
        let a = with_prior(tau);
        let (Some(x), Some(ld)) = (cholesky_solve(&a, &h.r, n), ln_det(&a, n)) else {
            continue;
        };
        let q = h.yy - x.iter().zip(&h.r).map(|(a, b)| a * b).sum::<f64>();
        let l = -0.5 * (q + ld) - (ns - 3) as f64 * tau.ln();
        if best.as_ref().is_none_or(|b| l > b.0) {
            best = Some((l, tau, x, a));
        }
    }
    let Some((_, tau, x, a)) = best else {
        warnings.push(format!("{label}: sweep calibration is singular, no map"));
        return None;
    };
    let cov = spd_inverse(&a, n)?;

    // Residuals: frames of the sweeps and axis observations.
    let dot = |row: &[(usize, f64)]| row.iter().map(|&(i, v)| v * x[i]).sum::<f64>();
    let (mut ss, mut chi2) = (0.0, 0.0);
    for p in &ps {
        let mut row = spline(p.top, 1.0).to_vec();
        row.extend(spline(p.bottom, -1.0));
        row.extend([(ib, -2.0), (id + p.artifact, -1.0)]);
        let r = pins[p.artifact].diameter_mm - k0 * (p.top - p.bottom) - dot(&row);
        ss += r * r;
        chi2 += (r / (k0 * p.sigma_px).hypot(SIGMA_FLOOR_MM * core::f64::consts::SQRT_2)).powi(2);
    }
    let resid: Vec<f64> = obs
        .iter()
        .map(|ob| {
            let (row, y, s) = axis_row(ob);
            let r = y - dot(&row);
            ss += r * r;
            chi2 += (r / s).powi(2);
            r
        })
        .collect();
    let n_obs = ps.len() + obs.len();
    let chi2_red = chi2 / (n_obs as f64 - n as f64).max(1.0);
    for (ob, r) in obs.iter_mut().zip(resid) {
        ob.resid_um = r * 1e3;
    }

    // Uncertainty of X of a top edge at every knot.
    let scale = chi2_red.max(1.0);
    let u_mm: Vec<f64> = (0..=nk)
        .map(|k| {
            let mut g = spline(u0 + k as f64 * step, 1.0).to_vec();
            g.extend([(ix, -1.0), (ib, -1.0)]);
            let mut v = 0.0;
            for &(i, gi) in &g {
                for &(j, gj) in &g {
                    v += gi * cov[i * n + j] * gj;
                }
            }
            (v.max(0.0) * scale).sqrt()
        })
        .collect();
    let worst = u_mm.iter().cloned().fold(0.0, f64::max) * 1e3;
    if worst > WARN_U_UM {
        warnings.push(format!(
            "{label}: the map is uncertain by up to {worst:.2} um (k = 1): sweep more frames"
        ));
    }
    let mut swept: Vec<f64> = ps.iter().map(|p| pins[p.artifact].diameter_mm).collect();
    swept.sort_by(f64::total_cmp);
    swept.dedup();
    let blind = blind_pitches(&swept);
    if !blind.is_empty() {
        let r: Vec<String> = blind
            .iter()
            .map(|b| format!("{:.1}-{:.1}", b[0], b[1]))
            .collect();
        warnings.push(format!(
            "{label}: the swept pins cannot see waviness of {} mm pitch, and the stated uncertainty leaves it out: sweep another pin whose diameter is no simple fraction of the others",
            r.join(", ")
        ));
    }
    Some(MethodMap {
        degree: 1,
        coeffs: vec![k0 * u_half],
        x_c_mm: x[ix],
        side_bias_mm: x[ib],
        side_bias_estimated: true,
        cov: Vec::new(),
        fit_rms_um: (ss / n_obs as f64).sqrt() * 1e3,
        cv_rms_um: -1.0,
        chi2_red,
        degree_scan: Vec::new(),
        observations: obs,
        field: Some(FieldMap {
            u0_px: u0,
            step_px: step,
            c_mm: x[..ns].to_vec(),
            u_mm,
            smoothness_mm: tau,
            blind_pitch_mm: blind,
            n_frames: ps.len(),
            sweeps: caps
                .iter()
                .filter(|c| c.sweep)
                .map(|c| c.name.clone())
                .collect(),
        }),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calib::Shape;
    use crate::calib::{calibrate, ArtifactSet, Calibration, ARTIFACTS_FORMAT};
    use crate::math::SplitMix64;
    use crate::pipeline::FrameEdges;
    use crate::raw::Source;
    use core::f64::consts::PI;
    use std::collections::BTreeMap;

    const BIAS: f64 = 0.8e-3;

    /// Closed-form head coordinate: 16 µm/px, 0.23 % cubic distortion (TLS-2e) and two
    /// ripples; the spindle axis lies 23.5 mm below the optical axis.
    fn x_of_u(u: f64, ripple: &[(f64, f64)]) -> f64 {
        let h = 0.016 * (u - 1823.5);
        let t = h / 29.0;
        23.5 + h * (1.0 + 2.3e-3 * t * t)
            + ripple
                .iter()
                .map(|(a, p)| a * (2.0 * PI * h / p + 0.7).sin())
                .sum::<f64>()
    }
    fn u_of_x(x: f64, ripple: &[(f64, f64)]) -> f64 {
        let (mut lo, mut hi) = (-300.0, 4000.0);
        for _ in 0..60 {
            let m = 0.5 * (lo + hi);
            if x_of_u(m, ripple) < x {
                lo = m
            } else {
                hi = m
            }
        }
        0.5 * (lo + hi)
    }

    fn art(d: f64) -> Artifact {
        Artifact {
            id: format!("d{d}"),
            shape: Shape::Pin(Pin {
                diameter_mm: d,
                u_diameter_um: 0.25,
                center_x_mm: 0.0,
            }),
            certificate: "simulated".into(),
        }
    }

    fn frames(
        d: f64,
        centres: &[f64],
        ripple: &[(f64, f64)],
        rng: &mut SplitMix64,
    ) -> Vec<FrameEdges> {
        const S: f64 = 0.025; // px, 0.4 µm
        centres
            .iter()
            .map(|c| {
                let mk = |x: f64, pol: i8, r: &mut SplitMix64| Edge {
                    u_px: u_of_x(x, ripple) + S * r.normal(),
                    sigma_px: S,
                    polarity: pol,
                    method: Method::Fit,
                    flags: 0,
                    width_px: 2.0,
                    contrast: 1.0,
                    level: 0.0,
                    chi2_red: 1.0,
                    paired: false,
                };
                // The estimator reads both edges b further out than they are.
                FrameEdges {
                    edges: vec![
                        mk(c - d / 2.0 - BIAS, -1, rng),
                        mk(c + d / 2.0 + BIAS, 1, rng),
                    ],
                    theta_rad: f64::NAN,
                    temp_head_c: 20.0,
                    temp_lens_c: 20.0,
                    frame: 0,
                    t_us: 0.0,
                    z_mm: -10.0,
                    aux_flags: 0,
                    light: None,
                }
            })
            .collect()
    }

    fn run(pins: &[f64], ripple: &[(f64, f64)]) -> Calibration {
        let mut rng = SplitMix64(103);
        let datum = art(1.0);
        let arts: Vec<Artifact> = pins.iter().map(|d| art(*d)).collect();
        let mut caps = vec![CalCapture {
            name: "datum".into(),
            artifact: &datum,
            edges: BTreeMap::from([(Method::Fit, frames(1.0, &[0.0; 100], ripple, &mut rng))]),
            sweep: false,
        }];
        for (a, &d) in arts.iter().zip(pins) {
            let (lo, hi) = (-5.3 + d / 2.0, 52.3 - d / 2.0);
            let c: Vec<f64> = (0..800)
                .map(|i| lo + (hi - lo) * i as f64 / 799.0)
                .collect();
            let mut f = frames(d, &c, ripple, &mut rng);
            // The pin then leaves the field on the far side: only its lower edge is seen.
            for i in 790..800 {
                let mut last = f[i].clone();
                last.edges.pop();
                f.push(last);
            }
            caps.push(CalCapture {
                name: a.id.clone(),
                artifact: a,
                edges: BTreeMap::from([(Method::Fit, f)]),
                sweep: true,
            });
        }
        let set = ArtifactSet {
            format: ARTIFACTS_FORMAT.into(),
            artifacts: arts.clone(),
            orientation: None,
        };
        calibrate(&caps, &set, 3648, None, None, "t", Source::Sim, "t", vec![]).unwrap()
    }

    /// Largest |X error| (µm) of top edges over X = −4…51 mm, and the largest stated u.
    fn worst(c: &Calibration, ripple: &[(f64, f64)]) -> (f64, f64) {
        let mut w = (0.0f64, 0.0f64);
        for i in 0..=220 {
            let x = -4.0 + 0.25 * i as f64;
            let u = u_of_x(x + BIAS, ripple);
            let (got, _, inside) = c.apply(Method::Fit, u, 1).unwrap();
            assert!(inside);
            w.0 = w.0.max((got - x).abs() * 1e3);
            w.1 = w.1.max(c.map_uncertainty(Method::Fit, u, 1).unwrap() * 1e3);
        }
        w
    }

    // Reference: closed form, the X(u) the edges were made from.
    #[test]
    fn swept_pins_map_a_wavy_field() {
        let ripple = [(1.5e-3, 17.0), (1.0e-3, 8.0)];
        let c = run(&[1.0, 7.0, 10.0, 50.0], &ripple);
        let (err, u) = worst(&c, &ripple);
        assert!(err < 0.75, "{err} µm");
        assert!(u < WARN_U_UM && err < 4.0 * u, "err {err}, u {u}");
        assert!(
            c.warnings.iter().all(|w| !w.contains("uncertain")),
            "{:?}",
            c.warnings
        );
    }

    // Reference: f(x + D) − f(x) = 0 for every f of period D: a Ø10 pin and a 50 mm block
    // carry no information on a 10 mm ripple, whatever the fit. The calibration must say so.
    #[test]
    fn pins_that_share_a_period_are_reported_as_blind() {
        let ripple = [(2.0e-3, 10.0)];
        let blind = run(&[10.0, 50.0], &ripple);
        assert!(worst(&blind, &ripple).0 > 1.5);
        assert!(blind.warnings.iter().any(|w| w.contains("cannot see")));
        let ranges = blind_pitches(&[10.0, 50.0]);
        for p in [5.0, 10.0] {
            assert!(ranges.iter().any(|r| r[0] <= p && p <= r[1]), "{ranges:?}");
        }
        assert!(blind_pitches(&[7.0, 10.0, 50.0]).is_empty());
        let seen = run(&[1.0, 7.0, 10.0, 50.0], &ripple);
        assert!(worst(&seen, &ripple).0 < 0.75);
        assert!(seen.warnings.is_empty(), "{:?}", seen.warnings);
    }

    // Reference: docs/formats/calib-v1.md documents every key; RFC 8259 §6: JSON has no NaN,
    // so a capture without an encoder (ecc_px NaN) is written as null and must read back.
    #[test]
    fn field_map_is_documented_and_reads_back() {
        let c = run(&[1.0, 10.0], &[]);
        let text = c.to_json();
        assert!(text.contains("\"ecc_px\": null"));
        let back = serde_json::from_str::<Calibration>(&text).unwrap();
        let (f0, f1) = (&c.maps["fit"].field, &back.maps["fit"].field);
        let (x0, x1) = (f0.as_ref().unwrap(), f1.as_ref().unwrap());
        assert!((x0.eval(500.0).0 - x1.eval(500.0).0).abs() < 1e-12);
        assert!(back.maps["fit"].observations[0].ecc_px.is_nan());
        let doc = include_str!("../../../docs/formats/calib-v1.md");
        let f = serde_json::to_value(c.maps["fit"].field.as_ref().unwrap()).unwrap();
        for k in f.as_object().unwrap().keys() {
            assert!(doc.contains(&format!("`{k}`")), "calib-v1.md lacks `{k}`");
        }
    }

    // Reference: de Boor, partition of unity: the B-splines sum to 1, their slopes to 0.
    #[test]
    fn spline_basis_is_a_partition_of_unity() {
        for t in [-0.7, 0.0, 0.3, 4.0, 6.99, 7.0, 7.5] {
            let (i, v, d) = basis(t, 7);
            assert!(i + 3 < 10);
            assert!((v.iter().sum::<f64>() - 1.0).abs() < 1e-12);
            assert!(d.iter().sum::<f64>().abs() < 1e-12);
        }
    }
}
