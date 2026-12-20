//! First-harmonic fit over the spindle angle.
//!
//! For a round section of radius R whose centre is offset by e from the spindle axis
//! (phase φ), the silhouette edge seen by a fixed head is, to first order in e/R,
//! `x(θ) = c + R + e·cos(θ − φ)` (closed form; the next term is −e²sin²(θ−φ)/(2R)).
//! Writing `e·cos(θ−φ) = α cosθ + β sinθ` makes the fit linear:
//! `x = c' + α cosθ + β sinθ`, e = √(α² + β²), φ = atan2(β, α).
//! Circular run-out (ISO 1101:2017 §18.15, total indicator movement) of a pure
//! eccentricity is 2e.

use crate::math::lstsq;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Harmonic {
    /// Mean term c' (= c + R).
    pub mean: f64,
    /// Eccentricity e (same unit as x).
    pub ecc: f64,
    /// Phase φ (rad, in (−π, π]).
    pub phase: f64,
    /// RMS of the residuals after the fit.
    pub rms_resid: f64,
    /// Standard error of `mean` and of `ecc` from the fit covariance.
    pub se_mean: f64,
    pub se_ecc: f64,
    pub n: usize,
}

/// Largest gap (rad) between consecutive angles on the circle.
pub fn max_gap(theta: &[f64]) -> f64 {
    if theta.is_empty() {
        return core::f64::consts::TAU;
    }
    let mut a: Vec<f64> = theta
        .iter()
        .map(|t| t.rem_euclid(core::f64::consts::TAU))
        .collect();
    a.sort_by(|x, y| x.partial_cmp(y).unwrap());
    let mut g = a[0] + core::f64::consts::TAU - a[a.len() - 1];
    for w in a.windows(2) {
        g = g.max(w[1] - w[0]);
    }
    g
}

/// Fit `x = c + α cosθ + β sinθ`. Needs ≥ 4 samples and angular coverage with no gap
/// larger than `max_gap_rad` (otherwise `None`: the first harmonic is not separable
/// from the mean).
pub fn fit_first_harmonic(theta: &[f64], x: &[f64], max_gap_rad: f64) -> Option<Harmonic> {
    let n = theta.len();
    if n < 4 || n != x.len() || max_gap(theta) > max_gap_rad {
        return None;
    }
    let mut a = Vec::with_capacity(3 * n);
    for &t in theta {
        a.extend_from_slice(&[1.0, t.cos(), t.sin()]);
    }
    let r = lstsq(&a, x, n, 3)?;
    let (al, be) = (r.x[1], r.x[2]);
    let ecc = al.hypot(be);
    let dof = (n as f64 - 3.0).max(1.0);
    let s2 = r.rss / dof;
    let se_mean = (r.cov[0] * s2).sqrt();
    // σ(e) by linear propagation: ∂e/∂α = α/e, ∂e/∂β = β/e.
    let se_ecc = if ecc > 0.0 {
        let (ua, ub) = (al / ecc, be / ecc);
        ((ua * ua * r.cov[4] + 2.0 * ua * ub * r.cov[5] + ub * ub * r.cov[8]) * s2).sqrt()
    } else {
        ((r.cov[4] + r.cov[8]) * 0.5 * s2).sqrt()
    };
    Some(Harmonic {
        mean: r.x[0],
        ecc,
        phase: be.atan2(al),
        rms_resid: (r.rss / n as f64).sqrt(),
        se_mean,
        se_ecc,
        n,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::SplitMix64;
    use core::f64::consts::{PI, TAU};

    #[test]
    fn recovers_known_eccentricity_closed_form() {
        // Reference: closed form x = c + R + e·cos(θ − φ) (module doc), with
        // c = 0.002 mm, R = 10 mm, e = 0.0125 mm, φ = 0.7 rad; noiseless, uniform θ.
        let (c, r, e, phi) = (0.002, 10.0, 0.0125, 0.7);
        let th: Vec<f64> = (0..240).map(|k| k as f64 * TAU / 240.0).collect();
        let x: Vec<f64> = th.iter().map(|t| c + r + e * (t - phi).cos()).collect();
        let h = fit_first_harmonic(&th, &x, PI).unwrap();
        assert!((h.mean - (c + r)).abs() < 1e-12);
        assert!((h.ecc - e).abs() < 1e-12);
        assert!((h.phase - phi).abs() < 1e-9);
        // Circular run-out of a pure eccentricity = 2e (ISO 1101 total indicator movement).
        assert!((2.0 * h.ecc - 0.025).abs() < 1e-12);
    }

    #[test]
    fn recovers_eccentricity_with_noise_and_uneven_theta() {
        // Reference: same closed form, random θ over 1.5 revolutions and 1 µm Gaussian
        // noise; the LS estimate must lie within 4 standard errors of the truth.
        let (c, r, e, phi) = (0.0, 5.0, 0.004, -2.0);
        let mut rng = SplitMix64(3);
        let th: Vec<f64> = (0..400).map(|_| rng.uniform() * 1.5 * TAU).collect();
        let x: Vec<f64> = th
            .iter()
            .map(|t| c + r + e * (t - phi).cos() + 0.001 * rng.normal())
            .collect();
        let h = fit_first_harmonic(&th, &x, PI).unwrap();
        assert!((h.ecc - e).abs() < 4.0 * h.se_ecc, "{h:?}");
        assert!((h.mean - r).abs() < 4.0 * h.se_mean);
        // Theoretical SE of the mean for n = 400, σ = 1 µm is 0.05 µm.
        assert!((h.se_mean - 0.001 / 20.0).abs() < 0.2 * 0.001 / 20.0);
    }

    #[test]
    fn refuses_insufficient_coverage() {
        // Reference: with all samples within a quarter turn the harmonic and the mean
        // are not separable (design matrix nearly rank-deficient) — must refuse.
        let th: Vec<f64> = (0..50).map(|k| k as f64 * 0.03).collect();
        let x = vec![1.0; 50];
        assert!(fit_first_harmonic(&th, &x, PI).is_none());
    }
}
