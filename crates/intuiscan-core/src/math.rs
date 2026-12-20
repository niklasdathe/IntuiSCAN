//! Numerical building blocks: error function, normal distribution, small dense linear
//! algebra, Householder least squares and a Levenberg–Marquardt solver.
//!
//! Everything here is plain `f64` arithmetic with no allocation-heavy dependencies so
//! the core stays host-independent (builds for `wasm32-unknown-unknown`).

use core::f64::consts::{PI, SQRT_2};

const FRAC_2_SQRT_PI: f64 = core::f64::consts::FRAC_2_SQRT_PI;

/// Error function.
///
/// For |x| < 3 the everywhere-positive series of Abramowitz & Stegun (1964) eq. 7.1.6,
/// `erf x = 2/√π · e^{-x²} · Σ 2ⁿ x^{2n+1} / (1·3·…·(2n+1))`, which has no cancellation;
/// for |x| ≥ 3 the complement from the continued fraction A&S 7.1.14.
pub fn erf(x: f64) -> f64 {
    if x.is_nan() {
        return f64::NAN;
    }
    let ax = x.abs();
    let v = if ax < 3.0 {
        let x2 = ax * ax;
        let mut term = ax;
        let mut sum = ax;
        let mut n = 0.0;
        loop {
            n += 1.0;
            term *= 2.0 * x2 / (2.0 * n + 1.0);
            sum += term;
            if term <= 1e-17 * sum {
                break;
            }
        }
        FRAC_2_SQRT_PI * (-x2).exp() * sum
    } else {
        1.0 - erfc_cf(ax)
    };
    if x < 0.0 {
        -v
    } else {
        v
    }
}

/// Complementary error function, accurate in relative terms in the upper tail.
pub fn erfc(x: f64) -> f64 {
    if x >= 3.0 {
        erfc_cf(x)
    } else {
        1.0 - erf(x)
    }
}

/// erfc(x) for x ≥ 3 by the continued fraction A&S 7.1.14 (evaluated backwards).
fn erfc_cf(x: f64) -> f64 {
    // erfc x = e^{-x²}/√π · 1/(x + (1/2)/(x + 1/(x + (3/2)/(x + 2/(x + …)))))
    let mut f = x;
    let mut k = 80;
    while k > 0 {
        f = x + (k as f64 / 2.0) / f;
        k -= 1;
    }
    (-x * x).exp() / (PI.sqrt() * f)
}

/// Standard normal cumulative distribution Φ(x).
pub fn norm_cdf(x: f64) -> f64 {
    0.5 * erfc(-x / SQRT_2)
}

/// Standard normal density φ(x).
pub fn norm_pdf(x: f64) -> f64 {
    (-0.5 * x * x).exp() / (2.0 * PI).sqrt()
}

/// Antiderivative of Φ: G(x) = x Φ(x) + φ(x), so that ∫_a^b Φ = G(b) − G(a).
pub fn norm_cdf_integral(x: f64) -> f64 {
    x * norm_cdf(x) + norm_pdf(x)
}

/// Solve the symmetric positive definite system `a x = b` (row-major `n×n`) by Cholesky.
/// Returns `None` if `a` is not numerically positive definite.
pub fn cholesky_solve(a: &[f64], b: &[f64], n: usize) -> Option<Vec<f64>> {
    let l = cholesky(a, n)?;
    Some(cholesky_apply(&l, b, n))
}

fn cholesky(a: &[f64], n: usize) -> Option<Vec<f64>> {
    let mut l = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..=i {
            let mut s = a[i * n + j];
            for k in 0..j {
                s -= l[i * n + k] * l[j * n + k];
            }
            if i == j {
                if s <= 0.0 || !s.is_finite() {
                    return None;
                }
                l[i * n + i] = s.sqrt();
            } else {
                l[i * n + j] = s / l[j * n + j];
            }
        }
    }
    Some(l)
}

fn cholesky_apply(l: &[f64], b: &[f64], n: usize) -> Vec<f64> {
    let mut y = vec![0.0; n];
    for i in 0..n {
        let mut s = b[i];
        for k in 0..i {
            s -= l[i * n + k] * y[k];
        }
        y[i] = s / l[i * n + i];
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = y[i];
        for k in i + 1..n {
            s -= l[k * n + i] * x[k];
        }
        x[i] = s / l[i * n + i];
    }
    x
}

/// Inverse of a symmetric positive definite matrix (row-major), by Cholesky.
pub fn spd_inverse(a: &[f64], n: usize) -> Option<Vec<f64>> {
    let l = cholesky(a, n)?;
    let mut inv = vec![0.0; n * n];
    let mut e = vec![0.0; n];
    for j in 0..n {
        e.iter_mut().for_each(|v| *v = 0.0);
        e[j] = 1.0;
        let col = cholesky_apply(&l, &e, n);
        for i in 0..n {
            inv[i * n + j] = col[i];
        }
    }
    Some(inv)
}

/// Result of a linear least-squares fit.
#[derive(Debug, Clone)]
pub struct LstsqResult {
    /// Fitted coefficients.
    pub x: Vec<f64>,
    /// (AᵀA)⁻¹ of the (weighted) design matrix: the coefficient covariance when the
    /// rows were scaled by 1/σᵢ.
    pub cov: Vec<f64>,
    /// Residual sum of squares of the (weighted) rows.
    pub rss: f64,
}

/// Linear least squares `min ‖A x − b‖²` by Householder QR (Golub & Van Loan, Matrix
/// Computations, 4th ed., §5.3), `a` row-major `m×n`, `m ≥ n`.
pub fn lstsq(a: &[f64], b: &[f64], m: usize, n: usize) -> Option<LstsqResult> {
    if m < n || n == 0 {
        return None;
    }
    let mut r = a.to_vec();
    let mut qtb = b.to_vec();
    for k in 0..n {
        let mut norm = 0.0;
        for i in k..m {
            norm += r[i * n + k] * r[i * n + k];
        }
        let norm = norm.sqrt();
        if norm == 0.0 {
            return None;
        }
        let alpha = if r[k * n + k] > 0.0 { -norm } else { norm };
        let mut v: Vec<f64> = (k..m).map(|i| r[i * n + k]).collect();
        v[0] -= alpha;
        let vnorm2: f64 = v.iter().map(|x| x * x).sum();
        if vnorm2 == 0.0 {
            continue;
        }
        for j in k..n {
            let mut s = 0.0;
            for i in k..m {
                s += v[i - k] * r[i * n + j];
            }
            let f = 2.0 * s / vnorm2;
            for i in k..m {
                r[i * n + j] -= f * v[i - k];
            }
        }
        let mut s = 0.0;
        for i in k..m {
            s += v[i - k] * qtb[i];
        }
        let f = 2.0 * s / vnorm2;
        for i in k..m {
            qtb[i] -= f * v[i - k];
        }
    }
    // Back substitution R x = Qᵀb.
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = qtb[i];
        for j in i + 1..n {
            s -= r[i * n + j] * x[j];
        }
        let d = r[i * n + i];
        if d.abs() < 1e-300 {
            return None;
        }
        x[i] = s / d;
    }
    let rss: f64 = qtb[n..].iter().map(|v| v * v).sum();
    // (AᵀA)⁻¹ = R⁻¹ R⁻ᵀ.
    let mut rinv = vec![0.0; n * n];
    for j in 0..n {
        rinv[j * n + j] = 1.0 / r[j * n + j];
        for i in (0..j).rev() {
            let mut s = 0.0;
            for k in i + 1..=j {
                s += r[i * n + k] * rinv[k * n + j];
            }
            rinv[i * n + j] = -s / r[i * n + i];
        }
    }
    let mut cov = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..n {
            let mut s = 0.0;
            for k in i.max(j)..n {
                s += rinv[i * n + k] * rinv[j * n + k];
            }
            cov[i * n + j] = s;
        }
    }
    Some(LstsqResult { x, cov, rss })
}

/// Options of the Levenberg–Marquardt solver.
#[derive(Debug, Clone, Copy)]
pub struct LmOptions {
    pub max_iter: usize,
    /// Stop when every step component |δⱼ| < `xtol`·(|pⱼ| + `xtol`).
    pub xtol: f64,
    pub lambda0: f64,
}

impl Default for LmOptions {
    fn default() -> Self {
        Self {
            max_iter: 60,
            xtol: 1e-10,
            lambda0: 1e-3,
        }
    }
}

/// Result of a Levenberg–Marquardt fit.
#[derive(Debug, Clone)]
pub struct LmResult {
    pub p: Vec<f64>,
    /// (JᵀJ)⁻¹ at the solution (J of the weighted residuals). Multiply by the reduced χ²
    /// when the weights are only relative.
    pub cov: Vec<f64>,
    /// Weighted residual sum of squares at the solution.
    pub chi2: f64,
    pub iterations: usize,
    pub converged: bool,
}

/// Levenberg–Marquardt (Marquardt 1963; Madsen, Nielsen & Tingleff, "Methods for
/// non-linear least squares problems", 2004, §3.2) with diagonal (Marquardt) damping.
///
/// `model(p, r, j)` writes the weighted residuals `rᵢ = √wᵢ (yᵢ − mᵢ(p))` into `r`
/// (length `m`) and the weighted model Jacobian `Jᵢⱼ = √wᵢ ∂mᵢ/∂pⱼ` row-major into `j`.
pub fn levenberg_marquardt<F>(mut model: F, p0: &[f64], m: usize, opts: LmOptions) -> LmResult
where
    F: FnMut(&[f64], &mut [f64], &mut [f64]),
{
    let n = p0.len();
    let mut p = p0.to_vec();
    let mut r = vec![0.0; m];
    let mut j = vec![0.0; m * n];
    let mut r_try = vec![0.0; m];
    let mut j_try = vec![0.0; m * n];
    model(&p, &mut r, &mut j);
    let mut chi2: f64 = r.iter().map(|v| v * v).sum();
    let mut lambda = opts.lambda0;
    let mut converged = false;
    let mut it = 0;
    let mut jtj = vec![0.0; n * n];
    let mut jtr = vec![0.0; n];
    while it < opts.max_iter {
        it += 1;
        normal_eq(&j, &r, m, n, &mut jtj, &mut jtr);
        let mut accepted = false;
        for _ in 0..30 {
            let mut a = jtj.clone();
            for k in 0..n {
                a[k * n + k] += lambda * jtj[k * n + k].max(1e-30);
            }
            let Some(delta) = cholesky_solve(&a, &jtr, n) else {
                lambda *= 10.0;
                continue;
            };
            let p_try: Vec<f64> = p.iter().zip(&delta).map(|(a, b)| a + b).collect();
            model(&p_try, &mut r_try, &mut j_try);
            let chi2_try: f64 = r_try.iter().map(|v| v * v).sum();
            if chi2_try.is_finite() && chi2_try <= chi2 {
                let small = delta
                    .iter()
                    .zip(&p_try)
                    .all(|(d, q)| d.abs() < opts.xtol * (q.abs() + opts.xtol));
                p = p_try;
                std::mem::swap(&mut r, &mut r_try);
                std::mem::swap(&mut j, &mut j_try);
                let rel = (chi2 - chi2_try) / chi2.max(1e-300);
                chi2 = chi2_try;
                lambda = (lambda / 10.0).max(1e-12);
                accepted = true;
                if small || rel < 1e-15 {
                    converged = true;
                }
                break;
            }
            lambda *= 10.0;
            if lambda > 1e12 {
                break;
            }
        }
        if !accepted {
            // No decrease possible: at a (local) minimum to machine precision.
            converged = chi2.is_finite();
            break;
        }
        if converged {
            break;
        }
    }
    normal_eq(&j, &r, m, n, &mut jtj, &mut jtr);
    let cov = spd_inverse(&jtj, n).unwrap_or_else(|| vec![f64::NAN; n * n]);
    LmResult {
        p,
        cov,
        chi2,
        iterations: it,
        converged,
    }
}

fn normal_eq(j: &[f64], r: &[f64], m: usize, n: usize, jtj: &mut [f64], jtr: &mut [f64]) {
    jtj.iter_mut().for_each(|v| *v = 0.0);
    jtr.iter_mut().for_each(|v| *v = 0.0);
    for i in 0..m {
        let row = &j[i * n..(i + 1) * n];
        for a in 0..n {
            jtr[a] += row[a] * r[i];
            for b in 0..=a {
                jtj[a * n + b] += row[a] * row[b];
            }
        }
    }
    for a in 0..n {
        for b in 0..a {
            jtj[b * n + a] = jtj[a * n + b];
        }
    }
}

/// Median of a slice (copies). NaN-free input assumed. Empty → NaN.
pub fn median(v: &[f64]) -> f64 {
    if v.is_empty() {
        return f64::NAN;
    }
    let mut s = v.to_vec();
    s.sort_by(|a, b| a.partial_cmp(b).unwrap_or(core::cmp::Ordering::Equal));
    let n = s.len();
    if n % 2 == 1 {
        s[n / 2]
    } else {
        0.5 * (s[n / 2 - 1] + s[n / 2])
    }
}

/// Linear-interpolated quantile `q ∈ [0,1]` (Hyndman & Fan 1996, type 7).
pub fn quantile(v: &[f64], q: f64) -> f64 {
    if v.is_empty() {
        return f64::NAN;
    }
    let mut s = v.to_vec();
    s.sort_by(|a, b| a.partial_cmp(b).unwrap_or(core::cmp::Ordering::Equal));
    let h = (s.len() - 1) as f64 * q.clamp(0.0, 1.0);
    let lo = h.floor() as usize;
    let hi = h.ceil() as usize;
    s[lo] + (h - lo as f64) * (s[hi] - s[lo])
}

/// Small deterministic PRNG (SplitMix64; Steele, Lea & Flood, OOPSLA 2014) for tests,
/// synthetic sources and cross-validation splits. Not cryptographic.
#[derive(Debug, Clone)]
pub struct SplitMix64(pub u64);

impl SplitMix64 {
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    /// Uniform in [0, 1).
    pub fn uniform(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
    }
    /// Standard normal deviate (Box–Muller).
    pub fn normal(&mut self) -> f64 {
        let u1 = self.uniform().max(1e-300);
        let u2 = self.uniform();
        (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos()
    }
    /// Poisson deviate with mean `lam` (Knuth for small means, normal approximation with
    /// continuity correction above 1000 — adequate for test signals).
    pub fn poisson(&mut self, lam: f64) -> f64 {
        if lam <= 0.0 {
            return 0.0;
        }
        if lam < 30.0 {
            let l = (-lam).exp();
            let mut k = 0.0;
            let mut p = 1.0;
            loop {
                p *= self.uniform();
                if p <= l {
                    return k;
                }
                k += 1.0;
            }
        }
        if lam > 1000.0 {
            return (lam + lam.sqrt() * self.normal() + 0.5).floor().max(0.0);
        }
        // Atkinson (1979) rejection "PA" algorithm.
        let c = 0.767 - 3.36 / lam;
        let beta = PI / (3.0 * lam).sqrt();
        let alpha = beta * lam;
        let k = c.ln() - lam - beta.ln();
        loop {
            let u = self.uniform();
            if u <= 0.0 || u >= 1.0 {
                continue;
            }
            let x = (alpha - ((1.0 - u) / u).ln()) / beta;
            let n = (x + 0.5).floor();
            if n < 0.0 {
                continue;
            }
            let v = self.uniform();
            if v <= 0.0 {
                continue;
            }
            let y = alpha - beta * x;
            let lhs = y + (v / (1.0 + y.exp()).powi(2)).ln();
            let rhs = k + n * lam.ln() - ln_factorial(n);
            if lhs <= rhs {
                return n;
            }
        }
    }
}

fn ln_factorial(n: f64) -> f64 {
    // Stirling series (A&S 6.1.41), exact enough for n ≥ 1; small n tabulated by product.
    if n < 20.0 {
        let mut s = 0.0;
        let mut k = 2.0;
        while k <= n {
            s += f64::ln(k);
            k += 1.0;
        }
        return s;
    }
    let x = n + 1.0;
    (x - 0.5) * x.ln() - x + 0.5 * (2.0 * PI).ln() + 1.0 / (12.0 * x) - 1.0 / (360.0 * x.powi(3))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn erf_matches_abramowitz_stegun_table_7_1() {
        // Reference: Abramowitz & Stegun, Handbook of Mathematical Functions (1964),
        // Table 7.1 (erf x to 10 decimals) and NIST DLMF §7 values for erfc.
        let cases = [
            (0.1, 0.112_462_916_0),
            (0.5, 0.520_499_877_8),
            (1.0, 0.842_700_792_9),
            (1.5, 0.966_105_146_5),
            (2.0, 0.995_322_265_0),
        ];
        for (x, e) in cases {
            assert!((erf(x) - e).abs() < 1e-10, "erf({x}) = {}", erf(x));
            assert!((erf(-x) + e).abs() < 1e-10);
        }
        // erfc(3) = 2.209049699858544e-5, erfc(5) = 1.537459794428035e-12 (DLMF 7 /
        // A&S Table 7.1 tail values).
        assert!((erfc(3.0) / 2.209_049_699_858_544e-5 - 1.0).abs() < 1e-12);
        assert!((erfc(5.0) / 1.537_459_794_428_035e-12 - 1.0).abs() < 1e-12);
        // Continuity across the 3.0 switch.
        assert!((erf(2.999_999_999) - erf(3.0)).abs() < 1e-12);
    }

    #[test]
    fn erf_at_zero_terminates() {
        // Reference: erf(0) = 0 (A&S 7.1.1). Regression: the series loop once never ended at 0.
        assert_eq!(erf(0.0), 0.0);
        assert_eq!(erf(-0.0), 0.0);
        assert_eq!(erfc(0.0), 1.0);
    }

    #[test]
    fn norm_cdf_known_values() {
        // Reference: standard normal table, Φ(1.959964) = 0.975, Φ(1) = 0.841344746.
        assert!((norm_cdf(1.959_963_984_540_054) - 0.975).abs() < 1e-12);
        assert!((norm_cdf(1.0) - 0.841_344_746_068_543).abs() < 1e-12);
        assert!((norm_cdf(0.0) - 0.5).abs() < 1e-15);
    }

    #[test]
    fn lstsq_exact_polynomial() {
        // Reference: closed form — data generated by y = 1 − 2x + 0.5x² are reproduced
        // exactly by a quadratic least-squares fit (zero residual).
        let xs: Vec<f64> = (0..20).map(|i| -1.0 + i as f64 * 0.1).collect();
        let mut a = Vec::new();
        let mut b = Vec::new();
        for &x in &xs {
            a.extend_from_slice(&[1.0, x, x * x]);
            b.push(1.0 - 2.0 * x + 0.5 * x * x);
        }
        let r = lstsq(&a, &b, xs.len(), 3).unwrap();
        assert!((r.x[0] - 1.0).abs() < 1e-12);
        assert!((r.x[1] + 2.0).abs() < 1e-12);
        assert!((r.x[2] - 0.5).abs() < 1e-12);
        assert!(r.rss < 1e-20);
    }

    #[test]
    fn lm_rosenbrock() {
        // Reference: the Rosenbrock function (Rosenbrock 1960) has its unique minimum at
        // (1, 1); written as residuals r = (10(y − x²), 1 − x).
        let res = levenberg_marquardt(
            |p, r, j| {
                // r = y_obs − m with y_obs = 0: m = (−10(y−x²), −(1−x)).
                r[0] = 10.0 * (p[1] - p[0] * p[0]);
                r[1] = 1.0 - p[0];
                // m0 = −10(y − x²): ∂/∂x = 20x, ∂/∂y = −10; m1 = x − 1.
                j[0] = 20.0 * p[0];
                j[1] = -10.0;
                j[2] = 1.0;
                j[3] = 0.0;
            },
            &[-1.2, 1.0],
            2,
            LmOptions::default(),
        );
        assert!((res.p[0] - 1.0).abs() < 1e-8, "{:?}", res.p);
        assert!((res.p[1] - 1.0).abs() < 1e-8);
    }
}
