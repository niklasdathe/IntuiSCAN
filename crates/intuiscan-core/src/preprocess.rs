//! Signal conditioning: optical-black (OB) clamp, dark-frame subtraction, flat-field
//! correction and the temporal noise model.
//!
//! Signal chain for one frame `y` (ADC counts) with OB pixel range `B`:
//!
//! ```text
//! L_i = s·(y_i − mean_B(y))          s = −1 for "inverted" output (TCD1304 modules), +1 "normal"
//! S_i = L_i − D_i                     D = mean dark frame (LED off), also OB-clamped
//! t_i = S_i / (F_i − D_i)             F = mean flat frame (LED on, no object)
//! ```
//!
//! `t` is the transmittance: ≈ 0 in the shadow, ≈ 1 in the open beam (before
//! diffraction ringing). Without a flat frame `t` is normalised by the smooth
//! bright envelope of the frame ([`bright_envelope`]), and PRNU (photo-response non-uniformity) stays in
//! the signal. Flat-field correction is the usual two-point correction. EMVA 1288
//! Release 4.0 measures DSNU and PRNU from such dark and flat frames (§8) but has no rule
//! for the correction itself.

use crate::math::median;
use crate::raw::Meta;
use serde::{Deserialize, Serialize};

/// Temporal noise model of one pixel in counts: `var = read_var + gain · L`, with `L`
/// the OB-clamped light signal in counts and `gain` the system gain K in counts per
/// electron (EMVA 1288 Release 4.0, eq. 15: σ²_y = K²σ²_d + K(μ_y − μ_y.dark)).
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq)]
pub struct NoiseModel {
    pub read_var: f64,
    pub gain: f64,
}

impl NoiseModel {
    pub fn var(&self, l: f64) -> f64 {
        (self.read_var + self.gain * l.max(0.0)).max(1e-6)
    }
}

/// Mean of a set of frames over the OB-clamped light signal of the active pixels.
pub fn mean_light(meta: &Meta, frames: &[Vec<u16>]) -> Vec<f64> {
    let n = meta.active_count;
    let mut acc = vec![0.0; n];
    for f in frames {
        let l = light(meta, f);
        for (a, v) in acc.iter_mut().zip(l) {
            *a += v;
        }
    }
    let k = frames.len().max(1) as f64;
    acc.iter_mut().for_each(|a| *a /= k);
    acc
}

/// OB-clamped light signal `L` of the active pixels of one frame (counts).
pub fn light(meta: &Meta, frame: &[u16]) -> Vec<f64> {
    let [b0, b1] = meta.dark_ref_pixels;
    let ob = if b1 > b0 {
        frame[b0..b1].iter().map(|&v| v as f64).sum::<f64>() / (b1 - b0) as f64
    } else {
        0.0
    };
    let a0 = meta.active_first;
    let s = if meta.inverted() { -1.0 } else { 1.0 };
    frame[a0..a0 + meta.active_count]
        .iter()
        .map(|&v| s * (v as f64 - ob))
        .collect()
}

/// Temporal noise from a sequence of frames, by the two-frame difference method of
/// EMVA 1288 Release 4.0 §2.5, eq. 18 (σ² = mean((y_A − y_B)²)/2 removes fixed-pattern noise).
/// Returns (mean signal, temporal variance) over the active pixels.
pub fn temporal_stats(meta: &Meta, frames: &[Vec<u16>]) -> Option<(f64, f64)> {
    if frames.len() < 2 {
        return None;
    }
    let mut var_acc = 0.0;
    let mut n_pairs = 0.0;
    for pair in frames.as_chunks::<2>().0 {
        let a = light(meta, &pair[0]);
        let b = light(meta, &pair[1]);
        let d2: f64 = a
            .iter()
            .zip(&b)
            .map(|(x, y)| (x - y) * (x - y))
            .sum::<f64>()
            / a.len() as f64;
        var_acc += d2 / 2.0;
        n_pairs += 1.0;
    }
    let mean = mean_light(meta, frames).iter().sum::<f64>() / meta.active_count as f64;
    Some((mean, var_acc / n_pairs))
}

/// Photon-transfer estimate of the noise model from a dark and a flat sequence
/// (EMVA 1288 Release 4.0 eq. 15 with one illuminated level:
/// K = (σ²_y − σ²_dark)/(μ_y − μ_dark)).
pub fn estimate_noise(meta: &Meta, dark: &[Vec<u16>], flat: &[Vec<u16>]) -> Option<NoiseModel> {
    let (md, vd) = temporal_stats(meta, dark)?;
    let (mf, vf) = temporal_stats(meta, flat)?;
    if mf - md <= 0.0 {
        return None;
    }
    let gain = ((vf - vd) / (mf - md)).max(0.0);
    Some(NoiseModel { read_var: vd, gain })
}

/// Reference frames and options of the correction.
#[derive(Debug, Clone, Default)]
pub struct Corrector {
    /// Mean OB-clamped dark frame (active pixels), counts.
    pub dark: Option<Vec<f64>>,
    /// Mean OB-clamped flat frame (active pixels), counts, dark NOT yet subtracted.
    pub flat: Option<Vec<f64>>,
    pub noise: Option<NoiseModel>,
    /// Per-pixel contamination mask derived from the flat (see [`Corrector::new`]).
    pub contamination: Vec<bool>,
    /// Isolated pixels dark in the flat (defects).
    pub dead: Vec<bool>,
    /// Pixels of an opaque object fixed in the field (dark in the flat) and its margin.
    pub opaque: Vec<bool>,
    /// Smooth bright envelope of the flat (counts, dark subtracted).
    pub envelope: Vec<f64>,
}

/// One corrected frame.
#[derive(Debug, Clone)]
pub struct Corrected {
    /// Transmittance t per active pixel.
    pub t: Vec<f64>,
    /// Variance of t per pixel, when a noise model is known.
    pub var: Option<Vec<f64>>,
    /// Pixel was at an ADC rail (0 or full scale).
    pub saturated: Vec<bool>,
    /// Counts corresponding to t = 1 at each pixel (open-beam signal).
    pub scale: Vec<f64>,
}

/// A frame whose brightest stretch is below this fraction of the flat has no light to
/// measure with: it is left as it is and gives no edges. Assumed value; far above the
/// noise (1 % of full well) and the stray light (0.2 %, simulation).
pub const MIN_LIGHT: f64 = 0.1;
/// Length (px) of the running median that finds the open beam: longer than a speck of
/// noise or a hot pixel, shorter than the 41 px a Ø100 part leaves open at the field end
/// (docs/sim/report.md §12, 4).
const LIGHT_BOX: usize = 15;

impl Corrected {
    /// Refer `t` to the open beam of the frame itself instead of the flat (issue #152): an
    /// ageing LED or a dirty window dims the whole line by one factor, which moves no edge
    /// but took the beam below the fixed levels of the edge search. Returns the light as a
    /// fraction of the flat, `None` below [`MIN_LIGHT`] (nothing changed then).
    ///
    /// The open beam is the median of all pixels above 70 % of the brightest running
    /// median, so neither ringing next to an edge nor a small open stretch bias it.
    pub fn follow_light(&mut self) -> Option<f64> {
        let top = brightest(&self.t);
        if top < MIN_LIGHT {
            return None;
        }
        let open: Vec<f64> = self.t.iter().copied().filter(|t| *t > 0.7 * top).collect();
        let k = median(&open);
        self.t.iter_mut().for_each(|t| *t /= k);
        self.scale.iter_mut().for_each(|s| *s *= k);
        if let Some(v) = &mut self.var {
            v.iter_mut().for_each(|v| *v /= k * k);
        }
        Some(k)
    }
}

/// Robust outlier factor of the flat-field contamination test: a pixel is suspect when
/// its 5-pixel mean residual from the flat's smooth envelope exceeds
/// `CONTAMINATION_K · 1.4826 · MAD` of all residuals (Hampel identifier; Hampel 1974,
/// JASA 69:383; the factor 1.4826 makes the MAD a consistent σ estimate for Gaussian
/// data, Rousseeuw & Croux 1993, JASA 88:1273). 5 is an assumed value: for Gaussian
/// PRNU the per-pixel false-alarm probability is 5.7e-7.
pub const CONTAMINATION_K: f64 = 5.0;
/// Smallest relative deviation ever flagged (0.5 %), so that a very uniform flat does not
/// flag its own temporal noise. Assumed value; no outside reference.
pub const CONTAMINATION_FLOOR: f64 = 0.005;
/// Box length (px) of the residual mean in the contamination test. A speck on a window
/// or lens is out of focus and spans many pixels, PRNU is pixel-to-pixel: averaging over
/// 5 px lowers white PRNU by √5 and keeps a ≥ 10 px dip. Assumed value.
pub const CONTAMINATION_BOX: usize = 5;
/// A flat pixel below this fraction of the envelope is "dark in the flat": a dead pixel
/// (run < `DARK_RUN_MIN`) or an opaque object fixed in the field such as a reference
/// blade (longer run). Assumed value.
pub const DARK_FLAT_REL: f64 = 0.5;
/// Shortest run of dark flat pixels treated as an opaque object instead of defects.
pub const DARK_RUN_MIN: usize = 3;
/// Pixels next to an opaque object in the flat whose own flat value is not used (the
/// object's edge is inside this margin), px. Assumed: ≥ 3 ESF widths at σ = 2.6 px.
pub const DARK_MARGIN: usize = 8;
/// Half-length (px) of the running median that gives the smooth bright envelope of a
/// line (vignetting, LED profile): wide compared with an edge or a speck, short compared
/// with the vignetting. Assumed value.
pub const ENVELOPE_HALF: usize = 50;

/// Brightest running median over [`LIGHT_BOX`] px: the open beam of a line, however little
/// of it a shadow leaves open.
fn brightest(l: &[f64]) -> f64 {
    l.windows(LIGHT_BOX)
        .step_by(LIGHT_BOX / 2)
        .chain(l.windows(LIGHT_BOX).last())
        .map(median)
        .fold(0.0, f64::max)
}

/// A line whose brightest stretch is below this many standard deviations of its pixel noise
/// has no light. A median of 15 px stays within about one; the open beam is above 100.
const DARK_K: f64 = 8.0;
/// Envelope (counts) of a line without light: above any ADC value.
const NO_LIGHT: f64 = 65536.0;

/// Smooth bright envelope of a light line `l`: running median (half-length
/// [`ENVELOPE_HALF`]) of the pixels above `rel` × the envelope's first estimate (the
/// brightest stretch, [`brightest`]), evaluated every 8 px and linearly interpolated;
/// pixels with no bright neighbours (in a shadow) are bridged linearly between the nearest bright samples. Beyond
/// the outermost sample its slope is followed for [`ENVELOPE_HALF`] px, enough for a field
/// end, and the value is kept from there: a shadow can be thousands of pixels long, and the
/// slope of the last samples led to zero there (issue #204). A line without light, whose
/// brightest stretch is within [`DARK_K`] times its pixel noise, gets [`NO_LIGHT`], so that it
/// reads as shadow.
/// Two passes, so that the slopes of an edge do not pull the envelope down.
pub fn bright_envelope(l: &[f64], rel: f64) -> Vec<f64> {
    let n = l.len();
    if n == 0 {
        return Vec::new();
    }
    let q = brightest(l);
    // Neighbouring pixels differ by √2 σ; the median ignores edges (MAD, factor 1.4826).
    let d: Vec<f64> = l.windows(2).map(|w| (w[1] - w[0]).abs()).collect();
    let sigma = 1.4826 * median(&d) / core::f64::consts::SQRT_2;
    if q <= DARK_K * sigma {
        return vec![NO_LIGHT; n];
    }
    let mut env = vec![q; n];
    let step = 8usize;
    for pass in 0..2 {
        let lim: Vec<f64> = env
            .iter()
            .map(|e| if pass == 0 { 0.5 * q } else { rel * e })
            .collect();
        // Knot = (median position, median value) of the bright pixels of each window, so
        // that a window cut by a field end or a shadow does not bias the envelope by the
        // local slope.
        let mut knots: Vec<(f64, f64)> = Vec::new();
        let mut buf = Vec::with_capacity(2 * ENVELOPE_HALF + 1);
        let mut pos = Vec::with_capacity(2 * ENVELOPE_HALF + 1);
        let mut i = 0;
        while i < n {
            let lo = i.saturating_sub(ENVELOPE_HALF);
            let hi = (i + ENVELOPE_HALF + 1).min(n);
            buf.clear();
            pos.clear();
            for k in (lo..hi).filter(|&k| l[k] > lim[k]) {
                buf.push(l[k]);
                pos.push(k as f64);
            }
            if buf.len() * 4 >= hi - lo {
                let x = median(&pos);
                if knots.last().is_none_or(|p| x > p.0) {
                    knots.push((x, median(&buf)));
                }
            }
            i += step;
        }
        if knots.is_empty() {
            return vec![q; n];
        }
        let seg = |k: usize, x: f64| {
            let (x0, y0) = knots[k];
            let (x1, y1) = knots[k + 1];
            y0 + (y1 - y0) * (x - x0) / (x1 - x0)
        };
        let m = knots.len();
        let mut k = 0;
        for (i, e) in env.iter_mut().enumerate() {
            let ext = ENVELOPE_HALF as f64;
            let x = (i as f64).clamp(knots[0].0 - ext, knots[m - 1].0 + ext);
            while k + 2 < m && knots[k + 1].0 < x {
                k += 1;
            }
            // Linear between knots; the end segments are extended (field ends).
            *e = if m == 1 { knots[0].1 } else { seg(k, x) }.max(1e-6);
        }
    }
    env
}

/// What the flat says about each pixel (see [`Corrector::new`]).
#[derive(Debug, Clone, Default)]
struct FlatAnalysis {
    contamination: Vec<bool>,
    /// Isolated dark (dead) pixels: their t is interpolated from the neighbours.
    dead: Vec<bool>,
    /// Pixels in or next to an opaque object in the flat: scaled by the envelope.
    opaque: Vec<bool>,
    envelope: Vec<f64>,
}

fn analyse_flat(g: &[f64]) -> FlatAnalysis {
    let n = g.len();
    let env = bright_envelope(g, 0.85);
    let dark: Vec<bool> = (0..n).map(|i| g[i] < DARK_FLAT_REL * env[i]).collect();
    let mut dead = vec![false; n];
    let mut opaque = vec![false; n];
    let mut i = 0;
    while i < n {
        if dark[i] {
            let s = i;
            while i < n && dark[i] {
                i += 1;
            }
            if i - s >= DARK_RUN_MIN {
                let lo = s.saturating_sub(DARK_MARGIN);
                let hi = (i + DARK_MARGIN).min(n);
                opaque[lo..hi].iter_mut().for_each(|o| *o = true);
            } else {
                dead[s..i].iter_mut().for_each(|d| *d = true);
            }
        } else {
            i += 1;
        }
    }
    let ok = |k: usize| !dead[k] && !opaque[k];
    let r: Vec<f64> = (0..n)
        .map(|k| if ok(k) { (g[k] - env[k]) / env[k] } else { 0.0 })
        .collect();
    let h = CONTAMINATION_BOX / 2;
    let rb: Vec<Option<f64>> = (0..n)
        .map(|k| {
            let lo = k.saturating_sub(h);
            let hi = (k + h + 1).min(n);
            let v: Vec<f64> = (lo..hi).filter(|&j| ok(j)).map(|j| r[j]).collect();
            (v.len() == hi - lo).then(|| v.iter().sum::<f64>() / v.len() as f64)
        })
        .collect();
    let vals: Vec<f64> = rb.iter().flatten().copied().collect();
    let med = median(&vals);
    let dev: Vec<f64> = vals.iter().map(|v| (v - med).abs()).collect();
    let sigma = 1.4826 * median(&dev);
    let thr = (CONTAMINATION_K * sigma).max(CONTAMINATION_FLOOR);
    let mut contamination = vec![false; n];
    for (k, v) in rb.iter().enumerate() {
        if let Some(v) = v {
            if (v - med).abs() > thr {
                let lo = k.saturating_sub(h);
                let hi = (k + h + 1).min(n);
                contamination[lo..hi].iter_mut().for_each(|c| *c = true);
            }
        }
    }
    FlatAnalysis {
        contamination,
        dead,
        opaque,
        envelope: env,
    }
}

impl Corrector {
    /// Build the corrector. With a flat, the flat is analysed once:
    ///
    /// * contamination (edges-v1 bit 6): 5-px mean of the flat's relative residual from
    ///   its smooth envelope beyond [`CONTAMINATION_K`] robust σ (Hampel identifier), so
    ///   the test scales with the actual PRNU instead of a fixed percentage (issue #3);
    /// * dead pixels (dark in the flat, run < [`DARK_RUN_MIN`]): t interpolated;
    /// * opaque objects fixed in the field (dark run ≥ [`DARK_RUN_MIN`], e.g. a
    ///   reference blade) and [`DARK_MARGIN`] px around them: scaled by the envelope, so
    ///   the object reads t ≈ 0 and its edge is a normal edge (issue #8).
    pub fn new(dark: Option<Vec<f64>>, flat: Option<Vec<f64>>, noise: Option<NoiseModel>) -> Self {
        let fa = match &flat {
            Some(f) => {
                let d = dark.clone().unwrap_or_else(|| vec![0.0; f.len()]);
                let g: Vec<f64> = f.iter().zip(&d).map(|(a, b)| a - b).collect();
                analyse_flat(&g)
            }
            None => FlatAnalysis::default(),
        };
        Corrector {
            dark,
            flat,
            noise,
            contamination: fa.contamination,
            dead: fa.dead,
            opaque: fa.opaque,
            envelope: fa.envelope,
        }
    }

    pub fn has_flat(&self) -> bool {
        self.flat.is_some()
    }

    /// Correct one frame.
    pub fn apply(&self, meta: &Meta, frame: &[u16]) -> Corrected {
        let n = meta.active_count;
        let a0 = meta.active_first;
        let mut l = light(meta, frame);
        if let Some(d) = &self.dark {
            for (v, dv) in l.iter_mut().zip(d) {
                *v -= dv;
            }
        }
        let adc_max = meta.adc_max();
        let saturated: Vec<bool> = frame[a0..a0 + n]
            .iter()
            .map(|&v| v == 0 || v >= adc_max)
            .collect();
        let scale: Vec<f64> = match &self.flat {
            Some(f) => {
                let d = self.dark.as_deref();
                f.iter()
                    .enumerate()
                    .map(|(i, &fv)| {
                        if self.opaque.get(i).copied().unwrap_or(false) {
                            self.envelope[i]
                        } else {
                            (fv - d.map_or(0.0, |d| d[i])).max(1e-6)
                        }
                    })
                    .collect()
            }
            // No flat: normalise by the frame's smooth bright envelope, which follows
            // vignetting and the LED profile (a constant level found false dips at the
            // vignetted field ends, issue #8).
            None => bright_envelope(&l, 0.85),
        };
        let mut t: Vec<f64> = l.iter().zip(&scale).map(|(a, s)| a / s).collect();
        for i in 0..n.min(self.dead.len()) {
            if self.dead[i] {
                let a = (0..i).rev().find(|&k| !self.dead[k]);
                let b = (i + 1..n).find(|&k| !self.dead[k]);
                t[i] = match (a, b) {
                    (Some(a), Some(b)) => t[a] + (t[b] - t[a]) * (i - a) as f64 / (b - a) as f64,
                    (Some(a), None) => t[a],
                    (None, Some(b)) => t[b],
                    (None, None) => t[i],
                };
            }
        }
        let var = self.noise.map(|nm| {
            l.iter()
                .zip(&scale)
                .map(|(&li, &s)| nm.var(li) / (s * s))
                .collect()
        });
        Corrected {
            t,
            var,
            saturated,
            scale,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::SplitMix64;
    use crate::raw::Meta;
    use crate::raw::Source;

    fn frame_from_light(meta: &Meta, ob: f64, l: &[f64]) -> Vec<u16> {
        let mut f = vec![ob as u16; meta.pixels];
        for (i, v) in l.iter().enumerate() {
            f[meta.active_first + i] = (ob - v).round().clamp(0.0, 4095.0) as u16;
        }
        f
    }

    #[test]
    fn two_point_flat_field_recovers_transmittance() {
        // Reference: two-point (dark/flat) correction, closed form:
        // for y = D + g·t·F' with per-pixel gain g (PRNU) and offset D (DSNU) the
        // correction (y − D)/(F − D) returns t exactly (closed form).
        let meta = Meta::tcd1304(Source::Sim);
        let n = meta.active_count;
        let dsnu: Vec<f64> = (0..n).map(|i| 5.0 + (i % 7) as f64).collect();
        let prnu: Vec<f64> = (0..n)
            .map(|i| 1.0 + 0.03 * ((i as f64) * 0.37).sin())
            .collect();
        let open = 2000.0;
        let ob = 3600.0;
        let tgt: Vec<f64> = (0..n).map(|i| if i < 1000 { 0.0 } else { 0.5 }).collect();
        let dark = frame_from_light(&meta, ob, &dsnu);
        let flat_l: Vec<f64> = (0..n).map(|i| dsnu[i] + prnu[i] * open).collect();
        let flat = frame_from_light(&meta, ob, &flat_l);
        let meas_l: Vec<f64> = (0..n).map(|i| dsnu[i] + prnu[i] * open * tgt[i]).collect();
        let meas = frame_from_light(&meta, ob, &meas_l);
        let c = Corrector::new(
            Some(mean_light(&meta, &[dark])),
            Some(mean_light(&meta, &[flat])),
            None,
        );
        let out = c.apply(&meta, &meas);
        for i in (0..n).step_by(97) {
            // Quantisation to integer counts limits agreement to ~1/open.
            assert!(
                (out.t[i] - tgt[i]).abs() < 2.0 / open,
                "pixel {i}: {}",
                out.t[i]
            );
        }
        assert!(c.contamination.iter().all(|&b| !b));
    }

    #[test]
    fn light_level_is_found_with_a_short_open_stretch_and_rejects_the_dark() {
        // Reference: closed form: a line dimmed by k is k times the line, so t, scale and
        // variance follow with 1/k, k and 1/k². The open stretch of 41 px is the least a
        // Ø100 part leaves on 30 toleranced builds (docs/sim/report.md §12, 4).
        let mut rng = SplitMix64(3);
        for k in [0.12, 0.5, 0.68, 1.0, 1.3] {
            let t0: Vec<f64> = (0..3648)
                .map(|i| step(i as f64, 3648.0 - 41.0, 2.0) + 0.01 * rng.normal())
                .collect();
            let mut c = Corrected {
                t: t0.iter().map(|t| k * t).collect(),
                var: Some(vec![k * k * 1e-4; 3648]),
                saturated: vec![false; 3648],
                scale: vec![2000.0; 3648],
            };
            let got = c.follow_light().unwrap();
            assert!((got / k - 1.0).abs() < 0.01, "{k}: {got}");
            assert!((c.t[3640] - t0[3640]).abs() < 0.02);
            assert!((c.scale[0] / (2000.0 * k) - 1.0).abs() < 0.01);
            assert!((c.var.unwrap()[0] / 1e-4 - 1.0).abs() < 0.02);
        }
        // stray light in the shadow of a part that fills the field is not an open beam
        let mut c = Corrected {
            t: (0..3648).map(|_| 0.02 + 0.01 * rng.normal()).collect(),
            var: None,
            saturated: vec![false; 3648],
            scale: vec![2000.0; 3648],
        };
        let before = c.t.clone();
        assert_eq!(c.follow_light(), None);
        assert_eq!(c.t, before);
    }

    #[test]
    fn photon_transfer_recovers_gain() {
        // Reference: EMVA 1288 Release 4.0 eq. 15 — for Poisson electrons scaled by K and
        // Gaussian read noise σ_d, σ²_y = K²σ²_d + K·μ; synthetic data with K = 0.5
        // counts/e⁻ and read σ = 2 counts must return K within the statistical error.
        let meta = Meta::tcd1304(Source::Sim);
        let n = meta.active_count;
        let k = 0.5;
        let mut rng = SplitMix64(7);
        let ob = 3600.0;
        let mk = |rng: &mut SplitMix64, mean_counts: f64| {
            let l: Vec<f64> = (0..n)
                .map(|_| k * rng.poisson(mean_counts / k) + 2.0 * rng.normal())
                .collect();
            // OB pixels are noiseless here so that the clamp adds nothing.
            frame_from_light(&meta, ob, &l)
        };
        let dark: Vec<_> = (0..8).map(|_| mk(&mut rng, 0.0)).collect();
        let flat: Vec<_> = (0..8).map(|_| mk(&mut rng, 1500.0)).collect();
        let nm = estimate_noise(&meta, &dark, &flat).unwrap();
        // Rounding to integer counts adds 1/12 count² (uniform quantisation).
        assert!((nm.read_var - (4.0 + 1.0 / 12.0)).abs() < 0.3, "{nm:?}");
        assert!((nm.gain - k).abs() < 0.02, "{nm:?}");
    }

    /// Light line of an ideal edge (dark below u0, bright above) through a Gaussian line
    /// spread σ: t = Φ((u − u0)/σ) (closed form).
    fn step(u: f64, u0: f64, sig: f64) -> f64 {
        0.5 * (1.0 + crate::math::erf((u - u0) / (sig * core::f64::consts::SQRT_2)))
    }

    fn vignette(n: usize, i: usize) -> f64 {
        let x = 2.0 * i as f64 / (n - 1) as f64 - 1.0;
        1.0 - 0.4 * x * x
    }

    #[test]
    fn prnu_3pct_flat_flags_only_a_window_speck() {
        // Reference: Hampel identifier with the MAD scaled by 1.4826 (Rousseeuw & Croux
        // 1993, JASA 88:1273): for Gaussian PRNU of 3 % rms (params/tls1.yaml
        // sensor.prnu_pct, issue #3) the probability of a 5σ false alarm is 5.7e-7 per
        // pixel, so no pixel may be flagged. A 50 µm opaque speck on the receiver window
        // (Y = 62 mm, NA 0.003, 0.1 mm slot) blocks fz = 50/(100 + 2·0.003·62000) = 10.6 %
        // of the beam over its blur disc 2·NA·Y = 0.372 mm = 23 px at 16 µm per pixel
        // (geometric optics, sim/e2e/study_imaging.py windows_contamination); it must
        // be flagged over that span.
        let n = 3648;
        let mut rng = SplitMix64(11);
        let open = 2000.0;
        let prnu: Vec<f64> = (0..n).map(|_| 1.0 + 0.03 * rng.normal()).collect();
        let clean: Vec<f64> = (0..n).map(|i| open * vignette(n, i) * prnu[i]).collect();
        let c = Corrector::new(None, Some(clean.clone()), None);
        assert_eq!(c.contamination.iter().filter(|&&b| b).count(), 0);
        let fz = 50.0 / (100.0 + 2.0 * 0.003 * 62_000.0);
        let (s0, s1) = (2000usize, 2023usize);
        let speck: Vec<f64> = clean
            .iter()
            .enumerate()
            .map(|(i, v)| {
                if (s0..s1).contains(&i) {
                    v * (1.0 - fz)
                } else {
                    *v
                }
            })
            .collect();
        let c = Corrector::new(None, Some(speck), None);
        let hit: Vec<usize> = (0..n).filter(|&i| c.contamination[i]).collect();
        assert!(!hit.is_empty());
        assert!(hit.iter().all(|&i| i + 4 >= s0 && i < s1 + 4), "{hit:?}");
        assert!(hit.len() >= (s1 - s0) / 2, "{}", hit.len());
    }

    #[test]
    fn blade_and_dead_pixel_in_the_flat_are_masked() {
        // Reference: closed-form erf edge (Gaussian line spread). A reference blade
        // fixed in the field is dark in the flat (issue #8): its edge at u = 300.0 must be
        // found like any edge, a dead pixel must not create edges, and a part edge at
        // u = 2000.3 must still be found; nothing else.
        let meta = Meta::tcd1304(Source::Sim);
        let n = meta.active_count;
        let open = 2000.0;
        let sig = 2.0;
        let ob = 3600.0;
        let blade = |i: usize| step(i as f64, 300.0, sig);
        let dead = 1234usize;
        let resp = |i: usize| if i == dead { 0.0 } else { vignette(n, i) };
        let flat_l: Vec<f64> = (0..n).map(|i| open * resp(i) * blade(i)).collect();
        let meas_l: Vec<f64> = (0..n)
            .map(|i| open * resp(i) * blade(i) * (1.0 - step(i as f64, 2000.3, sig)))
            .collect();
        let flat = frame_from_light(&meta, ob, &flat_l);
        let meas = frame_from_light(&meta, ob, &meas_l);
        let c = Corrector::new(None, Some(mean_light(&meta, &[flat])), None);
        assert!(c.dead[dead] && c.dead.iter().filter(|&&d| d).count() == 1);
        assert!(c.opaque[0] && c.opaque[300] && !c.opaque[400]);
        let out = c.apply(&meta, &meas);
        let opts = crate::edge::DetectOptions {
            max_edges: 3,
            ..Default::default()
        };
        let e = crate::edge::detect(&out, &opts, None, &c.contamination);
        let u: Vec<f64> = e.iter().map(|e| e.u_px).collect();
        assert_eq!(e.len(), 2, "{u:?}");
        // Quantisation to integer counts limits the agreement to a few 0.01 px.
        assert!(
            (u[0] - 300.0).abs() < 0.05 && (u[1] - 2000.3).abs() < 0.05,
            "{u:?}"
        );
        assert!(e.iter().all(|e| e.flags == 0), "{e:?}");
    }

    #[test]
    fn vignetted_uniform_frame_without_flat_has_no_edges() {
        // Reference: a uniform object field has no edges (definition). Vignetting of
        // 40 % at the field ends (stronger than the simulated build, issue #8) must not
        // produce edges when no flat is given.
        let meta = Meta::tcd1304(Source::Sim);
        let n = meta.active_count;
        let mut rng = SplitMix64(5);
        let l: Vec<f64> = (0..n)
            .map(|i| 2000.0 * vignette(n, i) * (1.0 + 0.03 * rng.normal()))
            .collect();
        let c = Corrector::new(None, None, None);
        let out = c.apply(&meta, &frame_from_light(&meta, 3600.0, &l));
        let e = crate::edge::detect(&out, &Default::default(), None, &c.contamination);
        assert!(e.is_empty(), "{} edges", e.len());
    }

    #[test]
    fn half_dark_frame_without_flat_gives_the_one_edge() {
        // Reference: closed form: a straight edge blurred by a Gaussian line spread has one
        // 50 % point, wherever it lies, and a line without light has none (issue #204).
        let meta = Meta::tcd1304(Source::Sim);
        let n = meta.active_count;
        let c = Corrector::new(None, None, None);
        let find = |l: &[f64]| {
            let mut o = c.apply(&meta, &frame_from_light(&meta, 3600.0, l));
            o.follow_light();
            crate::edge::detect(&o, &Default::default(), None, &c.contamination)
        };
        let mut rng = SplitMix64(204);
        for bright_above in [true, false] {
            for u0 in [150.3, 700.8, 1823.4, 2990.6, 3500.2] {
                let l: Vec<f64> = (0..n)
                    .map(|i| {
                        let d = (i as f64 - u0) / 2.6 * if bright_above { 1.0 } else { -1.0 };
                        let v = 2000.0 * vignette(n, i) * crate::math::norm_cdf(d);
                        v + 0.02 * v * rng.normal() + 3.0 * rng.normal()
                    })
                    .collect();
                let e = find(&l);
                assert_eq!(e.len(), 1, "edge at {u0}: {} found", e.len());
                assert!((e[0].u_px - u0).abs() < 0.3, "{u0}: {}", e[0].u_px);
            }
        }
        let dark: Vec<f64> = (0..n).map(|_| 3.0 * rng.normal()).collect();
        assert!(find(&dark).is_empty());
    }
}
