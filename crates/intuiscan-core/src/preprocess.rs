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
//! diffraction ringing). Without a flat frame `t` is normalised by a robust per-frame
//! bright level (90th percentile), and PRNU (photo-response non-uniformity) stays in
//! the signal. Flat-field correction is the standard two-point correction (EMVA 1288
//! Release 4.0, §8 "spatial non-uniformity", where the same dark/flat pair defines DSNU
//! and PRNU).

use crate::math::{median, quantile};
use crate::raw::Meta;
use serde::{Deserialize, Serialize};

/// Temporal noise model of one pixel in counts: `var = read_var + gain · L`, with `L`
/// the OB-clamped light signal in counts and `gain` the system gain K in counts per
/// electron (EMVA 1288 Release 4.0, eq. 6: σ²_y = K²σ²_d + K(μ_y − μ_y.dark)).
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
/// EMVA 1288 Release 4.0 §6.3 (σ² = mean((y_A − y_B)²)/2 removes fixed-pattern noise).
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
/// (EMVA 1288 Release 4.0 eq. 6 with one illuminated level:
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

/// Relative deviation of the flat from its 31-pixel running median above which a pixel
/// is marked as possibly contaminated (dust, scratch, stain on window or lens).
/// Assumed value; no outside reference (regression parameter, see docs/runtime).
pub const CONTAMINATION_REL: f64 = 0.05;

impl Corrector {
    pub fn new(dark: Option<Vec<f64>>, flat: Option<Vec<f64>>, noise: Option<NoiseModel>) -> Self {
        let contamination = match &flat {
            Some(f) => {
                let d = dark.clone().unwrap_or_else(|| vec![0.0; f.len()]);
                let g: Vec<f64> = f.iter().zip(&d).map(|(a, b)| a - b).collect();
                let w = 15usize;
                (0..g.len())
                    .map(|i| {
                        let lo = i.saturating_sub(w);
                        let hi = (i + w + 1).min(g.len());
                        let m = median(&g[lo..hi]);
                        m > 0.0 && ((g[i] - m) / m).abs() > CONTAMINATION_REL
                    })
                    .collect()
            }
            None => Vec::new(),
        };
        Corrector {
            dark,
            flat,
            noise,
            contamination,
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
                    .map(|(i, &fv)| (fv - d.map_or(0.0, |d| d[i])).max(1e-6))
                    .collect()
            }
            None => {
                let b = quantile(&l, 0.90).max(1e-6);
                vec![b; n]
            }
        };
        let t: Vec<f64> = l.iter().zip(&scale).map(|(a, s)| a / s).collect();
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

    fn frame_from_light(meta: &Meta, ob: f64, l: &[f64]) -> Vec<u16> {
        let mut f = vec![ob as u16; meta.pixels];
        for (i, v) in l.iter().enumerate() {
            f[meta.active_first + i] = (ob - v).round().clamp(0.0, 4095.0) as u16;
        }
        f
    }

    #[test]
    fn two_point_flat_field_recovers_transmittance() {
        // Reference: two-point (dark/flat) correction, EMVA 1288 Release 4.0 §8 —
        // for y = D + g·t·F' with per-pixel gain g (PRNU) and offset D (DSNU) the
        // correction (y − D)/(F − D) returns t exactly (closed form).
        let meta = Meta::tcd1304("sim");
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
    fn photon_transfer_recovers_gain() {
        // Reference: EMVA 1288 Release 4.0 eq. 6 — for Poisson electrons scaled by K and
        // Gaussian read noise σ_d, σ²_y = K²σ²_d + K·μ; synthetic data with K = 0.5
        // counts/e⁻ and read σ = 2 counts must return K within the statistical error.
        let meta = Meta::tcd1304("sim");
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
}
