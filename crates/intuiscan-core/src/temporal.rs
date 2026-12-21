//! Temporal contamination check across the frames of one capture (issue #38).
//!
//! A speck or film that settles on a window after the flat is fixed on the sensor, while
//! the edge it biases moves: with the Z traverse over steps and chamfers, with a change of
//! part, or because the part leaves the beam. The per-frame check
//! ([`crate::edge::detect`], bright-side wing model) cannot see a speck whose shadow
//! covers the transition from the dark side, because inside one frame it is
//! indistinguishable from a shifted edge. Here every pixel is looked at in the frames in
//! which it is in the open beam: pixels farther than [`OPEN_PX`] from every edge with
//! `t > 0.5`. Each frame is divided by the median of its open pixels (LED drift), and
//! the per-pixel mean over those frames is compared with its running median over
//! ±[`crate::preprocess::ENVELOPE_HALF`] px (vignetting, LED profile). A 5-px mean dip
//! or bump beyond max([`crate::edge::PLATEAU_FLOOR`],
//! [`crate::preprocess::CONTAMINATION_K`] robust σ) marks the pixels; every edge within
//! [`REACH_PX`] of a marked pixel, in every frame, gets edges-v1 bit 6.
//!
//! Limits (stated, not hidden): a pixel that is never in the open beam during the
//! capture (an edge that never moves by more than about `OPEN_PX` + the speck width,
//! e.g. a plain cylinder scanned at one diameter without an empty-beam frame) is left
//! unchecked ([`SpeckMap::unchecked`]); a speck that arrives during the capture shows
//! only in proportion to the open frames after it arrived.
//!
//! The method is the standard idea of a running flat ("scene-based non-uniformity
//! correction" uses the fact that a fixed-pattern defect stays at the same pixel while
//! the scene moves; Harris & Chiang, IEEE Trans. Image Processing 8(8):1148, 1999),
//! written here for a line sensor with known edge positions.

use crate::edge::{flags, Edge, PLATEAU_FLOOR};
use crate::math::median;
use crate::preprocess::{CONTAMINATION_BOX, CONTAMINATION_K, ENVELOPE_HALF};

/// Pixels at least this far from every edge are open beam. The real-ray ESF approaches
/// the open beam as about 0.25/d (t = 0.95 at 7 px, 0.99 at 25 px, sim/e2e real-ray
/// ESF), so at 40 px the residual wing is ≈ 0.6 %, below [`PLATEAU_FLOOR`]. Assumed value.
pub const OPEN_PX: f64 = 40.0;
/// Fewest open-beam frames a pixel needs to be checked. Assumed value.
pub const MIN_FRAMES: u32 = 5;
/// Frames with fewer open pixels are not used (their normalisation is unreliable).
/// Assumed value.
pub const MIN_OPEN_PIXELS: usize = 50;
/// An edge closer than this to a marked pixel is flagged: a window speck biases the
/// edge within ±0.6 mm of its centre (sim/e2e/study_imaging.py windows_contamination),
/// 37.5 px at 16 µm/px, and the marked run covers the speck shadow itself. Assumed value.
pub const REACH_PX: f64 = 40.0;

/// Open-beam statistics of every pixel over the frames of one capture.
#[derive(Debug, Clone)]
pub struct SpeckMap {
    sum: Vec<f64>,
    count: Vec<u32>,
}

/// Result of [`SpeckMap::finish`].
#[derive(Debug, Clone, Default)]
pub struct SpeckMask {
    /// Pixels in or next to a fixed dip or bump of the open beam.
    pub marked: Vec<bool>,
    /// Pixels with fewer than [`MIN_FRAMES`] open-beam frames (not checked).
    pub unchecked: Vec<bool>,
}

impl SpeckMap {
    pub fn new(n: usize) -> Self {
        Self {
            sum: vec![0.0; n],
            count: vec![0; n],
        }
    }

    /// Add one frame: its transmittance `t` and the edges found in it.
    pub fn add(&mut self, t: &[f64], edges: &[Edge]) {
        let n = t.len().min(self.sum.len());
        let open: Vec<usize> = (0..n)
            .filter(|&k| {
                t[k] > 0.5
                    && edges
                        .iter()
                        .all(|e| (k as f64 - e.u_px).abs() >= OPEN_PX || !e.u_px.is_finite())
            })
            .collect();
        if open.len() < MIN_OPEN_PIXELS {
            return;
        }
        let v: Vec<f64> = open.iter().map(|&k| t[k]).collect();
        let level = median(&v);
        if level <= 0.0 {
            return;
        }
        for &k in &open {
            self.sum[k] += t[k] / level;
            self.count[k] += 1;
        }
    }

    /// Mark fixed dips and bumps of the open beam.
    pub fn finish(&self) -> SpeckMask {
        let n = self.sum.len();
        let ok: Vec<bool> = self.count.iter().map(|&c| c >= MIN_FRAMES).collect();
        let m: Vec<f64> = (0..n)
            .map(|k| {
                if ok[k] {
                    self.sum[k] / self.count[k] as f64
                } else {
                    f64::NAN
                }
            })
            .collect();
        // Smooth reference: running median of the checked pixels (≥ 30 of them).
        let mut buf = Vec::with_capacity(2 * ENVELOPE_HALF + 1);
        let r: Vec<Option<f64>> = (0..n)
            .map(|k| {
                if !ok[k] {
                    return None;
                }
                buf.clear();
                let lo = k.saturating_sub(ENVELOPE_HALF);
                let hi = (k + ENVELOPE_HALF + 1).min(n);
                buf.extend((lo..hi).filter(|&j| ok[j]).map(|j| m[j]));
                (buf.len() >= 30).then(|| m[k] - median(&buf))
            })
            .collect();
        let h = CONTAMINATION_BOX / 2;
        let rb: Vec<Option<f64>> = (0..n)
            .map(|k| {
                let lo = k.saturating_sub(h);
                let hi = (k + h + 1).min(n);
                let v: Vec<f64> = (lo..hi).filter_map(|j| r[j]).collect();
                (v.len() == hi - lo).then(|| v.iter().sum::<f64>() / v.len() as f64)
            })
            .collect();
        let vals: Vec<f64> = rb.iter().flatten().copied().collect();
        let mut marked = vec![false; n];
        if !vals.is_empty() {
            let med = median(&vals);
            let dev: Vec<f64> = vals.iter().map(|v| (v - med).abs()).collect();
            let thr = (CONTAMINATION_K * 1.4826 * median(&dev)).max(PLATEAU_FLOOR);
            for (k, v) in rb.iter().enumerate() {
                if let Some(v) = v {
                    if (v - med).abs() > thr {
                        let lo = k.saturating_sub(h);
                        let hi = (k + h + 1).min(n);
                        marked[lo..hi].iter_mut().for_each(|c| *c = true);
                    }
                }
            }
        }
        SpeckMask {
            marked,
            unchecked: ok.iter().map(|&o| !o).collect(),
        }
    }
}

impl SpeckMask {
    /// Set edges-v1 bit 6 on an edge within [`REACH_PX`] of a marked pixel.
    pub fn flag(&self, edges: &mut [Edge]) {
        let n = self.marked.len();
        if n == 0 || !self.marked.iter().any(|&m| m) {
            return;
        }
        for e in edges.iter_mut() {
            if !e.u_px.is_finite() {
                continue;
            }
            let lo = (e.u_px - REACH_PX).floor().max(0.0) as usize;
            let hi = ((e.u_px + REACH_PX).ceil().max(0.0) as usize + 1).min(n);
            if lo < hi && self.marked[lo..hi].iter().any(|&m| m) {
                e.flags |= flags::CONTAMINATION;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::edge::{detect, DetectOptions};
    use crate::math::{norm_cdf, norm_cdf_integral};
    use crate::preprocess::Corrected;

    /// Pixel-integrated erf edge, dark below `u0` (closed form, see edge.rs tests).
    fn edge(n: usize, u0: f64, s: f64) -> Vec<f64> {
        (0..n)
            .map(|k| {
                let k = k as f64;
                s * (norm_cdf_integral((k + 0.5 - u0) / s) - norm_cdf_integral((k - 0.5 - u0) / s))
            })
            .collect()
    }

    /// Opaque 50 µm speck on the receiver window at Y = 62 mm that arrived after the
    /// flat, centred at pixel `c` (geometric model as in edge.rs `speck_frame`:
    /// fz = 50/(100 + 2·0.003·62000) = 10.6 % over a 23-px blur disc, NA 0.003,
    /// 0.1 mm slot, 16 µm per object pixel).
    fn speck(n: usize, c: f64) -> Vec<f64> {
        let fz = 50.0 / (100.0 + 2.0 * 0.003 * 62_000.0);
        let s = 2.0;
        let (a, b) = (c - 11.5, c + 11.5);
        (0..n)
            .map(|k| {
                let k = k as f64;
                1.0 - fz * (norm_cdf((k - a) / s) - norm_cdf((k - b) / s))
            })
            .collect()
    }

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> f64 {
            // SplitMix64 (Steele, Lea & Flood, OOPSLA 2014).
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
        }
        fn normal(&mut self) -> f64 {
            // Box–Muller.
            let (u1, u2) = (self.next().max(1e-300), self.next());
            (-2.0 * u1.ln()).sqrt() * (2.0 * core::f64::consts::PI * u2).cos()
        }
    }

    /// Frames of one capture: the edge sits at `u0s[i]` (NaN = part out of the beam),
    /// times the speck shadow at `speck_c` (None = clean window), with shot noise
    /// σ = 0.3 % at the open beam (≈ 1e5 e⁻, the predicted full well).
    fn capture(
        n: usize,
        u0s: &[f64],
        speck_c: Option<f64>,
        seed: u64,
    ) -> Vec<(Corrected, Vec<Edge>)> {
        let sig = 0.003;
        let mut rng = Rng(seed);
        let sp = speck_c.map(|c| speck(n, c));
        let opts = DetectOptions::default();
        u0s.iter()
            .map(|&u0| {
                let base = if u0.is_finite() {
                    edge(n, u0, 2.0)
                } else {
                    vec![1.0; n]
                };
                let t: Vec<f64> = (0..n)
                    .map(|k| {
                        let v = base[k] * sp.as_ref().map_or(1.0, |s| s[k]);
                        v + sig * v.max(0.05).sqrt() * rng.normal()
                    })
                    .collect();
                let var: Vec<f64> = t.iter().map(|v| sig * sig * v.max(0.05)).collect();
                let c = Corrected {
                    t,
                    var: Some(var),
                    saturated: vec![false; n],
                    scale: vec![1.0; n],
                };
                let e = detect(&c, &opts, None, &[]);
                (c, e)
            })
            .collect()
    }

    fn run(frames: &mut [(Corrected, Vec<Edge>)]) -> SpeckMask {
        let mut map = SpeckMap::new(frames[0].0.t.len());
        for (c, e) in frames.iter() {
            map.add(&c.t, e);
        }
        let mask = map.finish();
        for (_, e) in frames.iter_mut() {
            mask.flag(e);
        }
        mask
    }

    /// Edge positions of a Z traverse over a shoulder: 20 frames at the large diameter
    /// (edge at u = 200.37), 20 frames at a diameter 2 mm smaller (radius −1 mm, edge
    /// 62.5 px lower at 16 µm/px), plus `empty` frames with the part out of the beam.
    fn traverse(empty: usize) -> Vec<f64> {
        let mut u: Vec<f64> = (0..20).map(|i| 200.37 + 0.01 * i as f64).collect();
        u.extend((0..20).map(|i| 137.87 + 0.01 * i as f64));
        u.extend(std::iter::repeat_n(f64::NAN, empty));
        u
    }

    #[test]
    fn dark_side_speck_is_flagged_once_the_edge_has_moved() {
        // Reference: closed-form pixel-integrated erf edge times the blurred top-hat speck
        // shadow (geometric optics, sim/e2e/study_imaging.py, issue #4); every position
        // of edge.rs's per-frame blind zone (speck centre 1–14 px into the dark side,
        // bias up to 0.31 px = 5 µm, issue #38) must set bit 6 in every frame at that
        // diameter once the edge has moved off the speck (shoulder) or the beam was
        // empty for 5 frames.
        let n = 400;
        for empty in [0usize, 5] {
            let u = if empty == 0 {
                traverse(0)
            } else {
                // Same diameter throughout, plus empty-beam frames.
                let mut u: Vec<f64> = (0..40).map(|i| 200.37 + 0.01 * i as f64).collect();
                u.extend(std::iter::repeat_n(f64::NAN, empty));
                u
            };
            for off in -14..=-1 {
                let mut fr = capture(n, &u, Some(200.37 + off as f64), (40 + off) as u64);
                let per_frame = fr
                    .iter()
                    .take(20)
                    .filter(|(_, e)| e[0].flags & flags::CONTAMINATION != 0)
                    .count();
                run(&mut fr);
                for (i, (_, e)) in fr.iter().take(20).enumerate() {
                    assert_eq!(e.len(), 1);
                    assert!(
                        e[0].flags & flags::CONTAMINATION != 0,
                        "empty {empty} off {off} frame {i} not flagged (per-frame {per_frame}/20)"
                    );
                }
            }
        }
    }

    #[test]
    fn clean_moving_capture_raises_no_flag() {
        // Reference: same closed-form edge without a speck, shot noise 0.3 % (≈ 1e5 e⁻,
        // the predicted full well): a moving edge with a clean window must not set bit
        // 6 in any of 20 captures of 45 frames (the per-frame check alone allows 1 %).
        let n = 400;
        for seed in 0..20 {
            let mut fr = capture(n, &traverse(5), None, 100 + seed);
            let mask = run(&mut fr);
            assert!(!mask.marked.iter().any(|&m| m), "seed {seed}");
        }
    }

    #[test]
    fn static_edge_leaves_the_speck_pixels_unchecked() {
        // Reference: definition of the open beam (OPEN_PX). An edge that never moves and
        // no empty frame: pixels within 40 px of it are never open, so they are reported
        // as unchecked rather than as clean (the stated limit of this check).
        let n = 400;
        let u: Vec<f64> = (0..40).map(|i| 200.37 + 0.01 * i as f64).collect();
        let mut fr = capture(n, &u, Some(193.37), 7);
        let mask = run(&mut fr);
        assert!(mask.unchecked[170..230].iter().all(|&b| b));
        assert!(!mask.unchecked[300]);
    }
}
