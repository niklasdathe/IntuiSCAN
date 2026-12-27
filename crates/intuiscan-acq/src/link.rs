//! Plausibility checks of a freshly recorded capture against what was asked of the sensor
//! board (issue #12). The byte order of the Rossel link, its real frame rate and the pixel
//! layout are unverified until a board exists; a wrong assumption gives a file that looks
//! fine, so `intuiscan record` says what does not fit.
//!
//! References: STM32F401 datasheet: 12-bit ADC, so no sample exceeds 4095. Toshiba
//! TCD1304DG datasheet: 32 dummy outputs (16 dummy, 13 light-shielded, 3 more), then 3648
//! signal outputs.

use crate::{AcqError, Frame, LineSource};
use intuiscan_core::raw::{Capture, Meta};
use std::time::Instant;

/// Largest allowed deviation of the frame rate; a crystal is off by far less.
const RATE_TOL: f64 = 0.02;
/// Shorter recordings say too little about the rate.
const RATE_MIN_FRAMES: usize = 50;

/// Notes when the first and the last frame arrived.
pub struct Timed<S: LineSource> {
    pub inner: S,
    first: Option<Instant>,
    last: Option<Instant>,
    n: usize,
}

impl<S: LineSource> Timed<S> {
    pub fn new(inner: S) -> Self {
        Timed {
            inner,
            first: None,
            last: None,
            n: 0,
        }
    }

    /// Mean arrival rate (Hz), None for a recording of fewer than 50 frames.
    pub fn rate_hz(&self) -> Option<f64> {
        let s = self.last?.duration_since(self.first?).as_secs_f64();
        (self.n >= RATE_MIN_FRAMES && s > 0.0).then(|| (self.n - 1) as f64 / s)
    }
}

impl<S: LineSource> LineSource for Timed<S> {
    fn meta(&self) -> &Meta {
        self.inner.meta()
    }
    fn next_frame(&mut self) -> Result<Option<Frame>, AcqError> {
        let f = self.inner.next_frame()?;
        if f.is_some() {
            let now = Instant::now();
            self.first.get_or_insert(now);
            self.last = Some(now);
            self.n += 1;
        }
        Ok(f)
    }
}

/// What does not fit in `cap`; empty when all is plausible.
pub fn check(cap: &Capture, rate_hz: Option<f64>, commanded_hz: f64) -> Vec<String> {
    let mut out = Vec::new();
    let full = (1u32 << cap.meta.adc_bits.min(16)) - 1;
    let above = |f: fn(u16) -> u16| cap.frames.iter().flatten().any(|&v| u32::from(f(v)) > full);
    if above(|v| v) {
        out.push(if above(u16::swap_bytes) {
            format!("pixel values above {full} in either byte order: the stream is out of step or not a pixel stream")
        } else {
            format!("pixel values above {full}, but none after swapping their bytes: record again with the other --byte-order")
        });
        // The pixels mean nothing, so the layout cannot be judged.
    } else if cap.meta.kind == "flat" {
        out.extend(check_layout(cap));
    }
    if let Some(r) = rate_hz.filter(|r| (r / commanded_hz - 1.0).abs() > RATE_TOL) {
        out.push(format!(
            "frames arrive at {r:.1} Hz, {commanded_hz:.1} Hz was commanded: the board read the command differently (byte order) or the link is too slow; exposure and frame times are not to be trusted"
        ));
    }
    out
}

/// In a flat the light must begin at `active_first`.
fn check_layout(cap: &Capture) -> Option<String> {
    let first = cap.meta.active_first;
    let n = cap.frames.len() as f64;
    let mean = |i: usize| cap.frames.iter().map(|f| f64::from(f[i])).sum::<f64>() / n;
    let avg = |r: std::ops::Range<usize>| {
        let l = r.len() as f64;
        r.map(mean).sum::<f64>() / l
    };
    if cap.frames.iter().any(|f| f.len() < first + 40) || first < 16 || n == 0.0 {
        return None;
    }
    let dark = avg(first - 16..first - 6);
    let lit = avg(first + 10..first + 30);
    // Below 2 % of full scale the field-mask foil or the housing shades the first pixels.
    if (lit - dark).abs() < 0.02 * f64::from(1u32 << cap.meta.adc_bits.min(16)) {
        return None;
    }
    let begin = (first - 16..first + 30)
        .find(|&i| ((mean(i) - dark) / (lit - dark)) > 0.5)
        .unwrap_or(first + 30);
    (begin != first).then(|| {
        format!("the light begins at pixel {begin}, not at {first}: the pixel layout of the board differs from meta.json active_first")
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{record, ReplaySource};
    use intuiscan_core::raw::{AuxRow, Source};

    /// A flat as the sensor sends it: dark level 3000 up to the first signal output, 1000
    /// (inverted output, bright) from there.
    fn flat(begin: usize, order: fn(u16) -> u16) -> Capture {
        let mut meta = Meta::tcd1304(Source::Sensor);
        meta.kind = "flat".into();
        let line: Vec<u16> = (0..3694)
            .map(|i| order(if i < begin { 3000 } else { 1000 }))
            .collect();
        Capture {
            meta,
            frames: vec![line; 60],
            aux: vec![AuxRow::default(); 60],
        }
    }

    // Reference: STM32F401 datasheet, 12-bit ADC: 4095 is the largest sample.
    #[test]
    fn swapped_bytes_are_named() {
        assert!(check(&flat(32, |v| v), None, 125.0).is_empty());
        let w = check(&flat(32, u16::swap_bytes), None, 125.0);
        assert!(w.len() == 1 && w[0].contains("other --byte-order"), "{w:?}");
        let mut c = flat(32, |v| v);
        c.frames[7][100] = 0xFFFF;
        let w = check(&c, None, 125.0);
        assert!(w.len() == 1 && w[0].contains("out of step"), "{w:?}");
    }

    // Reference: Toshiba TCD1304DG datasheet, output order: 32 dummy outputs before S1.
    #[test]
    fn shifted_pixel_layout_is_named() {
        for (begin, ok) in [(32, true), (31, false), (29, false), (36, false)] {
            let w = check(&flat(begin, |v| v), None, 125.0);
            assert_eq!(w.is_empty(), ok, "{begin}: {w:?}");
            assert!(ok || w[0].contains(&format!("at pixel {begin},")));
        }
        let mut dim = flat(36, |v| v);
        dim.frames.iter_mut().flatten().for_each(|v| *v = 3000);
        assert!(check(&dim, None, 125.0).is_empty());
    }

    // Reference: definition of the rate, (n − 1) intervals over the time they took.
    #[test]
    fn wrong_frame_rate_is_named() {
        assert!(check(&flat(32, |v| v), Some(124.0), 125.0).is_empty());
        let w = check(&flat(32, |v| v), Some(62.5), 125.0);
        assert!(w.len() == 1 && w[0].contains("62.5 Hz"), "{w:?}");
        let mut t = Timed::new(ReplaySource::new(flat(32, |v| v)));
        let t0 = Instant::now();
        record(&mut t, 60).unwrap();
        // The replay cannot be slower than the whole call took.
        assert!(t.rate_hz().unwrap() >= 59.0 / t0.elapsed().as_secs_f64());
        let mut short = Timed::new(ReplaySource::new(flat(32, |v| v)));
        record(&mut short, 49).unwrap();
        assert!(short.rate_hz().is_none());
    }
}
