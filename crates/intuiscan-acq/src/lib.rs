//! IntuiSCAN acquisition: the [`LineSource`] trait, the scanner's own controller ([`scanner`]), the Rossel TCD1304 serial/USB
//! protocol (UNTESTED on hardware), a synthetic replay source and the raw-v1 directory
//! reader/writer.
//!
//! The estimator never talks to hardware: it reads raw-v1 directories. Everything here
//! that touches a device is therefore replaceable by a recorded capture.

pub mod capture_io;
pub mod link;
pub mod pico;
pub mod rossel;
pub mod scanner;

use intuiscan_core::raw::{AuxRow, Capture, Meta};
use std::fmt;

/// One sensor frame with the auxiliary data latched with it.
#[derive(Debug, Clone, PartialEq)]
pub struct Frame {
    pub pixels: Vec<u16>,
    pub aux: AuxRow,
}

#[derive(Debug)]
pub enum AcqError {
    Io(std::io::Error),
    Protocol(String),
    Format(String),
}

impl fmt::Display for AcqError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            AcqError::Io(e) => write!(f, "I/O error: {e}"),
            AcqError::Protocol(s) => write!(f, "protocol error: {s}"),
            AcqError::Format(s) => write!(f, "format error: {s}"),
        }
    }
}
impl std::error::Error for AcqError {}
impl From<std::io::Error> for AcqError {
    fn from(e: std::io::Error) -> Self {
        AcqError::Io(e)
    }
}

/// A source of line-sensor frames (hardware, replay of a recorded capture, simulation).
pub trait LineSource {
    /// Capture-wide metadata of the frames this source produces.
    fn meta(&self) -> &Meta;
    /// Next frame, or `Ok(None)` when the source is exhausted.
    fn next_frame(&mut self) -> Result<Option<Frame>, AcqError>;
}

/// Source of the second (Pico) stream: θ/Z latched at the exposure midpoint, keyed by the
/// ICG frame counter (docs/electronics/design.md §2).
pub trait AuxSource {
    /// The aux row of `frame`, if it has arrived.
    fn aux_for(&mut self, frame: u64) -> Option<AuxRow>;
}

/// Aux stream held in memory (tests, replay).
#[derive(Debug, Clone, Default)]
pub struct VecAux(pub Vec<AuxRow>);

impl AuxSource for VecAux {
    fn aux_for(&mut self, frame: u64) -> Option<AuxRow> {
        self.0.iter().find(|r| r.frame == frame).cloned()
    }
}

/// Merge a pixel stream (aux of its own frames carry only the frame counter) with the
/// θ/Z stream by frame counter. Frames without a matching aux row keep their own row and
/// get flag bit 3 ("no θ/Z row") set, so that downstream stages give them no Z and no θ.
pub struct Merged<S: LineSource, A: AuxSource> {
    pub pixels: S,
    pub aux: A,
}

impl<S: LineSource, A: AuxSource> LineSource for Merged<S, A> {
    fn meta(&self) -> &Meta {
        self.pixels.meta()
    }
    fn next_frame(&mut self) -> Result<Option<Frame>, AcqError> {
        let Some(mut f) = self.pixels.next_frame()? else {
            return Ok(None);
        };
        match self.aux.aux_for(f.aux.frame) {
            Some(mut a) => {
                a.frame = f.aux.frame;
                if a.t_us == 0.0 {
                    a.t_us = f.aux.t_us;
                }
                f.aux = a;
            }
            None => f.aux.flags |= intuiscan_core::raw::aux_flags::AUX_MISSING,
        }
        Ok(Some(f))
    }
}

/// Replays a recorded or synthetic [`Capture`] frame by frame.
pub struct ReplaySource {
    cap: Capture,
    next: usize,
}

impl ReplaySource {
    pub fn new(cap: Capture) -> Self {
        ReplaySource { cap, next: 0 }
    }
}

impl LineSource for ReplaySource {
    fn meta(&self) -> &Meta {
        &self.cap.meta
    }
    fn next_frame(&mut self) -> Result<Option<Frame>, AcqError> {
        if self.next >= self.cap.frames.len() {
            return Ok(None);
        }
        let i = self.next;
        self.next += 1;
        Ok(Some(Frame {
            pixels: self.cap.frames[i].clone(),
            aux: self.cap.aux[i],
        }))
    }
}

/// Drain up to `max_frames` frames of a source into an in-memory [`Capture`].
pub fn record(src: &mut dyn LineSource, max_frames: usize) -> Result<Capture, AcqError> {
    let meta = src.meta().clone();
    let mut frames = Vec::new();
    let mut aux = Vec::new();
    while frames.len() < max_frames {
        match src.next_frame()? {
            Some(f) => {
                frames.push(f.pixels);
                aux.push(f.aux);
            }
            None => break,
        }
    }
    Ok(Capture { meta, frames, aux })
}

#[cfg(test)]
mod tests {
    use super::*;
    use intuiscan_core::raw::Source;

    fn cap(n: usize) -> Capture {
        let mut meta = Meta::tcd1304(Source::Sim);
        meta.pixels = 8;
        meta.active_first = 2;
        meta.active_count = 4;
        meta.dark_ref_pixels = [0, 2];
        let frames = (0..n).map(|i| vec![i as u16; 8]).collect();
        let aux = (0..n)
            .map(|i| AuxRow {
                frame: i as u64,
                ..Default::default()
            })
            .collect();
        Capture { meta, frames, aux }
    }

    #[test]
    fn replay_yields_all_frames_then_none() {
        // Reference: trait contract (no outside standard); regression test.
        let mut s = ReplaySource::new(cap(3));
        let c = record(&mut s, 10).unwrap();
        assert_eq!(c.frames.len(), 3);
        assert_eq!(c.frames[2][0], 2);
        assert!(s.next_frame().unwrap().is_none());
    }

    #[test]
    fn merge_by_frame_counter_latches_theta_and_flags_missing() {
        // Reference: docs/electronics/design.md §2 (Pico stream merged by ICG frame counter).
        let aux = VecAux(vec![
            AuxRow {
                frame: 0,
                theta_counts: 100,
                z_counts: 7,
                ..Default::default()
            },
            AuxRow {
                frame: 2,
                theta_counts: 300,
                ..Default::default()
            },
        ]);
        let mut m = Merged {
            pixels: ReplaySource::new(cap(3)),
            aux,
        };
        let c = record(&mut m, 3).unwrap();
        assert_eq!(c.aux[0].theta_counts, 100);
        assert_eq!(c.aux[0].z_counts, 7);
        assert_eq!(c.aux[2].theta_counts, 300);
        assert_ne!(
            c.aux[1].flags & intuiscan_core::raw::aux_flags::AUX_MISSING,
            0
        );
    }
}
