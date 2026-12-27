//! IntuiSCAN acquisition: the [`LineSource`] trait, the scanner's controller ([`scanner`], UNTESTED on
//! hardware), a replay source and the raw-v1 directory reader/writer.
//!
//! The estimator never talks to hardware: it reads raw-v1 directories. Everything here
//! that touches a device is therefore replaceable by a recorded capture.

pub mod capture_io;
pub mod link;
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
}
