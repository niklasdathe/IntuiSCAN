//! θ/Z stream of the Pico 2 (`docs/formats/aux-stream-v1.md`): one checksummed text line
//! per sensor frame, over any byte transport.
//!
//! **UNTESTED ON HARDWARE**: the firmware that sends it does not exist yet. The tests run
//! it over a pseudo-terminal (`crates/intuiscan-cli/tests/record.rs`).

use crate::{AcqError, AuxSource};
use intuiscan_core::raw::AuxRow;
use std::collections::BTreeMap;
use std::io::{BufRead, BufReader, Read};
use std::sync::mpsc::{Receiver, RecvTimeoutError};
use std::time::{Duration, Instant};

/// Start of every line.
pub const LINE_TAG: &str = "$ISA";
/// Longest accepted line (bytes); anything longer is noise.
const MAX_LINE: u64 = 256;

/// CRC-16/IBM-3740 (polynomial 0x1021, initial value 0xFFFF, no reflection; often called
/// CCITT-FALSE).
pub fn crc16(data: &[u8]) -> u16 {
    data.iter().fold(0xFFFF, |crc, b| {
        (0..8).fold(crc ^ (*b as u16) << 8, |c, _| {
            if c & 0x8000 != 0 {
                c << 1 ^ 0x1021
            } else {
                c << 1
            }
        })
    })
}

/// One line, without the line end: the row as raw-v1 `aux.csv` writes it, tag in front,
/// CRC of everything between `$` and `*` behind.
pub fn encode_line(r: &AuxRow) -> String {
    let body = format!("{},{}", &LINE_TAG[1..], intuiscan_core::raw::aux_row_csv(r));
    format!("${body}*{:04X}", crc16(body.as_bytes()))
}

/// Parse one line; `Err` says what is wrong with it.
pub fn parse_line(line: &str) -> Result<AuxRow, String> {
    let body = line.trim().strip_prefix('$').ok_or("no $")?;
    let (body, crc) = body.rsplit_once('*').ok_or("no checksum")?;
    let crc = u16::from_str_radix(crc, 16).map_err(|_| "bad checksum field")?;
    if crc != crc16(body.as_bytes()) {
        return Err("checksum mismatch".into());
    }
    let f: Vec<&str> = body.split(',').collect();
    if f.len() != 10 || f[0] != &LINE_TAG[1..] {
        return Err("not an ISA line with 9 values".into());
    }
    fn get<T: std::str::FromStr>(s: &str) -> Result<T, String> {
        s.trim().parse().map_err(|_| format!("bad value {s:?}"))
    }
    Ok(AuxRow {
        frame: get(f[1])?,
        t_us: get(f[2])?,
        z_counts: get(f[3])?,
        theta_counts: get(f[4])?,
        exposure_us: get(f[5])?,
        led_ma: get(f[6])?,
        temp_head_c: get(f[7])?,
        temp_lens_c: get(f[8])?,
        flags: get(f[9])?,
    })
}

/// [`AuxSource`] over a serial port. A thread reads the port, so rows that arrive before
/// or after their frame are both found; a damaged line loses only its own row.
pub struct PicoAux {
    rx: Receiver<Result<AuxRow, String>>,
    rows: BTreeMap<u64, AuxRow>,
    /// Longest wait for the row of a frame that was already read.
    timeout: Duration,
    /// Lines that were rejected.
    pub bad_lines: usize,
    closed: bool,
}

impl PicoAux {
    pub fn new(io: impl Read + Send + 'static, timeout: Duration) -> Self {
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let mut r = BufReader::new(io);
            // The port can be opened in the middle of a line: the first line, if it is
            // damaged, is not counted.
            let mut first = true;
            let mut buf = Vec::new();
            loop {
                buf.clear();
                match (&mut r).take(MAX_LINE).read_until(b'\n', &mut buf) {
                    Ok(0) | Err(_) => return,
                    Ok(_) => {}
                }
                let line = String::from_utf8_lossy(&buf);
                if line.trim().is_empty() {
                    continue;
                }
                let row = parse_line(&line);
                if !(first && row.is_err()) && tx.send(row).is_err() {
                    return;
                }
                first = false;
            }
        });
        PicoAux {
            rx,
            rows: BTreeMap::new(),
            timeout,
            bad_lines: 0,
            closed: false,
        }
    }

    /// Wait until the first row arrived: the stream is there.
    pub fn wait_first(&mut self, timeout: Duration) -> Result<(), AcqError> {
        let end = Instant::now() + timeout;
        while self.rows.is_empty() {
            if !self.pump(end) {
                return Err(AcqError::Protocol(format!(
                    "no valid θ/Z line within {timeout:?} ({} damaged)",
                    self.bad_lines
                )));
            }
        }
        Ok(())
    }

    /// Take one line; false when none came before `end` or the port is closed.
    fn pump(&mut self, end: Instant) -> bool {
        if self.closed {
            return false;
        }
        match self
            .rx
            .recv_timeout(end.saturating_duration_since(Instant::now()))
        {
            Ok(Ok(r)) => {
                self.rows.insert(r.frame, r);
            }
            Ok(Err(_)) => self.bad_lines += 1,
            Err(RecvTimeoutError::Timeout) => return false,
            Err(RecvTimeoutError::Disconnected) => {
                self.closed = true;
                return false;
            }
        }
        true
    }
}

impl AuxSource for PicoAux {
    fn aux_for(&mut self, frame: u64) -> Option<AuxRow> {
        let end = Instant::now() + self.timeout;
        // Lines come in frame order: a later row means that this one was lost.
        while self.rows.range(frame..).next().is_none() && self.pump(end) {}
        // Frames are asked for in order, so older rows are never needed again.
        self.rows = self.rows.split_off(&frame);
        self.rows.remove(&frame)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(frame: u64) -> AuxRow {
        AuxRow {
            frame,
            t_us: frame as f64 * 8000.0,
            z_counts: -12_345 - frame as i64,
            theta_counts: 7 * frame as i64,
            exposure_us: 200.0,
            led_ma: 350.0,
            temp_head_c: 22.125,
            temp_lens_c: 22.0,
            flags: 0,
        }
    }

    #[test]
    fn crc_check_value() {
        // Reference: CRC RevEng catalogue, CRC-16/IBM-3740: check("123456789") = 0x29B1.
        assert_eq!(crc16(b"123456789"), 0x29B1);
    }

    #[test]
    fn format_document_example_and_damage() {
        // Reference: docs/formats/aux-stream-v1.md; every example line there must parse.
        let doc = include_str!("../../../docs/formats/aux-stream-v1.md");
        let ex: Vec<&str> = doc.lines().filter(|l| l.starts_with(LINE_TAG)).collect();
        assert!(!ex.is_empty());
        for l in &ex {
            assert_eq!(encode_line(&parse_line(l).unwrap()), *l);
        }
        // A CRC-16 finds every single-byte error (burst of ≤ 16 bits; Peterson & Brown,
        // Cyclic Codes for Error Detection, 1961).
        let good = encode_line(&row(5));
        assert_eq!(parse_line(&good).unwrap(), row(5));
        for i in 0..good.len() {
            let mut b = good.clone().into_bytes();
            b[i] ^= 0x01;
            // Hex digits A–F may legally be written in lower case; no other change passes.
            let s = String::from_utf8_lossy(&b).into_owned();
            assert!(parse_line(&s).is_err(), "{s}");
        }
    }

    #[test]
    fn lost_and_damaged_lines_lose_only_their_own_row() {
        // Reference: docs/electronics/design.md §5: a dropped row must never pair a frame
        // with the row of another frame.
        let mut text = String::from("45,1,2*12\n"); // tail of a cut line
        for k in [0u64, 1, 3, 4, 5] {
            let mut l = encode_line(&row(k));
            if k == 4 {
                l = l.replace("22.125", "92.125");
            }
            text.push_str(&l);
            text.push_str("\r\n");
        }
        let mut p = PicoAux::new(
            std::io::Cursor::new(text.into_bytes()),
            Duration::from_secs(5),
        );
        p.wait_first(Duration::from_secs(5)).unwrap();
        let got: Vec<Option<u64>> = (0..7).map(|k| p.aux_for(k).map(|r| r.frame)).collect();
        assert_eq!(got, [Some(0), Some(1), None, Some(3), None, Some(5), None]);
        assert_eq!(p.bad_lines, 1);
    }

    #[test]
    fn silent_port_is_an_error() {
        // Reference: none (behaviour of our own reader); regression test.
        let mut p = PicoAux::new(std::io::empty(), Duration::from_millis(10));
        assert!(p.wait_first(Duration::from_millis(50)).is_err());
    }
}
