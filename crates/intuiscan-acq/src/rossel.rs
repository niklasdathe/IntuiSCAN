//! Esben Rossel's open TCD1304 driver protocol on an STM32F401 "black pill"
//! (<https://tcd1304.wordpress.com/the-firmware/>, summarised in
//! `docs/electronics/design.md` §2).
//!
//! **UNTESTED ON HARDWARE.** Facts taken from the published description: the host sends
//! 12 bytes `0x45 0x52 | SH u32 | ICG u32 | continuous u8 | averages u8`; every frame
//! returned is 3694 × u16 = 7388 bytes; fM = 2.0 MHz; integration `t_int = SH / fM`;
//! `ICG = n·SH ≥ 14776` (≥ 30000 with averaging). **Unpublished, therefore configurable
//! and unverified:** the byte order of the u32 fields ([`ByteOrder`], default
//! little-endian = native STM32), the byte order of the u16 pixels, and which of the
//! 3694 values are dummies (raw-v1 assumes active pixels 32…3679).

use crate::{AcqError, Frame, LineSource};
use intuiscan_core::raw::{AuxRow, Meta, Source, TCD1304_ELEMENTS};
use std::io::{Read, Write};

pub const MAGIC: [u8; 2] = [0x45, 0x52];
pub const COMMAND_LEN: usize = 12;
pub const FRAME_BYTES: usize = TCD1304_ELEMENTS * 2;
/// Master clock of the USB/UART firmware builds (published).
pub const FM_HZ: f64 = 2.0e6;
/// Minimum ICG period in timer ticks (published).
pub const ICG_MIN: u32 = 14776;
pub const ICG_MIN_AVERAGING: u32 = 30000;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ByteOrder {
    Little,
    Big,
}

impl ByteOrder {
    pub fn u32_bytes(self, v: u32) -> [u8; 4] {
        match self {
            ByteOrder::Little => v.to_le_bytes(),
            ByteOrder::Big => v.to_be_bytes(),
        }
    }
    pub fn u16_from(self, b: [u8; 2]) -> u16 {
        match self {
            ByteOrder::Little => u16::from_le_bytes(b),
            ByteOrder::Big => u16::from_be_bytes(b),
        }
    }
}

/// Acquisition command.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Command {
    /// Shutter (SH) period in fM ticks; integration time = sh / 2 MHz.
    pub sh: u32,
    /// ICG (frame) period in fM ticks; must be a multiple of `sh` and ≥ [`ICG_MIN`].
    pub icg: u32,
    /// Keep sending frames until stopped.
    pub continuous: bool,
    /// Number of frames averaged on the microcontroller (1 = none).
    pub averages: u8,
}

impl Command {
    /// Command for an integration time and frame rate. SH = t_int·fM; ICG is the
    /// multiple of SH nearest to fM/rate that respects the published minimum.
    pub fn for_exposure(exposure_us: f64, rate_hz: f64, averages: u8) -> Result<Self, AcqError> {
        let sh = (exposure_us * 1e-6 * FM_HZ).round();
        if !(sh >= 1.0 && sh <= u32::MAX as f64) {
            return Err(AcqError::Protocol(format!(
                "exposure {exposure_us} µs out of range"
            )));
        }
        let sh = sh as u32;
        let min = if averages > 1 {
            ICG_MIN_AVERAGING
        } else {
            ICG_MIN
        };
        let want = (FM_HZ / rate_hz).round().max(min as f64);
        let n = (want / sh as f64).ceil().max(1.0) as u32;
        let icg = n
            .checked_mul(sh)
            .ok_or_else(|| AcqError::Protocol("ICG overflow".into()))?;
        let c = Command {
            sh,
            icg,
            continuous: true,
            averages: averages.max(1),
        };
        c.validate()?;
        Ok(c)
    }

    pub fn validate(&self) -> Result<(), AcqError> {
        let min = if self.averages > 1 {
            ICG_MIN_AVERAGING
        } else {
            ICG_MIN
        };
        if self.sh == 0 || !self.icg.is_multiple_of(self.sh) {
            return Err(AcqError::Protocol("ICG must be a multiple of SH".into()));
        }
        if self.icg < min {
            return Err(AcqError::Protocol(format!(
                "ICG {} < minimum {min}",
                self.icg
            )));
        }
        Ok(())
    }

    pub fn encode(&self, order: ByteOrder) -> [u8; COMMAND_LEN] {
        let mut b = [0u8; COMMAND_LEN];
        b[0..2].copy_from_slice(&MAGIC);
        b[2..6].copy_from_slice(&order.u32_bytes(self.sh));
        b[6..10].copy_from_slice(&order.u32_bytes(self.icg));
        b[10] = self.continuous as u8;
        b[11] = self.averages;
        b
    }

    pub fn exposure_us(&self) -> f64 {
        self.sh as f64 / FM_HZ * 1e6
    }
    pub fn frame_rate_hz(&self) -> f64 {
        FM_HZ / self.icg as f64
    }
}

/// Decode one 7388-byte reply into 3694 pixel values.
pub fn decode_frame(bytes: &[u8], order: ByteOrder) -> Result<Vec<u16>, AcqError> {
    if bytes.len() != FRAME_BYTES {
        return Err(AcqError::Protocol(format!(
            "frame of {} bytes, expected {FRAME_BYTES}",
            bytes.len()
        )));
    }
    Ok(bytes
        .as_chunks::<2>()
        .0
        .iter()
        .map(|c| order.u16_from(*c))
        .collect())
}

/// Rossel-protocol frame source over any byte transport (serial port, USB CDC, test
/// double). The device is started with [`RosselSource::start`].
pub struct RosselSource<T: Read + Write> {
    io: T,
    meta: Meta,
    cmd: Command,
    cmd_order: ByteOrder,
    pix_order: ByteOrder,
    count: u64,
}

impl<T: Read + Write> RosselSource<T> {
    pub fn new(
        io: T,
        cmd: Command,
        cmd_order: ByteOrder,
        pix_order: ByteOrder,
    ) -> Result<Self, AcqError> {
        cmd.validate()?;
        let mut meta = Meta::tcd1304(Source::Sensor);
        meta.frame_rate_hz = cmd.frame_rate_hz();
        meta.notes =
            "Rossel protocol; byte orders and active-pixel range unverified on hardware".into();
        Ok(RosselSource {
            io,
            meta,
            cmd,
            cmd_order,
            pix_order,
            count: 0,
        })
    }

    /// Send the 12-byte command.
    pub fn start(&mut self) -> Result<(), AcqError> {
        let b = self.cmd.encode(self.cmd_order);
        self.io.write_all(&b)?;
        self.io.flush()?;
        Ok(())
    }

    pub fn into_inner(self) -> T {
        self.io
    }
}

impl<T: Read + Write> LineSource for RosselSource<T> {
    fn meta(&self) -> &Meta {
        &self.meta
    }
    fn next_frame(&mut self) -> Result<Option<Frame>, AcqError> {
        let mut buf = vec![0u8; FRAME_BYTES];
        let mut got = 0;
        while got < FRAME_BYTES {
            let n = self.io.read(&mut buf[got..])?;
            if n == 0 {
                if got == 0 {
                    return Ok(None);
                }
                return Err(AcqError::Protocol(format!(
                    "short frame: {got} of {FRAME_BYTES} bytes"
                )));
            }
            got += n;
        }
        let pixels = decode_frame(&buf, self.pix_order)?;
        let frame = self.count;
        self.count += 1;
        Ok(Some(Frame {
            pixels,
            aux: AuxRow {
                frame,
                // Host-side nominal time of the exposure midpoint; replaced by the Pico
                // stream when merged.
                t_us: frame as f64 * 1e6 / self.cmd.frame_rate_hz(),
                exposure_us: self.cmd.exposure_us(),
                temp_head_c: f64::NAN,
                temp_lens_c: f64::NAN,
                ..Default::default()
            },
        }))
    }
}

/// Open a serial/USB-CDC device node in raw 8N1 mode (Unix only).
#[cfg(unix)]
pub fn open_serial(path: &str) -> Result<std::fs::File, AcqError> {
    use std::os::unix::{fs::OpenOptionsExt, io::AsRawFd};
    let f = std::fs::OpenOptions::new()
        .read(true)
        .write(true)
        // The port must not become this process's controlling terminal.
        .custom_flags(libc::O_NOCTTY)
        .open(path)?;
    // SAFETY: fd is valid for the lifetime of `f`; termios is fully initialised by
    // tcgetattr before use.
    unsafe {
        let mut t: libc::termios = std::mem::zeroed();
        if libc::tcgetattr(f.as_raw_fd(), &mut t) != 0 {
            return Err(std::io::Error::last_os_error().into());
        }
        libc::cfmakeraw(&mut t);
        t.c_cc[libc::VMIN] = 1;
        t.c_cc[libc::VTIME] = 0;
        if libc::tcsetattr(f.as_raw_fd(), libc::TCSANOW, &t) != 0 {
            return Err(std::io::Error::last_os_error().into());
        }
    }
    Ok(f)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    struct Duplex {
        rx: Cursor<Vec<u8>>,
        tx: Vec<u8>,
    }
    impl Read for Duplex {
        fn read(&mut self, b: &mut [u8]) -> std::io::Result<usize> {
            self.rx.read(b)
        }
    }
    impl Write for Duplex {
        fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
            self.tx.extend_from_slice(b);
            Ok(b.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }

    #[test]
    fn command_layout_is_12_bytes_magic_sh_icg_cont_avg() {
        // Reference: Rossel firmware description (tcd1304.wordpress.com/the-firmware/),
        // as summarised in docs/electronics/design.md §2: 45 52 | SH u32 | ICG u32 | cont | avg.
        let c = Command {
            sh: 0x0102_0304,
            icg: 0x0102_0304 * 2,
            continuous: true,
            averages: 3,
        };
        let le = c.encode(ByteOrder::Little);
        assert_eq!(le.len(), 12);
        assert_eq!(&le[0..2], &[0x45, 0x52]);
        assert_eq!(&le[2..6], &[4, 3, 2, 1]);
        assert_eq!(le[10], 1);
        assert_eq!(le[11], 3);
        let be = c.encode(ByteOrder::Big);
        assert_eq!(&be[2..6], &[1, 2, 3, 4]);
    }

    #[test]
    fn exposure_and_rate_follow_published_timing() {
        // Reference: t_int = SH/fM with fM = 2 MHz; hard limit 135.3 Hz at ICG = 14776
        // (docs/electronics/design.md §2).
        let c = Command::for_exposure(1000.0, 100.0, 1).unwrap();
        assert_eq!(c.sh, 2000);
        assert_eq!(c.icg % c.sh, 0);
        assert!((c.exposure_us() - 1000.0).abs() < 1e-9);
        assert!(c.frame_rate_hz() <= FM_HZ / ICG_MIN as f64 + 1e-9);
        assert!((FM_HZ / ICG_MIN as f64 - 135.3).abs() < 0.1);
        let fast = Command::for_exposure(100.0, 1000.0, 1).unwrap();
        assert!(fast.icg >= ICG_MIN);
        assert!(Command {
            sh: 1000,
            icg: 1000,
            continuous: true,
            averages: 1
        }
        .validate()
        .is_err());
    }

    #[test]
    fn source_sends_command_and_decodes_frames() {
        // Reference: reply = 3694 × u16 = 7388 bytes per frame (Rossel firmware, design.md §2).
        let mut rx = Vec::new();
        for f in 0..2u16 {
            for i in 0..TCD1304_ELEMENTS {
                rx.extend_from_slice(&((i as u16 + f * 7) & 0x0FFF).to_le_bytes());
            }
        }
        let io = Duplex {
            rx: Cursor::new(rx),
            tx: Vec::new(),
        };
        let cmd = Command::for_exposure(2000.0, 100.0, 1).unwrap();
        let mut s = RosselSource::new(io, cmd, ByteOrder::Little, ByteOrder::Little).unwrap();
        s.start().unwrap();
        let f0 = s.next_frame().unwrap().unwrap();
        let f1 = s.next_frame().unwrap().unwrap();
        assert!(s.next_frame().unwrap().is_none());
        assert_eq!(f0.pixels.len(), 3694);
        assert_eq!(f0.pixels[100], 100);
        assert_eq!(f1.pixels[100], 107);
        assert_eq!(f1.aux.frame, 1);
        let tx = s.into_inner().tx;
        assert_eq!(tx.len(), 12);
        assert_eq!(&tx[0..2], &[0x45, 0x52]);
    }

    #[test]
    fn short_frame_is_an_error() {
        let io = Duplex {
            rx: Cursor::new(vec![0u8; 100]),
            tx: Vec::new(),
        };
        let cmd = Command::for_exposure(2000.0, 50.0, 1).unwrap();
        let mut s = RosselSource::new(io, cmd, ByteOrder::Little, ByteOrder::Big).unwrap();
        assert!(s.next_frame().is_err());
    }
}
