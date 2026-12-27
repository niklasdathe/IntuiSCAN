//! The scanner's controller: one USB serial port that carries the pixels of a frame together
//! with its spindle angle, Z, LED current and temperature (`docs/formats/scan-stream-v1.md`).
//!
//! **Not run on hardware yet.** `sim/firmware/` runs the real firmware on a simulated controller
//! and records from it with this code.

use crate::{AcqError, Frame, LineSource};
use intuiscan_core::raw::{aux_flags, AuxRow, Meta, Source};
use intuiscan_wire::packet::{
    command_flags, errors, frame_flags, parse, test_pixel, unpack12, Parsed, FRAME_LEN, NO_TEMP,
};
use intuiscan_wire::{Command, FrameInfo, Op, Packet, Status, Timing, PIXELS, VERSION};
use std::io::{Read, Write};
use std::time::{Duration, Instant};

/// LED current of the carrier board and of its monitor (`docs/electronics/carrier-board.md`).
const LED_MA: f64 = 349.7;
const LED_V_PER_A: f64 = 5.99;
/// Converter: 12 bit at 3.3 V.
const V_PER_CODE: f64 = 3.3 / 4096.0;
/// Below 90 % of the current the frame is flagged; our own limit, no outside reference.
const LED_MIN: f64 = 0.9;
/// The LED driver is designed for 4.75 V at the box; flagged below 4.6 V, which leaves room for
/// the 1 % resistors of the monitor and the 3.3 V supply. Our own limit.
const SUPPLY_MIN_V: f64 = 4.6;
/// Play of the spindle index: index and counts are sampled by different edges.
const INDEX_PLAY: i64 = 1;
/// Play of the Z index. Z also moves backwards and then meets the other edge of the pulse, which
/// is assumed to be at most one encoder line (4 counts) wide; **unverified** for the A6-RS drive.
const Z_INDEX_PLAY: i64 = 4;

/// What to record.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Settings {
    pub exposure_us: f64,
    pub rate_hz: f64,
    /// Off for dark frames.
    pub led: bool,
    /// Read the unity-gain output of the sensor board (falls with light).
    pub unity: bool,
    pub z_um_per_count: f64,
    pub theta_counts_per_rev: f64,
    /// Z counts between two index pulses, one motor turn (`docs/electronics/lathe-board.md`: 5000).
    pub z_counts_per_turn: u32,
}

impl Settings {
    /// The start command: the fastest rate not above `rate_hz` that leaves room for the exposure.
    pub fn command(&self) -> Result<Command, AcqError> {
        let bad = |m: String| Err(AcqError::Protocol(m));
        if !(1.0..=1e6).contains(&self.theta_counts_per_rev) || self.z_um_per_count == 0.0 {
            return bad("encoder scale factors must not be 0".into());
        }
        if !(100..=1_000_000).contains(&self.z_counts_per_turn) {
            return bad(format!(
                "{} Z counts per motor turn: must be 100 to 1000000",
                self.z_counts_per_turn
            ));
        }
        let step = f64::from(intuiscan_wire::timing::EXPOSURE_STEP_US);
        let us = self.exposure_us;
        if !(us >= f64::from(intuiscan_wire::timing::MIN_EXPOSURE_US) && us <= 1e6)
            || us % step != 0.0
        {
            return bad(format!(
                "exposure {us} µs: must be a multiple of {step} µs, at least {}",
                intuiscan_wire::timing::MIN_EXPOSURE_US
            ));
        }
        if !(0.1..=1000.0).contains(&self.rate_hz) {
            return bad(format!("rate {} Hz out of range", self.rate_hz));
        }
        let Some((buffer, buffers)) = Timing::choose(us as u32, (self.rate_hz * 1000.0) as u32)
        else {
            return bad(format!("no frame timing for {us} µs"));
        };
        let on = |b: bool, f: u8| if b { f } else { 0 };
        Ok(Command {
            op: Op::Start,
            flags: on(self.led, command_flags::LED) | on(self.unity, command_flags::UNITY),
            buffer,
            buffers,
            exposure_us: us as u32,
            frames: 0,
        })
    }
}

/// Frame rate of a start command.
pub fn rate_hz(c: &Command) -> f64 {
    let results = f64::from(c.buffer) * f64::from(c.buffers);
    f64::from(intuiscan_wire::timing::TIMER_HZ / intuiscan_wire::timing::PIXEL_TICKS) / results
}

/// A packet that owns its pixels.
#[derive(Debug, Clone, PartialEq)]
pub enum Message {
    Frame(FrameInfo, Vec<u16>),
    Status(Status),
}

/// Packets from a byte stream. A read that returns 0 bytes means that the port was silent for its
/// timeout (see [`open`]) or was closed.
pub struct Link<T: Read + Write> {
    io: T,
    buf: Vec<u8>,
    at: usize,
    /// Bytes that belonged to no valid packet since the last status packet.
    pub skipped: usize,
    /// Bytes read.
    pub bytes: u64,
}

impl<T: Read + Write> Link<T> {
    pub fn new(io: T) -> Self {
        Link {
            io,
            buf: Vec::new(),
            at: 0,
            skipped: 0,
            bytes: 0,
        }
    }

    pub fn send(&mut self, c: &Command) -> Result<(), AcqError> {
        self.io.write_all(&c.encode())?;
        self.io.flush()?;
        Ok(())
    }

    /// Next valid packet; `None` when the port is silent.
    pub fn receive(&mut self) -> Result<Option<Message>, AcqError> {
        loop {
            match parse(&self.buf[self.at..]) {
                Parsed::Packet(p, n) => {
                    let m = match p {
                        Packet::Frame(i, px) => Message::Frame(i, unpack12(px).collect()),
                        Packet::Status(s) => Message::Status(s),
                    };
                    self.at += n;
                    return Ok(Some(m));
                }
                Parsed::Skip(n) => {
                    self.at += n;
                    self.skipped += n;
                }
                Parsed::More => {
                    self.buf.drain(..self.at);
                    self.at = 0;
                    let old = self.buf.len();
                    self.buf.resize(old + 4 * FRAME_LEN, 0);
                    let n = self.io.read(&mut self.buf[old..]);
                    self.buf.truncate(old + *n.as_ref().unwrap_or(&0));
                    match n? {
                        // Silence with a packet begun: its rest was lost, look behind its start.
                        0 if !self.buf.is_empty() => {
                            self.at = 1;
                            self.skipped += 1;
                        }
                        0 => return Ok(None),
                        n => self.bytes += n as u64,
                    }
                }
            }
        }
    }

    /// Send a command and wait for its answer; frames of an earlier run are thrown away.
    pub fn ask(&mut self, c: &Command, patience: Duration) -> Result<Status, AcqError> {
        self.send(c)?;
        let end = Instant::now() + patience;
        while Instant::now() < end {
            match self.receive()? {
                Some(Message::Status(s)) if s.version != VERSION => {
                    return Err(AcqError::Protocol(format!(
                        "the controller speaks version {} of the stream, this program version {VERSION}: update the older one",
                        s.version
                    )))
                }
                Some(Message::Status(s)) if s.error != errors::NONE => {
                    return Err(AcqError::Protocol(error_text(s.error)))
                }
                // The answer repeats the numbers of its command.
                Some(Message::Status(s))
                    if (s.buffer, s.buffers, s.exposure_us)
                        == (c.buffer, c.buffers, c.exposure_us)
                        && s.running == matches!(c.op, Op::Start | Op::LinkTest) =>
                {
                    self.skipped = 0;
                    return Ok(s);
                }
                Some(_) => {}
                None => break,
            }
        }
        Err(AcqError::Protocol(
            "no answer from the scanner: wrong port, or no scanner firmware on it".into(),
        ))
    }
}

fn error_text(code: u8) -> String {
    match code {
        errors::COMMAND => "the controller got a damaged or unknown command".into(),
        errors::TIMING => "the controller refuses this rate and exposure".into(),
        errors::SYNC => "the controller lost converter samples and stopped: readout and exposure no longer fit together".into(),
        c => format!("the controller stopped with unknown error {c}"),
    }
}

/// How long the controller may take to answer.
const PATIENCE: Duration = Duration::from_secs(3);

/// Counts by which the way between two index pulses misses a whole number of turns: 0 when no
/// count was lost or added, else the shift, taken as the smallest one that fits.
fn off_whole_turns(from: i32, to: i32, per_turn: i64) -> i64 {
    let rest = i64::from(to.wrapping_sub(from)).rem_euclid(per_turn);
    if rest > per_turn / 2 {
        rest - per_turn
    } else {
        rest
    }
}

/// Z counts that were lost or added between two index pulses.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ZSlip {
    /// The first frame that knows of the later index pulse. Its own Z was latched just before, so
    /// the shift begins between one motor turn before this frame and the frame after it.
    pub frame: u64,
    /// Shift of Z. Whole turns more or less look the same.
    pub counts: i64,
}

/// Frames of the scanner as a [`LineSource`].
pub struct ScannerSource<T: Read + Write> {
    link: Link<T>,
    meta: Meta,
    set: Settings,
    cmd: Command,
    firmware: [u8; 3],
    next: u64,
    index: Option<i32>,
    /// The Z index pulse that the later ones are compared with.
    z_index: Option<i32>,
    /// Frames the controller could not send because USB was too slow.
    pub dropped: u64,
    /// Frames missing for another reason: damaged on the way.
    pub damaged: u64,
    /// Z counts lost or added, as when the Z drive was off for a moment. Their frames carry
    /// [`aux_flags::Z_SLIP`].
    pub z_slips: Vec<ZSlip>,
}

impl<T: Read + Write> ScannerSource<T> {
    pub fn new(io: T, set: Settings) -> Result<Self, AcqError> {
        let cmd = set.command()?;
        let mut meta = Meta::tcd1304(Source::Sensor);
        meta.frame_rate_hz = rate_hz(&cmd);
        meta.polarity = if set.unity { "inverted" } else { "normal" }.into();
        meta.z_um_per_count = Some(set.z_um_per_count);
        meta.theta_counts_per_rev = Some(set.theta_counts_per_rev);
        Ok(ScannerSource {
            link: Link::new(io),
            meta,
            set,
            cmd,
            firmware: [0; 3],
            next: 0,
            index: None,
            z_index: None,
            dropped: 0,
            damaged: 0,
            z_slips: Vec::new(),
        })
    }

    pub fn start(&mut self) -> Result<(), AcqError> {
        self.firmware = self.link.ask(&self.cmd, PATIENCE)?.firmware;
        let [a, b, c] = self.firmware;
        self.meta.notes = format!("scanner firmware {a}.{b}.{c}, stream v{VERSION}");
        Ok(())
    }

    /// Stop the sensor; the LED goes off.
    pub fn stop(&mut self) -> Result<(), AcqError> {
        self.link
            .ask(&Command::plain(Op::Stop), PATIENCE)
            .map(|_| ())
    }

    pub fn rate_hz(&self) -> f64 {
        self.meta.frame_rate_hz
    }

    /// Compare the Z index pulses with each other. Without a pulse, or when Z has counted more
    /// than a motor turn since the last one, nothing shows that the Z encoder is alive (its lines
    /// are undefined while the drive is off).
    fn z_flags(&mut self, i: &FrameInfo) -> u32 {
        if i.flags & frame_flags::Z_INDEX == 0 {
            return aux_flags::Z_UNCONFIRMED;
        }
        let mut flags = 0;
        let per_turn = i64::from(self.set.z_counts_per_turn);
        // Always the same first pulse, so that single lost counts add up until they show; after a
        // slip the new one, so that a slip is reported once.
        let first = *self.z_index.get_or_insert(i.z_index);
        let counts = off_whole_turns(first, i.z_index, per_turn);
        if counts.abs() > Z_INDEX_PLAY {
            self.z_slips.push(ZSlip {
                frame: i.frame.into(),
                counts,
            });
            self.z_index = Some(i.z_index);
            flags |= aux_flags::Z_SLIP;
        }
        if i64::from(i.z.wrapping_sub(i.z_index)).abs() > per_turn + Z_INDEX_PLAY {
            flags |= aux_flags::Z_UNCONFIRMED;
        }
        flags
    }

    fn aux(&mut self, i: &FrameInfo) -> AuxRow {
        let mut flags = self.z_flags(i);
        let per_rev = self.set.theta_counts_per_rev.round() as i64;
        let theta = if i.flags & frame_flags::INDEX != 0 {
            // Whole turns lie between two index pulses; anything else is a lost or added count.
            if let Some(old) = self.index {
                let off = off_whole_turns(old, i.index, per_rev);
                if off.abs() > INDEX_PLAY {
                    flags |= aux_flags::THETA_SLIP;
                }
            }
            self.index = Some(i.index);
            i64::from(i.spindle.wrapping_sub(i.index)).rem_euclid(per_rev)
        } else {
            flags |= aux_flags::ENCODER_INDEX_MISSING;
            0
        };
        let led_ma = f64::from(i.led) * V_PER_CODE / LED_V_PER_A * 1000.0;
        if self.set.led && led_ma < LED_MIN * LED_MA {
            flags |= aux_flags::LED_NOT_SETTLED;
        }
        if f64::from(i.v5) * V_PER_CODE * 2.0 < SUPPLY_MIN_V {
            flags |= aux_flags::SUPPLY_LOW;
        }
        AuxRow {
            frame: u64::from(i.frame),
            t_us: f64::from(i.frame) * 1e6 / self.meta.frame_rate_hz,
            z_counts: i.z.into(),
            theta_counts: theta,
            exposure_us: self.set.exposure_us,
            led_ma,
            temp_head_c: if i.temp == NO_TEMP {
                f64::NAN
            } else {
                f64::from(i.temp) / 128.0
            },
            temp_lens_c: f64::NAN,
            flags,
        }
    }
}

impl<T: Read + Write> LineSource for ScannerSource<T> {
    fn meta(&self) -> &Meta {
        &self.meta
    }

    fn next_frame(&mut self) -> Result<Option<Frame>, AcqError> {
        loop {
            match self.link.receive()? {
                Some(Message::Frame(i, pixels)) if i.flags & frame_flags::TEST == 0 => {
                    let missing = u64::from(i.frame).saturating_sub(self.next);
                    let total = u64::from(i.dropped);
                    self.damaged += missing.saturating_sub(total.saturating_sub(self.dropped));
                    self.dropped = self.dropped.max(total);
                    self.next = u64::from(i.frame) + 1;
                    let aux = self.aux(&i);
                    return Ok(Some(Frame { pixels, aux }));
                }
                Some(Message::Frame(..)) => {}
                Some(Message::Status(s)) if s.error != errors::NONE => {
                    return Err(AcqError::Protocol(error_text(s.error)))
                }
                Some(Message::Status(_)) => {}
                None => {
                    return Err(AcqError::Protocol(
                        "the scanner went silent: cable, supply, or it restarted".into(),
                    ))
                }
            }
        }
    }
}

/// Result of the USB rate test.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LinkRate {
    pub frames: u64,
    pub wrong: u64,
    pub bytes_per_s: f64,
}

impl LinkRate {
    /// Full frames per second this link carries.
    pub fn frames_per_s(&self) -> f64 {
        self.bytes_per_s / FRAME_LEN as f64
    }
}

/// Let the controller send made-up frames as fast as it can for `time`, and check every pixel.
/// Needs only the controller module on a USB cable.
pub fn link_test<T: Read + Write>(io: T, time: Duration) -> Result<LinkRate, AcqError> {
    let mut link = Link::new(io);
    link.ask(&Command::plain(Op::LinkTest), PATIENCE)?;
    let (mut frames, mut wrong, mut next) = (0u64, 0u64, None);
    // The clock starts with the first frame, so that the start does not count.
    let mut start: Option<(Instant, u64)> = None;
    let bytes_per_s = loop {
        match link.receive()? {
            Some(Message::Frame(i, px)) if i.flags & frame_flags::TEST != 0 => {
                let (t0, b0) = *start.get_or_insert((Instant::now(), link.bytes));
                frames += 1;
                let good = px.len() == PIXELS
                    && next.is_none_or(|n| n == i.frame)
                    && px
                        .iter()
                        .enumerate()
                        .all(|(k, v)| *v == test_pixel(i.frame, k));
                wrong += u64::from(!good);
                next = Some(i.frame.wrapping_add(1));
                let s = t0.elapsed();
                if s >= time {
                    break (link.bytes - b0) as f64 / s.as_secs_f64();
                }
            }
            Some(_) => {}
            None => return Err(AcqError::Protocol("the scanner went silent".into())),
        }
    };
    link.ask(&Command::plain(Op::Stop), PATIENCE)?;
    Ok(LinkRate {
        frames,
        wrong,
        bytes_per_s,
    })
}

/// Open the scanner's serial port in raw 8N1 mode. Reads end after 2 s of silence.
#[cfg(unix)]
pub fn open(path: &str) -> Result<std::fs::File, AcqError> {
    use std::os::unix::{fs::OpenOptionsExt, io::AsRawFd};
    let f = std::fs::OpenOptions::new()
        .read(true)
        .write(true)
        // The port must not become this process's controlling terminal.
        .custom_flags(libc::O_NOCTTY)
        .open(path)?;
    // SAFETY: fd is valid while `f` lives; termios is filled in by tcgetattr before use.
    unsafe {
        let mut t: libc::termios = std::mem::zeroed();
        if libc::tcgetattr(f.as_raw_fd(), &mut t) != 0 {
            return Err(std::io::Error::last_os_error().into());
        }
        libc::cfmakeraw(&mut t);
        t.c_cc[libc::VMIN] = 0;
        t.c_cc[libc::VTIME] = 20;
        if libc::tcsetattr(f.as_raw_fd(), libc::TCSANOW, &t) != 0 {
            return Err(std::io::Error::last_os_error().into());
        }
    }
    Ok(f)
}

#[cfg(test)]
mod tests {
    use super::*;
    use intuiscan_wire::packet::{encode_frame, encode_status};

    /// Answers a start command and then plays packets.
    struct Fake {
        rx: Vec<u8>,
        at: usize,
        packets: Vec<Vec<u8>>,
    }
    impl Read for Fake {
        fn read(&mut self, b: &mut [u8]) -> std::io::Result<usize> {
            // Pieces of an odd size, as USB delivers them.
            let n = b.len().min(self.rx.len() - self.at).min(997);
            b[..n].copy_from_slice(&self.rx[self.at..self.at + n]);
            self.at += n;
            Ok(n)
        }
    }
    impl Write for Fake {
        fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
            let c = Command::decode(b.try_into().unwrap()).unwrap();
            let mut out = [0; FRAME_LEN];
            let n = encode_status(
                &mut out,
                &Status {
                    version: VERSION,
                    running: c.op == Op::Start,
                    firmware: [0, 1, 0],
                    buffer: c.buffer,
                    buffers: c.buffers,
                    exposure_us: c.exposure_us,
                    ..Default::default()
                },
            );
            self.rx.extend_from_slice(&out[..n]);
            if c.op == Op::Start {
                self.rx.extend(self.packets.drain(..).flatten());
            }
            Ok(b.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }

    fn frame(i: FrameInfo) -> Vec<u8> {
        let mut out = [0; FRAME_LEN];
        let n = encode_frame(&mut out, &i, &[i.frame as u16; PIXELS]);
        out[..n].to_vec()
    }

    fn info(frame: u32) -> FrameInfo {
        FrameInfo {
            flags: frame_flags::INDEX | frame_flags::Z_INDEX | frame_flags::LED,
            frame,
            z: -12_300 - 8 * frame as i32,
            z_index: -12_300,
            spindle: 100_000 + 960 * frame as i32,
            index: 100_000 + 2400 * (960 * frame as i32 / 2400),
            led: 2600,
            v5: 3103,
            temp: 2832,
            ..Default::default()
        }
    }

    fn settings() -> Settings {
        Settings {
            exposure_us: 200.0,
            rate_hz: 125.0,
            led: true,
            unity: false,
            z_um_per_count: 1.0,
            theta_counts_per_rev: 2400.0,
            z_counts_per_turn: 5000,
        }
    }

    fn source(packets: Vec<Vec<u8>>) -> ScannerSource<Fake> {
        // Rest of an earlier run in front.
        let rx = frame(info(77))[3000..].to_vec();
        let mut s = ScannerSource::new(Fake { rx, at: 0, packets }, settings()).unwrap();
        s.start().unwrap();
        s
    }

    #[test]
    fn frames_carry_their_own_angle_z_and_monitors() {
        // Reference: docs/formats/scan-stream-v1.md; closed form: 960 counts per frame of 2400
        // per turn; 2600 codes * 3.3 V / 4096 / 5.99 V/A = 349.7 mA; TMP117 1/128 °C.
        let mut s = source((0..6).map(|k| frame(info(k))).collect());
        assert_eq!(s.meta().polarity, "normal");
        assert_eq!(s.meta().frame_rate_hz, 125.0);
        for k in 0..6u32 {
            let f = s.next_frame().unwrap().unwrap();
            assert_eq!(f.pixels, vec![k as u16; PIXELS]);
            assert_eq!(f.aux.frame, u64::from(k));
            assert_eq!(f.aux.t_us, 8000.0 * f64::from(k));
            assert_eq!(f.aux.theta_counts, i64::from(960 * k % 2400));
            assert_eq!(f.aux.z_counts, -12_300 - 8 * i64::from(k));
            assert!((f.aux.led_ma - 349.7).abs() < 0.1);
            assert_eq!(f.aux.temp_head_c, 22.125);
            assert_eq!(f.aux.flags, 0);
        }
        assert_eq!((s.dropped, s.damaged), (0, 0));
        // Silence is an error, not the end of the recording.
        assert!(s.next_frame().is_err());
        s.stop().unwrap();
    }

    #[test]
    fn a_packet_cut_short_does_not_hide_the_answer() {
        // Reference: none (our own reader); regression test. 64 bytes of a frame can wait in the
        // USB controller from before the port was opened.
        let rx = frame(info(77))[..64].to_vec();
        let fake = Fake {
            rx,
            at: 0,
            packets: vec![],
        };
        ScannerSource::new(fake, settings())
            .unwrap()
            .start()
            .unwrap();
    }

    #[test]
    fn lost_frames_are_counted_by_cause() {
        // Reference: docs/formats/scan-stream-v1.md: frame numbers count exposures.
        let mut bad = frame(info(1));
        bad[2000] ^= 4;
        let late = FrameInfo {
            dropped: 2,
            ..info(5)
        };
        let mut s = source(vec![frame(info(0)), bad, frame(info(2)), frame(late)]);
        let got: Vec<u64> = (0..3)
            .map(|_| s.next_frame().unwrap().unwrap().aux.frame)
            .collect();
        assert_eq!(got, [0, 2, 5]);
        assert_eq!((s.dropped, s.damaged), (2, 1));
    }

    #[test]
    fn weak_light_low_supply_missing_index_and_slips_are_flagged() {
        // Reference: docs/formats/raw-v1.md, flags of aux.csv; carrier-board.md for the monitors.
        let mut p: Vec<FrameInfo> = (0..4).map(info).collect();
        p[0].flags = frame_flags::LED;
        p[1].led = 2300; // 309 mA
        p[2].v5 = 2700; // 4.35 V
        p[3].index += 5; // five counts lost since the last index
        p[3].temp = NO_TEMP;
        let mut s = source(p.into_iter().map(frame).collect());
        let a: Vec<AuxRow> = (0..4)
            .map(|_| s.next_frame().unwrap().unwrap().aux)
            .collect();
        // Reference: docs/electronics/lathe-board.md: one Z index per motor turn; before the first
        // one nothing shows that the drive is on.
        assert_eq!(
            a[0].flags,
            aux_flags::ENCODER_INDEX_MISSING | aux_flags::Z_UNCONFIRMED
        );
        assert_eq!(a[1].flags, aux_flags::LED_NOT_SETTLED);
        assert_eq!(a[2].flags, aux_flags::SUPPLY_LOW);
        assert_eq!(a[3].flags, aux_flags::THETA_SLIP);
        assert!(a[3].temp_head_c.is_nan());
    }

    /// Slips and frame flags of a Z axis given by (counted Z, counts at its last index pulse).
    fn z_run(z: &[(i32, i32)]) -> (Vec<ZSlip>, Vec<u32>) {
        let of = |(k, &(z, z_index)): (usize, &(i32, i32))| FrameInfo {
            flags: frame_flags::INDEX | frame_flags::Z_INDEX,
            z,
            z_index,
            ..info(k as u32)
        };
        let mut s = source(z.iter().enumerate().map(of).map(frame).collect());
        let flags = z
            .iter()
            .map(|_| s.next_frame().unwrap().unwrap().aux.flags)
            .collect();
        (s.z_slips, flags)
    }

    #[test]
    fn lost_z_counts_are_found_at_the_next_index() {
        // Reference: docs/electronics/lathe-board.md: 1250 lines, so 5000 counts between two index
        // pulses of the Z motor. Closed form: the counts are the true way minus what was lost.
        let slip = |frame, counts| ZSlip { frame, counts };
        // Three turns and back over the last pulse, which is met at its other edge.
        let good = [(900, 700), (5800, 5700), (15_800, 15_700), (15_600, 15_696)];
        let (slips, flags) = z_run(&good);
        assert!(slips.is_empty() && flags.iter().all(|f| *f == 0));
        // 1200 counts are lost while the drive is off, in frame 2; the next pulse shows it, once.
        let (slips, flags) = z_run(&[
            (900, 700),
            (5800, 5700),
            (7000, 5700),
            (9600, 9500),
            (14_600, 14_500),
        ]);
        assert_eq!(slips, [slip(3, -1200)]);
        assert_eq!(flags, [0, 0, 0, aux_flags::Z_SLIP, 0]);
        // 300 counts too many on the way back.
        let (slips, _) = z_run(&[(0, 100), (-5300, -5200)]);
        assert_eq!(slips, [slip(1, -300)]);
        // Two counts lost in every turn: too few to see at once, but they add up.
        let (slips, _) = z_run(&[(0, 0), (4998, 4998), (9996, 9996), (14_994, 14_994)]);
        assert_eq!(slips, [slip(3, -6)]);
        // Over the wrap of the 32-bit count.
        let near = i32::MAX - 100;
        let (slips, flags) = z_run(&[(near, near), (near, near.wrapping_add(5000))]);
        assert!(slips.is_empty() && flags.iter().all(|f| *f == 0));
    }

    #[test]
    fn z_without_its_index_pulses_is_not_confirmed() {
        // Reference: closed form: nobody can move more than one turn away from the last pulse
        // without meeting the next one.
        let (slips, flags) = z_run(&[(0, 0), (4999, 0), (5100, 0), (-5100, 0)]);
        let un = aux_flags::Z_UNCONFIRMED;
        assert_eq!((slips.len(), flags), (0, vec![0, 0, un, un]));
    }

    #[test]
    fn settings_become_the_right_command() {
        // Reference: 500 000 elements per second (TCD1304 at 2 MHz), 3703 of them before the flash.
        let c = settings().command().unwrap();
        assert_eq!((c.buffer, c.buffers, c.exposure_us), (4000, 1, 200));
        let long = Settings {
            exposure_us: 1100.0,
            ..settings()
        };
        assert!((rate_hz(&long.command().unwrap()) - 500_000.0 / 4253.0).abs() < 1e-9);
        for us in [0.0, 16.0, 201.0, f64::NAN, 1e9] {
            let s = Settings {
                exposure_us: us,
                ..settings()
            };
            assert!(s.command().is_err(), "{us}");
        }
        let none = Settings {
            z_counts_per_turn: 0,
            ..settings()
        };
        assert!(none.command().is_err());
    }
}
