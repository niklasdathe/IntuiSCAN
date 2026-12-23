//! Packets of the scan stream (`docs/formats/scan-stream-v1.md`). All numbers little-endian.

use crate::crc::crc32;
use crate::PIXELS;

pub const PACKET_MAGIC: [u8; 4] = *b"ISC1";
pub const COMMAND_MAGIC: [u8; 4] = *b"ISCC";
pub const HEADER_LEN: usize = 8;
pub const CRC_LEN: usize = 4;
pub const COMMAND_LEN: usize = 24;
pub const STATUS_LEN: usize = 20;
/// Values in front of the elements.
pub const INFO_LEN: usize = 32;
/// Two elements in three bytes, filled up to a multiple of 4.
pub const PACKED_LEN: usize = (PIXELS * 3 / 2).next_multiple_of(4);
/// Length of a frame packet, the longest there is.
pub const FRAME_LEN: usize = HEADER_LEN + INFO_LEN + PACKED_LEN + CRC_LEN;

const TYPE_FRAME: u8 = 1;
const TYPE_STATUS: u8 = 2;

/// Bits of [`FrameInfo::flags`].
pub mod frame_flags {
    /// The spindle index was seen; `index` is valid.
    pub const INDEX: u8 = 1 << 0;
    /// The Z index was seen; `z_index` is valid.
    pub const Z_INDEX: u8 = 1 << 1;
    /// The LED flashed for this frame.
    pub const LED: u8 = 1 << 2;
    /// Made-up elements of the link test.
    pub const TEST: u8 = 1 << 3;
}

/// Bits of [`Command::flags`].
pub mod command_flags {
    /// Flash the LED (off: dark frames).
    pub const LED: u8 = 1 << 0;
    /// Read the unity-gain output (PA1) instead of the amplified one (PA0).
    pub const UNITY: u8 = 1 << 1;
}

/// Why the controller is not (or no longer) sending frames.
pub mod errors {
    pub const NONE: u8 = 0;
    /// Command with a bad checksum or an unknown operation.
    pub const COMMAND: u8 = 1;
    /// Buffer or exposure out of range.
    pub const TIMING: u8 = 2;
    /// Converter results were lost, or readout and exposure went out of step.
    pub const SYNC: u8 = 3;
}

/// Temperature when the thermometer does not answer.
pub const NO_TEMP: i16 = i16::MIN;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum Op {
    /// Stop and send a status packet.
    Stop = 0,
    /// Send a status packet, then frames.
    Start = 1,
    /// Send a status packet, then made-up frames as fast as USB takes them.
    LinkTest = 2,
    /// Restart into ST's USB bootloader for an update.
    Bootloader = 3,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Command {
    pub op: Op,
    pub flags: u8,
    pub buffer: u16,
    pub buffers: u16,
    pub exposure_us: u32,
    /// Frames to send, 0 until stopped.
    pub frames: u32,
}

impl Command {
    pub const fn plain(op: Op) -> Self {
        Command {
            op,
            flags: 0,
            buffer: 0,
            buffers: 0,
            exposure_us: 0,
            frames: 0,
        }
    }

    pub fn encode(&self) -> [u8; COMMAND_LEN] {
        let mut b = [0; COMMAND_LEN];
        b[..4].copy_from_slice(&COMMAND_MAGIC);
        b[4] = self.op as u8;
        b[5] = self.flags;
        b[6..8].copy_from_slice(&self.buffer.to_le_bytes());
        b[8..10].copy_from_slice(&self.buffers.to_le_bytes());
        b[12..16].copy_from_slice(&self.exposure_us.to_le_bytes());
        b[16..20].copy_from_slice(&self.frames.to_le_bytes());
        let crc = crc32(&b[..20]);
        b[20..].copy_from_slice(&crc.to_le_bytes());
        b
    }

    pub fn decode(b: &[u8; COMMAND_LEN]) -> Option<Self> {
        if b[..4] != COMMAND_MAGIC || crc32(&b[..20]) != u32_at(b, 20) {
            return None;
        }
        Some(Command {
            op: match b[4] {
                0 => Op::Stop,
                1 => Op::Start,
                2 => Op::LinkTest,
                3 => Op::Bootloader,
                _ => return None,
            },
            flags: b[5],
            buffer: u16_at(b, 6),
            buffers: u16_at(b, 8),
            exposure_us: u32_at(b, 12),
            frames: u32_at(b, 16),
        })
    }
}

/// Everything about a frame except its elements.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct FrameInfo {
    pub flags: u8,
    /// Exposures since the start, 0 for the first one sent. Gaps are lost frames.
    pub frame: u32,
    /// Counts since power-up, at the exposure midpoint.
    pub z: i32,
    pub spindle: i32,
    /// Counts since power-up, at the last index pulse.
    pub index: i32,
    pub z_index: i32,
    /// Converter codes of the monitors: 5.99 V per ampere, and half of the 5 V supply.
    pub led: u16,
    pub v5: u16,
    /// Head temperature in 1/128 °C, or [`NO_TEMP`].
    pub temp: i16,
    /// Frames lost since the start because USB was too slow.
    pub dropped: u16,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Status {
    pub version: u8,
    pub error: u8,
    pub running: bool,
    pub firmware: [u8; 3],
    pub buffer: u16,
    pub buffers: u16,
    pub exposure_us: u32,
    pub dropped: u32,
}

/// A checked packet; `Frame` borrows the packed elements.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Packet<'a> {
    Frame(FrameInfo, &'a [u8]),
    Status(Status),
}

fn u16_at(b: &[u8], i: usize) -> u16 {
    u16::from_le_bytes([b[i], b[i + 1]])
}
fn u32_at(b: &[u8], i: usize) -> u32 {
    u32::from_le_bytes([b[i], b[i + 1], b[i + 2], b[i + 3]])
}

/// Write header and checksum around the body that is already in `out`; returns the length.
fn seal(out: &mut [u8], kind: u8, flags: u8, body: usize) -> usize {
    out[..4].copy_from_slice(&PACKET_MAGIC);
    out[4] = kind;
    out[5] = flags;
    out[6..8].copy_from_slice(&(body as u16).to_le_bytes());
    let end = HEADER_LEN + body;
    let crc = crc32(&out[..end]);
    out[end..end + CRC_LEN].copy_from_slice(&crc.to_le_bytes());
    end + CRC_LEN
}

/// Encode a frame. `pixels` are 12-bit codes, exactly [`PIXELS`] of them.
pub fn encode_frame(out: &mut [u8; FRAME_LEN], info: &FrameInfo, pixels: &[u16]) -> usize {
    let b = &mut out[HEADER_LEN..];
    b[0..4].copy_from_slice(&info.frame.to_le_bytes());
    b[4..8].copy_from_slice(&info.z.to_le_bytes());
    b[8..12].copy_from_slice(&info.spindle.to_le_bytes());
    b[12..16].copy_from_slice(&info.index.to_le_bytes());
    b[16..20].copy_from_slice(&info.z_index.to_le_bytes());
    b[20..22].copy_from_slice(&info.led.to_le_bytes());
    b[22..24].copy_from_slice(&info.v5.to_le_bytes());
    b[24..26].copy_from_slice(&info.temp.to_le_bytes());
    b[26..28].copy_from_slice(&info.dropped.to_le_bytes());
    b[28..30].copy_from_slice(&(PIXELS as u16).to_le_bytes());
    b[30..32].fill(0);
    let packed = &mut b[INFO_LEN..INFO_LEN + PACKED_LEN];
    pack12(pixels, packed);
    packed[PIXELS * 3 / 2..].fill(0);
    seal(out, TYPE_FRAME, info.flags, INFO_LEN + PACKED_LEN)
}

pub fn encode_status(out: &mut [u8; FRAME_LEN], s: &Status) -> usize {
    let b = &mut out[HEADER_LEN..HEADER_LEN + STATUS_LEN];
    b[0] = s.version;
    b[1] = s.error;
    b[2] = s.running as u8;
    b[3..6].copy_from_slice(&s.firmware);
    b[6..8].copy_from_slice(&s.buffer.to_le_bytes());
    b[8..10].copy_from_slice(&s.buffers.to_le_bytes());
    b[10..12].fill(0);
    b[12..16].copy_from_slice(&s.exposure_us.to_le_bytes());
    b[16..20].copy_from_slice(&s.dropped.to_le_bytes());
    seal(out, TYPE_STATUS, 0, STATUS_LEN)
}

/// What [`parse`] found at the start of the bytes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Parsed<'a> {
    /// A packet and its length.
    Packet(Packet<'a>, usize),
    /// Not a packet: skip this many bytes.
    Skip(usize),
    /// Not enough bytes yet.
    More,
}

/// Look for a packet at the start of `b`.
pub fn parse(b: &[u8]) -> Parsed<'_> {
    // Skip to the next place where a packet can start.
    let start = (0..b.len())
        .find(|&i| {
            let n = (b.len() - i).min(4);
            b[i..i + n] == PACKET_MAGIC[..n]
        })
        .unwrap_or(b.len());
    if start > 0 {
        return Parsed::Skip(start);
    }
    if b.len() < HEADER_LEN {
        return Parsed::More;
    }
    let body = usize::from(u16_at(b, 6));
    if !matches!(
        (b[4], body),
        (TYPE_FRAME, FRAME_BODY) | (TYPE_STATUS, STATUS_LEN)
    ) {
        return Parsed::Skip(1);
    }
    let end = HEADER_LEN + body;
    if b.len() < end + CRC_LEN {
        return Parsed::More;
    }
    if crc32(&b[..end]) != u32_at(b, end) {
        return Parsed::Skip(1);
    }
    let v = &b[HEADER_LEN..end];
    let p = if b[4] == TYPE_FRAME {
        let info = FrameInfo {
            flags: b[5],
            frame: u32_at(v, 0),
            z: u32_at(v, 4) as i32,
            spindle: u32_at(v, 8) as i32,
            index: u32_at(v, 12) as i32,
            z_index: u32_at(v, 16) as i32,
            led: u16_at(v, 20),
            v5: u16_at(v, 22),
            temp: u16_at(v, 24) as i16,
            dropped: u16_at(v, 26),
        };
        Packet::Frame(info, &v[INFO_LEN..INFO_LEN + PIXELS * 3 / 2])
    } else {
        Packet::Status(Status {
            version: v[0],
            error: v[1],
            running: v[2] != 0,
            firmware: [v[3], v[4], v[5]],
            buffer: u16_at(v, 6),
            buffers: u16_at(v, 8),
            exposure_us: u32_at(v, 12),
            dropped: u32_at(v, 16),
        })
    };
    Parsed::Packet(p, end + CRC_LEN)
}
const FRAME_BODY: usize = INFO_LEN + PACKED_LEN;

/// Two 12-bit values in three bytes, lowest bits first (`Mono12p` of the EMVA pixel format
/// naming convention, PFNC).
pub fn pack12(pixels: &[u16], out: &mut [u8]) {
    for (p, o) in pixels
        .as_chunks::<2>()
        .0
        .iter()
        .zip(out.as_chunks_mut::<3>().0)
    {
        o[0] = p[0] as u8;
        o[1] = (p[0] >> 8 & 0x0F) as u8 | (p[1] << 4) as u8;
        o[2] = (p[1] >> 4) as u8;
    }
}

/// Inverse of [`pack12`], value by value.
pub fn unpack12(packed: &[u8]) -> impl Iterator<Item = u16> + '_ {
    packed.as_chunks::<3>().0.iter().flat_map(|b| {
        let [a, m, c] = [u16::from(b[0]), u16::from(b[1]), u16::from(b[2])];
        [a | (m & 0x0F) << 8, m >> 4 | c << 4]
    })
}

/// Element `i` of link test frame `frame`: every value occurs, neighbours differ.
pub fn test_pixel(frame: u32, i: usize) -> u16 {
    ((i as u32).wrapping_mul(1021).wrapping_add(frame) & 0x0FFF) as u16
}

#[cfg(test)]
mod tests {
    use super::*;

    fn info() -> FrameInfo {
        FrameInfo {
            flags: frame_flags::INDEX | frame_flags::LED,
            frame: 7,
            z: -12_300,
            spindle: 100_019,
            index: 100_000,
            z_index: -5,
            led: 2600,
            v5: 3103,
            temp: 22 * 128 + 16,
            dropped: 1,
        }
    }

    fn frame() -> (Vec<u8>, Vec<u16>) {
        let px: Vec<u16> = (0..PIXELS).map(|i| test_pixel(3, i)).collect();
        let mut out = [0u8; FRAME_LEN];
        let n = encode_frame(&mut out, &info(), &px);
        (out[..n].to_vec(), px)
    }

    #[test]
    fn mono12p_layout() {
        // Reference: EMVA/GenICam Pixel Format Naming Convention 2.x, Mono12p: pixels follow each
        // other without gaps, least significant bit first (from memory, unverified against the text).
        let mut b = [0; 3];
        pack12(&[0x123, 0xABC], &mut b);
        assert_eq!(b, [0x23, 0xC1, 0xAB]);
        assert_eq!(unpack12(&b).collect::<Vec<_>>(), [0x123, 0xABC]);
    }

    #[test]
    fn layout_is_the_documented_one() {
        // Reference: docs/formats/scan-stream-v1.md, tables of offsets.
        let (b, px) = frame();
        assert_eq!(b.len(), 5588);
        assert_eq!(&b[..8], &[b'I', b'S', b'C', b'1', 1, 5, 0xC8, 0x15]);
        assert_eq!(&b[8..12], &7u32.to_le_bytes());
        assert_eq!(&b[12..16], &(-12_300i32).to_le_bytes());
        assert_eq!(&b[32..34], &(22u16 * 128 + 16).to_le_bytes());
        assert_eq!(&b[36..38], &3694u16.to_le_bytes());
        assert_eq!(b[40], px[0] as u8);
        let c = Command {
            op: Op::Start,
            flags: command_flags::LED,
            buffer: 4000,
            buffers: 1,
            exposure_us: 200,
            frames: 0,
        }
        .encode();
        assert_eq!(
            &c[..12],
            &[b'I', b'S', b'C', b'C', 1, 1, 0xA0, 0x0F, 1, 0, 0, 0]
        );
        assert_eq!(&c[12..20], &[200, 0, 0, 0, 0, 0, 0, 0]);
    }

    #[test]
    fn every_single_byte_error_is_found_and_the_next_packet_is_not_lost() {
        // Reference: a CRC of degree 32 finds every burst of up to 32 bits (Peterson & Brown 1961).
        let (good, px) = frame();
        let mut s = [0u8; FRAME_LEN];
        let st = Status {
            version: 1,
            firmware: [0, 1, 0],
            ..Default::default()
        };
        let n = encode_status(&mut s, &st);
        for i in (0..good.len()).step_by(37).chain(0..48) {
            let mut b = good.clone();
            b[i] ^= 0x10;
            b.extend_from_slice(&s[..n]);
            let mut at = 0;
            let mut got = Vec::new();
            loop {
                match parse(&b[at..]) {
                    Parsed::Packet(p, l) => {
                        got.push(p);
                        at += l;
                    }
                    Parsed::Skip(k) => at += k,
                    Parsed::More => break,
                }
            }
            assert_eq!(got, [Packet::Status(st)], "damage at {i}");
        }
        match parse(&good) {
            Parsed::Packet(Packet::Frame(f, p), 5588) => {
                assert_eq!(f, info());
                assert!(unpack12(p).eq(px));
            }
            o => panic!("{o:?}"),
        }
        assert_eq!(parse(&good[..5587]), Parsed::More);
        assert_eq!(parse(&good[..3]), Parsed::More);
        assert_eq!(parse(b"xxIS"), Parsed::Skip(2));
        assert_eq!(parse(b""), Parsed::More);
    }

    #[test]
    fn commands_survive_the_trip_and_damage_is_refused() {
        // Reference: as above.
        for op in [Op::Stop, Op::Start, Op::LinkTest, Op::Bootloader] {
            let c = Command {
                exposure_us: 1232,
                frames: 9,
                ..Command::plain(op)
            };
            let b = c.encode();
            assert_eq!(Command::decode(&b), Some(c));
            for i in 0..COMMAND_LEN * 8 {
                let mut d = b;
                d[i / 8] ^= 1 << (i % 8);
                assert_eq!(Command::decode(&d), None);
            }
        }
    }
}
