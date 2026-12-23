//! What the scanner's controller and the PC say to each other (`docs/formats/scan-stream-v1.md`),
//! and the sensor timing that follows from a start command. Used by the firmware (`firmware/`)
//! and by the host (`intuiscan-acq::scanner`), so both sides cannot drift apart.
//!
//! No allocation, no I/O, no floating point.
#![cfg_attr(not(test), no_std)]

pub mod count;
pub mod crc;
pub mod packet;
pub mod timing;

pub use packet::{Command, FrameInfo, Op, Packet, Status};
pub use timing::{Timing, TimingError};

/// Output elements of the TCD1304DG (32 dummy, 3648 signal, 14 dummy).
pub const PIXELS: usize = 3694;
/// Version of the stream, sent in every status packet.
pub const VERSION: u8 = 1;
