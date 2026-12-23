//! Timer values for one frame of the TCD1304DG.
//!
//! One frame of the 84 MHz frame timer (TIM2), `period` ticks long:
//!
//! ```text
//! 0        ICG low (SH pulse inside)     readout, 3694 elements of 2 us         LED on     period
//! |--------[__|‾‾|______]---------------------------------------------|------[########]|
//!                       ^ first element                                          ^ counters latched
//! ```
//!
//! The LED flashes only after the last element was read, so its current does not disturb the
//! conversion. The charge of a flash is read out in the next frame.
//!
//! References: Toshiba TCD1304DG datasheet: φM 2 MHz, one element lasts 4 φM periods, ICG and SH
//! pulse timing (limits **unverified** against the text, see `docs/electronics/firmware.md`);
//! ST RM0368 rev. 4 for the timers.

use crate::PIXELS;

/// Clock of the timers TIM2, TIM3 and TIM5.
pub const TIMER_HZ: u32 = 84_000_000;
/// Ticks of one φM period (2 MHz).
pub const FM_TICKS: u32 = 42;
/// Ticks of one sensor element, and of one converter trigger: 2 µs.
pub const PIXEL_TICKS: u32 = 4 * FM_TICKS;
/// Tick at which the converter is triggered, in every element time counted from the frame start.
/// The LED current is sampled at tick 0 (exposure midpoint), between two element conversions.
pub const TRIGGER_TICK: u32 = 30;
/// An element is converted this many ticks after its start: 15 + 12 converter cycles of 4 ticks
/// then sample until 0.1 µs before the element ends, as late as the amplifier needs.
pub const SAMPLE_TICK: u32 = 95;
/// Converter results before element 0.
pub const LEAD: usize = 9;

/// ICG falls this long after the LED went off.
const ICG_FALL: u32 = 10 * US;
/// SH rises after ICG fell: 0.5 µs (datasheet typical).
const SH_RISE: u32 = ICG_FALL + US / 2;
/// SH pulse 2 µs (datasheet at least 1 µs).
const SH_FALL: u32 = SH_RISE + 2 * US;
/// ICG rises: element 0 starts here. About 4.7 µs after SH fell (datasheet at least 1 µs, typical 5).
const ICG_RISE: u32 = LEAD as u32 * PIXEL_TICKS + TRIGGER_TICK - SAMPLE_TICK;
const US: u32 = TIMER_HZ / 1_000_000;

/// Results in the converter's buffer: at least one frame, at most what fits the memory twice.
pub const MIN_BUFFER: u16 = (LEAD + PIXELS) as u16;
pub const MAX_BUFFER: u16 = 4320;
/// 125 frames per second.
pub const DEFAULT_BUFFER: u16 = 4000;
/// The LED needs 4.6 µs to settle (`docs/electronics/carrier-board.md`).
pub const MIN_EXPOSURE_US: u32 = 20;
/// Exposures are multiples of this, so that the midpoint falls on tick 0 of an element time.
pub const EXPOSURE_STEP_US: u32 = 4;
const US_PER_RESULT: u32 = 2;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TimingError {
    /// Buffer length outside `MIN_BUFFER..=MAX_BUFFER`, or no buffer per frame.
    Buffer,
    /// Shorter than `MIN_EXPOSURE_US`, not a multiple of `EXPOSURE_STEP_US`, or it would
    /// overlap the readout.
    Exposure,
}

/// All values in ticks of the frame timer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Timing {
    pub period: u32,
    pub icg_fall: u32,
    pub sh_rise: u32,
    pub sh_fall: u32,
    pub icg_rise: u32,
    /// The LED is on from here to the end of the frame.
    pub led_on: u32,
    /// Exposure midpoint: counters and LED current are latched.
    pub latch: u32,
}

impl Timing {
    /// `buffer` converter results per buffer, `buffers` buffers per frame. Only the first buffer
    /// of a frame holds elements; more of them make the frame, and the room for the exposure, longer.
    pub fn new(buffer: u16, buffers: u16, exposure_us: u32) -> Result<Self, TimingError> {
        if !(MIN_BUFFER..=MAX_BUFFER).contains(&buffer) || buffers == 0 {
            return Err(TimingError::Buffer);
        }
        let results = u32::from(buffer) * u32::from(buffers);
        let room_us = (results - u32::from(MIN_BUFFER)) * US_PER_RESULT;
        if exposure_us < MIN_EXPOSURE_US
            || !exposure_us.is_multiple_of(EXPOSURE_STEP_US)
            || exposure_us > room_us
        {
            return Err(TimingError::Exposure);
        }
        let period = results
            .checked_mul(PIXEL_TICKS)
            .ok_or(TimingError::Buffer)?;
        Ok(Timing {
            period,
            icg_fall: ICG_FALL,
            sh_rise: SH_RISE,
            sh_fall: SH_FALL,
            icg_rise: ICG_RISE,
            led_on: period - exposure_us * US,
            latch: period - exposure_us * US / 2,
        })
    }

    /// Buffer length and buffers per frame for an exposure and a wanted rate: the fastest rate
    /// not above `rate_mhz` (millihertz) that leaves room for the exposure.
    pub fn choose(exposure_us: u32, rate_mhz: u32) -> Option<(u16, u16)> {
        let results_per_s = u64::from(TIMER_HZ / PIXEL_TICKS);
        let need = u32::from(MIN_BUFFER) + exposure_us.div_ceil(US_PER_RESULT);
        let want = (results_per_s * 1000).div_ceil(u64::from(rate_mhz.max(1)));
        let want = u32::try_from(want).ok()?.max(need);
        let buffers = want.div_ceil(u32::from(MAX_BUFFER));
        // Few buffers may not reach `want` exactly; round up to the next length that does.
        let buffer = want.div_ceil(buffers).max(u32::from(MIN_BUFFER));
        let r = (u16::try_from(buffer).ok()?, u16::try_from(buffers).ok()?);
        Timing::new(r.0, r.1, exposure_us).ok().map(|_| r)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pulses_keep_the_sensor_datasheets_limits() {
        // Reference: Toshiba TCD1304DG datasheet, timing requirements (from memory, unverified):
        // ICG to SH 100..1000 ns, SH pulse >= 1000 ns, SH to ICG rise >= 1000 ns; an element
        // lasts 4 periods of φM; 3694 elements at 0.5 MHz = 7.388 ms.
        let ns = |t: u32| t as f64 * 1e9 / TIMER_HZ as f64;
        for (b, m, e) in [
            (4000, 1, 20),
            (4000, 1, 592),
            (4320, 1, 1232),
            (3703, 2, 7404),
        ] {
            let t = Timing::new(b, m, e).unwrap();
            assert!((100.0..=1000.0).contains(&ns(t.sh_rise - t.icg_fall)));
            assert!(ns(t.sh_fall - t.sh_rise) >= 1000.0);
            assert!(ns(t.icg_rise - t.sh_fall) >= 1000.0);
            let end = ns(t.icg_rise) + 7.388e6;
            assert!(ns(t.led_on) >= end, "LED on during readout: {t:?}");
            assert_eq!(t.period - t.led_on, e * 84);
            assert_eq!(t.period - t.latch, e * 42);
        }
    }

    #[test]
    fn conversions_do_not_collide() {
        // Reference: ST RM0368 rev. 4 section 11.5: a conversion takes sampling time + 12
        // converter cycles (4 ticks each here). Section 11.3.9: a regular trigger that comes
        // during an injected conversion waits for its end; one during a regular conversion is lost.
        let (regular, injected) = (4 * (15 + 12), 4 * (3 + 12));
        let sync = 3 * 4; // trigger latency, at most 3 converter cycles (F401 datasheet)
        let t = Timing::new(4000, 1, 200).unwrap();
        assert_eq!(t.latch % PIXEL_TICKS, 0);
        // the regular conversion before the latch is over,
        assert!(TRIGGER_TICK + sync + regular < PIXEL_TICKS);
        // and the one that waited is over before the next trigger.
        assert!(sync + injected + sync + regular < TRIGGER_TICK + PIXEL_TICKS);
        // Sampling (15 cycles) ends inside the element.
        assert!(SAMPLE_TICK + sync + 15 * 4 <= PIXEL_TICKS);
        assert_eq!(
            t.icg_rise + SAMPLE_TICK,
            LEAD as u32 * PIXEL_TICKS + TRIGGER_TICK
        );
    }

    #[test]
    fn rates_and_limits() {
        // Reference: closed form, 500 000 elements per second; tls2.yaml frame_rate_hz 125.
        assert_eq!(Timing::choose(200, 125_000), Some((DEFAULT_BUFFER, 1)));
        assert_eq!(Timing::new(4000, 1, 200).unwrap().period, TIMER_HZ / 125);
        for e in (20..12_000).step_by(4) {
            for rate in [1_000u32, 10_000, 60_000, 100_000, 125_000, 200_000] {
                let (b, m) = Timing::choose(e, rate).unwrap();
                let n = u32::from(b) * u32::from(m);
                assert!(500_000_000 / n <= rate);
                assert!(Timing::new(b, m, e).is_ok());
            }
        }
        use TimingError::*;
        assert_eq!(Timing::new(3702, 1, 20), Err(Buffer));
        assert_eq!(Timing::new(4321, 1, 20), Err(Buffer));
        assert_eq!(Timing::new(4000, 0, 20), Err(Buffer));
        assert_eq!(Timing::new(4000, 1, 16), Err(Exposure));
        assert_eq!(Timing::new(4000, 1, 22), Err(Exposure));
        assert_eq!(Timing::new(4000, 1, 596), Err(Exposure));
    }
}
