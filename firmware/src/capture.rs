//! Sensor clocks, strobe, converter and counters. The timers do everything that has to be exact:
//!
//! | Timer | Job |
//! |---|---|
//! | TIM3 | φM, 2 MHz; its start starts TIM2 and TIM5 in the same clock |
//! | TIM5 | triggers the converter once per element, 500 kHz |
//! | TIM2 | one frame per turn: ICG (CH3), SH (CH4), LED (CH1), exposure midpoint (CH2, trigger output) |
//! | TIM1, TIM4 | count spindle and Z; copy the count on the index (CH3) and at the midpoint (CH4) |
//!
//! The converter runs without a break into two buffers of the same length as a frame (or a whole
//! fraction of it), so element 0 always lands at the same place. References: ST RM0368 rev. 4,
//! section numbers at each step; the numbers of the frame come from `intuiscan_wire::timing`.

use core::cell::UnsafeCell;
use core::sync::atomic::{compiler_fence, AtomicBool, AtomicU32, Ordering};
use cortex_m::peripheral::NVIC;
use hal::pac::{self, interrupt, Interrupt};
use hal::rcc::{Enable, Rcc, Reset};
use intuiscan_wire::count::Extended;
use intuiscan_wire::packet::frame_flags;
use intuiscan_wire::timing::{FM_TICKS, LEAD, MAX_BUFFER, PIXEL_TICKS, TRIGGER_TICK};
use intuiscan_wire::{FrameInfo, Timing, PIXELS};
use stm32f4xx_hal as hal;

/// The sensor board inverts ICG, SH and φM (solder bridge JP1 as delivered).
const INVERTING: bool = true;
/// φM rises this many ticks before ICG does: the datasheet asks for φM high at that edge.
const FM_LEAD: u32 = 5;
/// The first exposure empties the sensor and is not sent.
const WARM_UP: u32 = 1;
/// The 5 V monitor takes the LED monitor's turn once in this many frames.
const V5_EVERY: u32 = 16;

/// ADC1 inputs.
const IN_GAIN: u32 = 0;
const IN_UNITY: u32 = 1;
const IN_LED: u32 = 8;
const IN_V5: u32 = 9;

struct Buffers(UnsafeCell<[[u16; MAX_BUFFER as usize]; 2]>);
// SAFETY: written by DMA only; the main loop reads a finished buffer and checks afterwards that
// DMA had not come back to it (`Done::still_valid`).
unsafe impl Sync for Buffers {}
static BUFFERS: Buffers = Buffers(UnsafeCell::new([[0; MAX_BUFFER as usize]; 2]));

/// New CCR values for ICG and SH, read by DMA in a circle.
struct Edges(UnsafeCell<[[u32; 2]; 2]>);
// SAFETY: written only while the timers stand still.
unsafe impl Sync for Edges {}
static EDGES: Edges = Edges(UnsafeCell::new([[0; 2]; 2]));

/// Counts and monitors latched at one exposure.
#[derive(Clone, Copy)]
struct Latch {
    spindle: i32,
    z: i32,
    led: u16,
}

/// Belongs to the two sensor interrupts; the main loop touches it only while they are masked.
struct Shared {
    spindle: Extended,
    z: Extended,
    index: Option<i32>,
    z_index: Option<i32>,
    v5: u16,
    /// Monitor that the next midpoint converts.
    v5_next: bool,
    /// Exposures since the start, and the last two of them.
    exposures: u32,
    latch: [Latch; 2],
    /// Buffers per frame, buffers and frames done.
    buffers: u32,
    buffer: u32,
    frames: u32,
    led_on: bool,
    done: FrameInfo,
    done_buffer: usize,
}

struct Cell(UnsafeCell<Shared>);
// SAFETY: see `Shared`; both interrupts have the same priority.
unsafe impl Sync for Cell {}
const NO_LATCH: Latch = Latch {
    spindle: 0,
    z: 0,
    led: 0,
};
static SHARED: Cell = Cell(UnsafeCell::new(Shared {
    spindle: Extended::new(0),
    z: Extended::new(0),
    index: None,
    z_index: None,
    v5: 0,
    v5_next: true,
    exposures: 0,
    latch: [NO_LATCH; 2],
    buffers: 1,
    buffer: 0,
    frames: 0,
    led_on: false,
    done: FrameInfo {
        flags: 0,
        frame: 0,
        z: 0,
        spindle: 0,
        index: 0,
        z_index: 0,
        led: 0,
        v5: 0,
        temp: 0,
        dropped: 0,
    },
    done_buffer: 0,
}));
/// Frames handed to the main loop.
static FRAMES: AtomicU32 = AtomicU32::new(0);
/// Buffers filled since the start.
static FILLED: AtomicU32 = AtomicU32::new(0);
static FAILED: AtomicBool = AtomicBool::new(false);

pub struct Capture {
    tim2: pac::TIM2,
    tim3: pac::TIM3,
    tim5: pac::TIM5,
    adc: pac::ADC1,
    dma1: pac::DMA1,
    dma2: pac::DMA2,
    /// Value of FRAMES the main loop has dealt with.
    taken: u32,
}

/// A finished frame, still in the converter's buffer.
pub struct Done {
    pub info: FrameInfo,
    /// Frames that came and went before the main loop looked.
    pub missed: u32,
    buffer: usize,
    filled: u32,
}

impl Done {
    pub fn pixels(&self) -> &[u16] {
        // SAFETY: inside the array; see `Buffers` for who writes it.
        unsafe {
            let p = BUFFERS.0.get().cast::<u16>();
            core::slice::from_raw_parts(p.add(self.buffer * MAX_BUFFER as usize + LEAD), PIXELS)
        }
    }

    /// True while DMA still fills the other buffer.
    pub fn still_valid(&self) -> bool {
        compiler_fence(Ordering::SeqCst);
        FILLED.load(Ordering::Acquire) == self.filled
    }
}

/// Encoder counter: CH1 and CH2 count, CH3 copies the count at the index pulse, CH4 at the
/// exposure midpoint. The same registers in TIM1 and TIM4 (sections 12.3.16, 12.4, 13.3.12, 13.4).
macro_rules! encoder {
    ($tim:expr) => {{
        let t = &$tim;
        // SAFETY (all bits() below): values from the register descriptions cited above.
        unsafe {
            t.arr().write(|w| w.bits(0xFFFF));
            // CC1S = CC2S = 01: own inputs. Filter 3: eight equal samples, 95 ns.
            t.ccmr1_input().write(|w| w.bits(0x3131));
            // CC3S = 01, own input with the same filter; CC4S = 11, the internal trigger.
            t.ccmr2_input().write(|w| w.bits(0x0331));
            // TS = 001: ITR1, which is TIM2's trigger output (tables 50 and 54). TS may only
            // change while SMS is 0, so SMS = 011 (count on both inputs) comes second.
            t.smcr().write(|w| w.bits(0x10));
            t.smcr().write(|w| w.bits(0x13));
            // CC3E, CC4E: capture on rising edges.
            t.ccer().write(|w| w.bits(0x1100));
            t.cr1().write(|w| w.bits(1));
        }
    }};
}

impl Capture {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        tim1: pac::TIM1,
        tim2: pac::TIM2,
        tim3: pac::TIM3,
        tim4: pac::TIM4,
        tim5: pac::TIM5,
        adc: pac::ADC1,
        adc_common: pac::ADC_COMMON,
        dma1: pac::DMA1,
        dma2: pac::DMA2,
        rcc: &mut Rcc,
    ) -> Self {
        pac::TIM1::enable(rcc);
        pac::TIM2::enable(rcc);
        pac::TIM3::enable(rcc);
        pac::TIM4::enable(rcc);
        pac::TIM5::enable(rcc);
        pac::ADC1::enable(rcc);
        pac::ADC1::reset(rcc);
        pac::DMA1::enable(rcc);
        pac::DMA2::enable(rcc);
        encoder!(tim1);
        encoder!(tim4);
        // SAFETY (all bits() below): values from the register descriptions, section 13.4 for the
        // timers and 11.12 for the converter.
        unsafe {
            // Converter clock 84 MHz / 4 = 21 MHz.
            adc_common.ccr().write(|w| w.bits(1 << 16));

            // φM: PWM mode 1, high for the first half. Trigger output = counter enable.
            tim3.arr().write(|w| w.bits((FM_TICKS - 1) as _));
            tim3.ccr1().write(|w| w.bits((FM_TICKS / 2) as _));
            tim3.ccmr1_output().write(|w| w.bits(0x0060));
            tim3.ccer()
                .write(|w| w.bits(if INVERTING { 0b01 } else { 0b11 }));
            tim3.cr2().write(|w| w.bits(0b001 << 4));

            // One converter trigger per element: PWM mode 2, rising edge at CCR1. Started by TIM3
            // (TS = 001 is ITR1 = TIM3, SMS = 110 trigger mode).
            tim5.arr().write(|w| w.bits(PIXEL_TICKS - 1));
            tim5.ccr1().write(|w| w.bits(TRIGGER_TICK));
            tim5.ccmr1_output().write(|w| w.bits(0x0070));
            tim5.ccer().write(|w| w.bits(1));
            tim5.smcr().write(|w| w.bits(0x10));
            tim5.smcr().write(|w| w.bits(0x16));
        }
        let mut c = Capture {
            tim2,
            tim3,
            tim5,
            adc,
            dma1,
            dma2,
            taken: 0,
        };
        c.idle_levels();
        // TS = 010 is ITR2 = TIM3; trigger output = OC2REF, the exposure midpoint.
        // SAFETY: as above.
        unsafe {
            c.tim2.smcr().write(|w| w.bits(0x20));
            c.tim2.smcr().write(|w| w.bits(0x26));
            c.tim2.cr2().write(|w| w.bits(0b101 << 4));
        }
        c
    }

    /// LED off, ICG high and SH low at the sensor, whatever the counter says.
    fn idle_levels(&mut self) {
        // OCxM = 100: forced inactive. Outputs: CC1 inverted (pin high = LED off); ICG's active
        // state is its low pulse, SH's its high pulse, both once more inverted by the sensor board.
        let ccer = 1 << 0 | 1 << 1 | 1 << 8 | 1 << 12;
        let ccer = ccer | if INVERTING { 1 << 13 } else { 1 << 9 };
        // SAFETY: as in `new`.
        unsafe {
            self.tim2.ccmr1_output().write(|w| w.bits(0x4040));
            self.tim2.ccmr2_output().write(|w| w.bits(0x4040));
            self.tim2.ccer().write(|w| w.bits(ccer));
        }
    }

    pub fn stop(&mut self) {
        NVIC::mask(Interrupt::TIM2);
        NVIC::mask(Interrupt::DMA2_STREAM0);
        // SAFETY: as in `new`.
        unsafe {
            self.idle_levels();
            self.tim3.cr1().write(|w| w.bits(0));
            self.tim2.cr1().write(|w| w.bits(0));
            self.tim5.cr1().write(|w| w.bits(0));
            self.tim2.dier().write(|w| w.bits(0));
            self.adc.cr2().write(|w| w.bits(0));
            for s in [&self.dma1.st(1), &self.dma1.st(6), &self.dma2.st(0)] {
                s.cr().modify(|r, w| w.bits(r.bits() & !1));
                while s.cr().read().en().bit_is_set() {}
            }
        }
    }

    /// Set everything up for frames of `t`; the timers are stopped before and after.
    pub fn prepare(&mut self, t: &Timing, buffer: u16, buffers: u16, led: bool, unity: bool) {
        // SAFETY: the interrupts are masked (`stop` came before), so nobody else looks at SHARED
        // or EDGES. Register values as in `new`; DMA: section 9.5, request tables 28 and 29.
        unsafe {
            let s = &mut *SHARED.0.get();
            s.exposures = 0;
            s.buffers = u32::from(buffers);
            s.buffer = 0;
            s.frames = 0;
            s.led_on = led;
            s.v5_next = true;
            s.latch = [NO_LATCH; 2];
            FRAMES.store(0, Ordering::Relaxed);
            FILLED.store(0, Ordering::Relaxed);
            FAILED.store(false, Ordering::Relaxed);
            self.taken = 0;

            // TIM2, one turn per frame.
            let tim = &self.tim2;
            tim.cnt().write(|w| w.bits(0));
            tim.arr().write(|w| w.bits(t.period - 1));
            // A match that never comes: the LED stays off.
            let led_on = if led { t.led_on } else { u32::MAX };
            tim.ccr1().write(|w| w.bits(led_on));
            tim.ccr2().write(|w| w.bits(t.latch));
            tim.ccr3().write(|w| w.bits(t.icg_fall));
            tim.ccr4().write(|w| w.bits(t.sh_rise));
            // ICG and SH need two edges per frame: the outputs toggle at a match, and the match
            // makes DMA write the next edge into the compare register.
            let edges = &mut *EDGES.0.get();
            *edges = [[t.icg_rise, t.icg_fall], [t.sh_fall, t.sh_rise]];
            self.dma1.lifcr().write(|w| w.bits(0x0F40)); // stream 1
            self.dma1.hifcr().write(|w| w.bits(0x003D_0000)); // stream 6
            for (stream, ccr, list) in [
                (1, tim.ccr3().as_ptr() as u32, &edges[0]),
                (6, tim.ccr4().as_ptr() as u32, &edges[1]),
            ] {
                let st = self.dma1.st(stream);
                st.par().write(|w| w.bits(ccr));
                st.m0ar().write(|w| w.bits(list.as_ptr() as u32));
                st.ndtr().write(|w| w.bits(2));
                // Channel 3, very high priority, 32 bit, count memory up, circular, to peripheral.
                let cr = 3 << 25 | 3 << 16 | 2 << 13 | 2 << 11 | 1 << 10 | 1 << 8 | 1 << 6;
                st.cr().write(|w| w.bits(cr));
                st.cr().write(|w| w.bits(cr | 1));
            }
            tim.sr().write(|w| w.bits(0));
            // CC2 interrupt, CC3 and CC4 DMA requests.
            tim.dier().write(|w| w.bits(1 << 2 | 1 << 11 | 1 << 12));

            // Converter: element input with 15 cycles of sampling, monitors with 3.
            let adc = &self.adc;
            adc.sr().write(|w| w.bits(0));
            adc.cr1().write(|w| w.bits(0));
            adc.smpr2().write(|w| w.bits(0b001 | 0b001 << 3));
            adc.sqr1().write(|w| w.bits(0));
            let input = if unity { IN_UNITY } else { IN_GAIN };
            adc.sqr3().write(|w| w.bits(input));
            adc.jsqr().write(|w| w.bits(IN_V5 << 15));
            adc.cr2().write(|w| w.bits(1));
            cortex_m::asm::delay(84 * 3); // power-up at most 3 µs (F401 datasheet)

            // DMA2 stream 0, channel 0: 16 bit, circular between the two buffers.
            let st = self.dma2.st(0);
            self.dma2.lifcr().write(|w| w.bits(0x3D));
            let mem = BUFFERS.0.get().cast::<u16>();
            st.par().write(|w| w.bits(adc.dr().as_ptr() as u32));
            st.m0ar().write(|w| w.bits(mem as u32));
            st.m1ar()
                .write(|w| w.bits(mem.add(MAX_BUFFER as usize) as u32));
            st.ndtr().write(|w| w.bits(u32::from(buffer)));
            // Double buffer, very high priority, 16 bit, count memory up, circular, TC interrupt.
            let cr = 1 << 18 | 3 << 16 | 1 << 13 | 1 << 11 | 1 << 10 | 1 << 8 | 1 << 4;
            st.cr().write(|w| w.bits(cr));
            st.cr().write(|w| w.bits(cr | 1));
        }
    }

    /// Go. Call after `prepare`.
    pub fn start(&mut self) {
        // SAFETY: as in `prepare`; the interrupts are unmasked last.
        unsafe {
            // Where φM stands when the frame begins, so that it rises FM_LEAD before ICG. Its
            // rising edge at the sensor is the timer's falling one behind an inverting driver.
            let icg_rise = (*EDGES.0.get())[0][0];
            let rise = if INVERTING { FM_TICKS / 2 } else { 0 };
            let phase = (rise + FM_TICKS * 1000 - (icg_rise - FM_LEAD)) % FM_TICKS;
            self.tim3.cnt().write(|w| w.bits(phase as _));
            self.tim5.cnt().write(|w| w.bits(0));
            self.tim5.sr().write(|w| w.bits(0));
            // Modes last: PWM 2 on CH1 and CH2, toggle on CH3 and CH4. All are inactive now.
            self.tim2.ccmr1_output().write(|w| w.bits(0x7070));
            self.tim2.ccmr2_output().write(|w| w.bits(0x3030));
            // ADON, DMA without end, elements on TIM5 CH1 (1010), monitor on TIM2 TRGO (0011).
            self.adc.cr2().write(|w| {
                w.bits(1 | 1 << 8 | 1 << 9 | 0b0011 << 16 | 1 << 20 | 0b1010 << 24 | 1 << 28)
            });
            // Forget latches and index pulses of the pause, but keep counting.
            (*SHARED.0.get()).catch_up();
            NVIC::unpend(Interrupt::TIM2);
            NVIC::unpend(Interrupt::DMA2_STREAM0);
            NVIC::unmask(Interrupt::TIM2);
            NVIC::unmask(Interrupt::DMA2_STREAM0);
            self.tim3.cr1().write(|w| w.bits(1));
        }
    }

    /// While no capture runs: keep up with the counters, at least every few milliseconds.
    pub fn follow(&mut self) {
        // SAFETY: the interrupts are masked while no capture runs.
        unsafe { (*SHARED.0.get()).catch_up() }
    }

    pub fn failed(&self) -> bool {
        FAILED.load(Ordering::Relaxed)
    }

    /// The newest finished frame that was not taken yet.
    pub fn take(&mut self) -> Option<Done> {
        // The interrupts can finish another frame while the description is copied: look again.
        loop {
            let n = FRAMES.load(Ordering::Acquire);
            if n == self.taken {
                return None;
            }
            let filled = FILLED.load(Ordering::Acquire);
            // SAFETY: a copy that an interrupt changed meanwhile is thrown away below.
            let (info, buffer) = unsafe {
                let s = SHARED.0.get();
                (
                    (&raw const (*s).done).read_volatile(),
                    (&raw const (*s).done_buffer).read_volatile(),
                )
            };
            compiler_fence(Ordering::SeqCst);
            if FRAMES.load(Ordering::Acquire) == n && FILLED.load(Ordering::Acquire) == filled {
                let missed = n - self.taken - 1;
                self.taken = n;
                return Some(Done {
                    info,
                    missed,
                    buffer,
                    filled,
                });
            }
        }
    }
}

impl Shared {
    /// Follow both counters and pick up index pulses.
    fn catch_up(&mut self) {
        // SAFETY: only this code reads these registers after `Capture::new`. SR bits are cleared by
        // writing 0, reading CCR3 clears CC3IF (section 13.4.5).
        let (t1, t4) = unsafe { (&*pac::TIM1::ptr(), &*pac::TIM4::ptr()) };
        if t1.sr().read().bits() & 1 << 3 != 0 {
            let copy = t1.ccr3().read().bits() as u16;
            self.spindle.update(t1.cnt().read().bits() as u16);
            self.index = Some(self.spindle.at(copy));
        } else {
            self.spindle.update(t1.cnt().read().bits() as u16);
        }
        if t4.sr().read().bits() & 1 << 3 != 0 {
            let copy = t4.ccr3().read().bits() as u16;
            self.z.update(t4.cnt().read().bits() as u16);
            self.z_index = Some(self.z.at(copy));
        } else {
            self.z.update(t4.cnt().read().bits() as u16);
        }
    }
}

/// Exposure midpoint. The hardware has already copied both counters; this only stores the copies,
/// so its delay does not matter as long as it runs before the next midpoint.
#[interrupt]
fn TIM2() {
    // SAFETY: see `Shared`. The registers are only read or cleared here.
    let (s, tim, adc, t1, t4) = unsafe {
        (
            &mut *SHARED.0.get(),
            &*pac::TIM2::ptr(),
            &*pac::ADC1::ptr(),
            &*pac::TIM1::ptr(),
            &*pac::TIM4::ptr(),
        )
    };
    // SAFETY: writing 0 clears a flag, 1 leaves it (section 13.4.5).
    tim.sr().write(|w| unsafe { w.bits(!(1 << 2)) });
    s.catch_up();
    let spindle = s.spindle.at(t1.ccr4().read().bits() as u16);
    let z = s.z.at(t4.ccr4().read().bits() as u16);

    // The monitor conversion ends about 1 µs after the midpoint.
    let mut patience = 100;
    while adc.sr().read().bits() & 1 << 2 == 0 && patience > 0 {
        patience -= 1;
    }
    let code = adc.jdr1().read().bits() as u16;
    adc.sr().write(|w| unsafe { w.bits(!(1 << 2)) });
    let before = s.latch[(s.exposures as usize + 1) & 1].led;
    let led = if s.v5_next {
        s.v5 = code;
        before
    } else {
        code
    };
    s.latch[s.exposures as usize & 1] = Latch { spindle, z, led };
    s.exposures += 1;
    s.v5_next = s.exposures.is_multiple_of(V5_EVERY);
    let next = if s.v5_next { IN_V5 } else { IN_LED };
    adc.jsqr().write(|w| unsafe { w.bits(next << 15) });
}

/// A buffer is full. The first one of a frame holds the elements of the exposure before.
#[interrupt]
fn DMA2_STREAM0() {
    // SAFETY: as in TIM2.
    let (s, dma, adc) = unsafe { (&mut *SHARED.0.get(), &*pac::DMA2::ptr(), &*pac::ADC1::ptr()) };
    let flags = dma.lisr().read().bits();
    dma.lifcr().write(|w| unsafe { w.bits(0x3D) });
    s.catch_up();
    FILLED.fetch_add(1, Ordering::AcqRel);
    let first = s.buffer == 0;
    s.buffer = (s.buffer + 1) % s.buffers;
    if !first {
        return;
    }
    // A frame of one buffer ends after its midpoint, a longer one's first buffer before.
    let exposures = s.frames + u32::from(s.buffers == 1);
    let overrun = adc.sr().read().bits() & 1 << 5 != 0;
    if s.exposures != exposures || overrun || flags & 0b1100 != 0 {
        FAILED.store(true, Ordering::Relaxed);
        return;
    }
    s.frames += 1;
    // Frame n reads the charge of exposure n - 1.
    if s.frames < WARM_UP + 2 {
        return;
    }
    let exposure = s.frames - 2;
    let l = s.latch[exposure as usize & 1];
    let flag = |on: bool, f: u8| if on { f } else { 0 };
    s.done = FrameInfo {
        flags: flag(s.index.is_some(), frame_flags::INDEX)
            | flag(s.z_index.is_some(), frame_flags::Z_INDEX)
            | flag(s.led_on, frame_flags::LED),
        frame: exposure - WARM_UP,
        z: l.z,
        spindle: l.spindle,
        index: s.index.unwrap_or(0),
        z_index: s.z_index.unwrap_or(0),
        led: l.led,
        v5: s.v5,
        temp: 0,
        dropped: 0,
    };
    // CT says which buffer DMA fills now.
    let now = dma.st(0).cr().read().bits() >> 19 & 1;
    s.done_buffer = 1 - now as usize;
    FRAMES.fetch_add(1, Ordering::AcqRel);
}
