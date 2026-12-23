//! Firmware of the scanner's controller, a Black Pill (STM32F401CC) on the carrier board
//! (`docs/electronics/carrier-board.md`). It reads the line sensor, flashes the LED, latches
//! spindle and Z at the middle of every flash and sends all of it as one USB stream
//! (`docs/formats/scan-stream-v1.md`). How it works: `docs/electronics/firmware.md`.
//!
//! **Not run on hardware yet.** It runs in CI on a simulated controller (`sim/firmware/`).
//!
//! Who does what: the timers make every pulse and latch without the processor; two short
//! interrupts collect the results (`capture`); the USB interrupt sends finished packets
//! (`usb`); the main loop packs frames, obeys commands and reads the thermometer.
#![no_std]
#![no_main]

mod capture;
mod temp;
mod usb;

use core::cell::UnsafeCell;
use core::mem::MaybeUninit;
use core::sync::atomic::{AtomicU32, Ordering};
use cortex_m::peripheral::scb::SystemHandler;
use cortex_m::peripheral::syst::SystClkSource;
use cortex_m_rt::{entry, exception};
use hal::pac::{self, Interrupt};
use hal::prelude::*;
use hal::rcc::Config;
use intuiscan_wire::packet::{
    command_flags, encode_frame, encode_status, errors, frame_flags, test_pixel, Status, NO_TEMP,
};
use intuiscan_wire::{Command, FrameInfo, Op, Timing, PIXELS, VERSION};
use stm32f4xx_hal as hal;

const FIRMWARE: [u8; 3] = [0, 1, 0];

/// Milliseconds since reset; the interrupt also wakes the main loop.
static MILLIS: AtomicU32 = AtomicU32::new(0);

#[exception]
fn SysTick() {
    MILLIS.fetch_add(1, Ordering::Relaxed);
}

/// A fault restarts the controller. Reset releases the LED pin, and the board's resistor then
/// keeps the LED off.
#[panic_handler]
fn panic(_: &core::panic::PanicInfo) -> ! {
    cortex_m::peripheral::SCB::sys_reset()
}

/// Survives a reset, which is how `Op::Bootloader` hands over.
#[link_section = ".uninit.boot"]
static BOOT: BootFlag = BootFlag(UnsafeCell::new(MaybeUninit::uninit()));
struct BootFlag(UnsafeCell<MaybeUninit<u32>>);
// SAFETY: only the main loop touches it.
unsafe impl Sync for BootFlag {}
const BOOT_MAGIC: u32 = 0x4446_5531;

/// Start ST's bootloader if the last run asked for it. Address of the system memory: AN2606,
/// STM32F401; it is mapped to 0 as after a start with BOOT0 high.
fn bootloader_if_asked() {
    let p = BOOT.0.get().cast::<u32>();
    // SAFETY: aligned RAM word outside .bss and .data; volatile because its value comes from
    // before the reset. Nothing has been set up yet when the bootloader is entered.
    unsafe {
        let asked = p.read_volatile() == BOOT_MAGIC;
        p.write_volatile(0);
        if asked {
            (*pac::RCC::ptr())
                .apb2enr()
                .modify(|_, w| w.syscfgen().set_bit());
            (*pac::SYSCFG::ptr()).memrmp().write(|w| w.bits(1));
            cortex_m::asm::dsb();
            cortex_m::asm::bootload(0x1FFF_0000 as *const u32);
        }
    }
}

#[entry]
fn main() -> ! {
    bootloader_if_asked();
    let dp = pac::Peripherals::take().unwrap();
    let mut cp = cortex_m::Peripherals::take().unwrap();

    // 25 MHz crystal of the Black Pill; the timers run at the same 84 MHz.
    let mut rcc = dp.RCC.freeze(
        Config::hse(25.MHz())
            .sysclk(84.MHz())
            .pclk1(42.MHz())
            .pclk2(84.MHz())
            .require_pll48clk(),
    );
    let a = dp.GPIOA.split(&mut rcc);
    let b = dp.GPIOB.split(&mut rcc);

    let mut capture = capture::Capture::new(
        dp.TIM1,
        dp.TIM2,
        dp.TIM3,
        dp.TIM4,
        dp.TIM5,
        dp.ADC1,
        dp.ADC_COMMON,
        dp.DMA1,
        dp.DMA2,
        &mut rcc,
    );
    // The timer already holds the idle levels when the pins are handed to it.
    a.pa0.into_analog();
    a.pa1.into_analog();
    b.pb0.into_analog();
    b.pb1.into_analog();
    a.pa2.into_alternate::<1>(); // ICG
    a.pa3.into_alternate::<1>(); // SH
    a.pa6.into_alternate::<2>(); // φM
                                 // LED_OFF starts as a debug pin. Through "input", so that the mode is written whatever it was;
                                 // the board's resistor holds the LED off meanwhile.
    a.pa15.into_floating_input().into_alternate::<1>();
    // The pull-ups matter only on a bare module, where nothing drives these pins.
    a.pa8
        .into_alternate::<1>()
        .set_internal_resistor(hal::gpio::Pull::Up);
    a.pa9
        .into_alternate::<1>()
        .set_internal_resistor(hal::gpio::Pull::Up);
    a.pa10
        .into_alternate::<1>()
        .set_internal_resistor(hal::gpio::Pull::Up);
    b.pb6
        .into_alternate::<2>()
        .set_internal_resistor(hal::gpio::Pull::Up);
    b.pb7
        .into_alternate::<2>()
        .set_internal_resistor(hal::gpio::Pull::Up);
    b.pb8
        .into_alternate::<2>()
        .set_internal_resistor(hal::gpio::Pull::Up);
    let mut thermometer = temp::Tmp117::new(
        b.pb10.into_open_drain_output().internal_pull_up(true),
        b.pb3.into_open_drain_output().internal_pull_up(true),
    );
    let mut vbus = usb::VbusPin::new(b.pb12);

    // SAFETY: priorities are set before the interrupts are enabled. Sensor before USB; the two
    // sensor interrupts share one level, so they never interrupt each other.
    unsafe {
        cp.NVIC.set_priority(Interrupt::TIM2, 0x10);
        cp.NVIC.set_priority(Interrupt::DMA2_STREAM0, 0x10);
        cp.NVIC.set_priority(Interrupt::OTG_FS, 0x20);
        cp.SCB.set_priority(SystemHandler::SysTick, 0x30);
    }
    cp.SYST.set_clock_source(SystClkSource::Core);
    cp.SYST.set_reload(84_000 - 1);
    cp.SYST.clear_current();
    cp.SYST.enable_interrupt();
    cp.SYST.enable_counter();

    // The board can have 5 V from the lathe and no computer: stay off the bus until there is one.
    while !vbus.present() {
        cortex_m::asm::wfi();
    }
    usb::start(hal::otg_fs::USB::new(
        (dp.OTG_FS_GLOBAL, dp.OTG_FS_DEVICE, dp.OTG_FS_PWRCLK),
        (a.pa11, a.pa12),
        &rcc.clocks,
    ));

    // Independent watchdog, about 1 s: a stuck program must not leave the LED on.
    dp.IWDG.kr().write(|w| unsafe { w.bits(0x5555) });
    dp.IWDG.pr().write(|w| unsafe { w.bits(3) }); // 32 kHz / 32
    dp.IWDG.rlr().write(|w| unsafe { w.bits(1000) });
    dp.IWDG.kr().write(|w| unsafe { w.bits(0xCCCC) });

    let mut mode = Mode::Idle;
    let mut status = Status {
        version: VERSION,
        firmware: FIRMWARE,
        ..Default::default()
    };
    let mut left: Option<u32> = None; // frames still to send, None: no limit
    let mut dropped = 0u32;
    let mut temp = NO_TEMP;
    let mut temp_at = 0u32.wrapping_sub(1000); // read at once
    let mut vbus_lost = 0u32;

    loop {
        dp.IWDG.kr().write(|w| unsafe { w.bits(0xAAAA) });
        let now = MILLIS.load(Ordering::Relaxed);

        if usb::host_left() {
            capture.stop();
            usb::flush();
            mode = Mode::Idle;
        }
        // 100 ms without the computer's 5 V: start over and wait for it.
        if vbus.present() {
            vbus_lost = now;
        } else if now.wrapping_sub(vbus_lost) > 100 {
            cortex_m::peripheral::SCB::sys_reset();
        }

        if let Some(cmd) = usb::take_command() {
            capture.stop();
            usb::flush();
            dropped = 0;
            let (next, error) = match cmd {
                Some(c) => obey(&mut capture, &c),
                None => (Mode::Idle, errors::COMMAND),
            };
            let c = cmd.unwrap_or(Command::plain(Op::Stop));
            status.error = error;
            status.running = next != Mode::Idle;
            (status.buffer, status.buffers, status.exposure_us) =
                (c.buffer, c.buffers, c.exposure_us);
            left = (c.frames > 0).then_some(c.frames);
            send_status(&mut status, 0);
            // The answer goes out before the first frame.
            if next == Mode::Capture {
                capture.start();
            }
            mode = next;
        }

        if mode != Mode::Capture {
            capture.follow();
        }
        match mode {
            Mode::Idle => {}
            Mode::Capture => {
                if capture.failed() {
                    capture.stop();
                    mode = Mode::Idle;
                    status.error = errors::SYNC;
                    status.running = false;
                    // The queue may be full; the host must learn of the error, not of old frames.
                    usb::flush();
                    send_status(&mut status, dropped);
                } else if let Some(done) = capture.take() {
                    dropped += done.missed;
                    let sent = usb::with_slot(|out| {
                        let info = FrameInfo {
                            temp,
                            dropped: dropped.min(0xFFFF) as u16,
                            ..done.info
                        };
                        let n = encode_frame(out, &info, done.pixels());
                        // Too slow: the converter has begun to overwrite the buffer.
                        done.still_valid().then_some(n)
                    });
                    dropped += u32::from(!sent);
                    if left.is_some_and(|n| done.info.frame + 1 >= n) {
                        capture.stop();
                        mode = Mode::Idle;
                        status.running = false;
                    }
                }
            }
            Mode::LinkTest(frame) => {
                let sent = usb::with_slot(|out| {
                    let info = FrameInfo {
                        flags: frame_flags::TEST,
                        frame,
                        temp,
                        ..Default::default()
                    };
                    let px: [u16; PIXELS] = core::array::from_fn(|i| test_pixel(frame, i));
                    Some(encode_frame(out, &info, &px))
                });
                if sent {
                    mode = if left == Some(frame + 1) {
                        Mode::Idle
                    } else {
                        Mode::LinkTest(frame.wrapping_add(1))
                    };
                    continue;
                }
            }
        }

        // After the frame, so that the 0.5 ms this takes delay no packet.
        if now.wrapping_sub(temp_at) >= 1000 {
            temp_at = now;
            temp = thermometer.read().unwrap_or(NO_TEMP);
        }
        cortex_m::asm::wfi();
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Mode {
    Idle,
    Capture,
    /// Number of the next made-up frame.
    LinkTest(u32),
}

/// Prepare what the command asks for. Returns the new mode and an error code.
fn obey(capture: &mut capture::Capture, c: &Command) -> (Mode, u8) {
    match c.op {
        Op::Stop => (Mode::Idle, errors::NONE),
        Op::LinkTest => (Mode::LinkTest(0), errors::NONE),
        Op::Start => match Timing::new(c.buffer, c.buffers, c.exposure_us) {
            Ok(t) => {
                capture.prepare(
                    &t,
                    c.buffer,
                    c.buffers,
                    c.flags & command_flags::LED != 0,
                    c.flags & command_flags::UNITY != 0,
                );
                (Mode::Capture, errors::NONE)
            }
            Err(_) => (Mode::Idle, errors::TIMING),
        },
        Op::Bootloader => {
            // SAFETY: see `bootloader_if_asked`.
            unsafe { BOOT.0.get().cast::<u32>().write_volatile(BOOT_MAGIC) };
            cortex_m::asm::dsb();
            cortex_m::peripheral::SCB::sys_reset()
        }
    }
}

fn send_status(status: &mut Status, dropped: u32) {
    status.dropped = dropped;
    // The queue was just emptied, so there is a slot.
    usb::with_slot(|out| Some(encode_status(out, status)));
}
