//! TMP117 thermometer at address 0x48 (TI SNOSD82D). It converts by itself once per second after
//! power-up; reading register 0 gives the result in 1/128 °C.
//!
//! The I²C bus is made by software: a missing board or a shorted wire then costs one failed
//! read, while the I2C peripheral waits for flags that never come. Timing: I²C standard mode,
//! at most 100 kHz (NXP UM10204).

use stm32f4xx_hal::gpio::{OpenDrain, Output, Pin};

type Line<const P: char, const N: u8> = Pin<P, N, Output<OpenDrain>>;

pub struct Tmp117 {
    scl: Line<'B', 10>,
    sda: Line<'B', 3>,
}

const ADDRESS: u8 = 0x48;
/// Half a clock period, 5 µs at 84 MHz.
const HALF: u32 = 420;

fn wait() {
    cortex_m::asm::delay(HALF);
}

impl Tmp117 {
    pub fn new(mut scl: Line<'B', 10>, mut sda: Line<'B', 3>) -> Self {
        sda.set_high();
        scl.set_high();
        Tmp117 { scl, sda }
    }

    /// The last result, None when nothing answers. Takes about 0.6 ms.
    pub fn read(&mut self) -> Option<i16> {
        // A slave that was cut off in the middle of a byte lets go within nine clocks.
        for _ in 0..9 {
            if self.sda.is_high() {
                break;
            }
            self.clock();
        }
        let r = self.transfer();
        self.stop();
        r
    }

    fn transfer(&mut self) -> Option<i16> {
        self.start()?;
        self.write(ADDRESS << 1)?;
        self.write(0)?; // register 0, temperature
        self.start()?;
        self.write(ADDRESS << 1 | 1)?;
        let hi = self.byte(true);
        let lo = self.byte(false);
        Some(i16::from_be_bytes([hi, lo]))
    }

    /// START or repeated START.
    fn start(&mut self) -> Option<()> {
        self.sda.set_high();
        wait();
        self.scl.set_high();
        wait();
        if self.sda.is_low() || self.scl.is_low() {
            return None;
        }
        self.sda.set_low();
        wait();
        self.scl.set_low();
        Some(())
    }

    fn stop(&mut self) {
        self.scl.set_low();
        self.sda.set_low();
        wait();
        self.scl.set_high();
        wait();
        self.sda.set_high();
        wait();
    }

    /// One clock pulse; the level of SDA while SCL is high.
    fn clock(&mut self) -> bool {
        wait();
        self.scl.set_high();
        wait();
        let v = self.sda.is_high();
        self.scl.set_low();
        v
    }

    fn write(&mut self, v: u8) -> Option<()> {
        for k in (0..8).rev() {
            self.sda.set_state((v >> k & 1 != 0).into());
            self.clock();
        }
        self.sda.set_high();
        (!self.clock()).then_some(())
    }

    fn byte(&mut self, ack: bool) -> u8 {
        self.sda.set_high();
        let v = (0..8).fold(0, |v, _| v << 1 | u8::from(self.clock()));
        self.sda.set_state((!ack).into());
        self.clock();
        self.sda.set_high();
        v
    }
}
