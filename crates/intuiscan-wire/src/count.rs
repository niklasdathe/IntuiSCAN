//! Position from a free-running 16-bit counter and from hardware copies of it.

/// Extends a 16-bit up/down counter to 32 bits. It must be updated before the counter has
/// moved by 32 768 since the last update.
#[derive(Debug, Clone, Copy, Default)]
pub struct Extended {
    total: i32,
    last: u16,
}

impl Extended {
    /// Start at zero with the counter at `now`.
    pub const fn new(now: u16) -> Self {
        Extended {
            total: 0,
            last: now,
        }
    }

    /// Take the counter's present value.
    pub fn update(&mut self, now: u16) -> i32 {
        self.total = self.at(now);
        self.last = now;
        self.total
    }

    /// The 32-bit value that belongs to a copy of the counter taken less than 32 768 counts
    /// before or after the last update.
    pub fn at(&self, copy: u16) -> i32 {
        self.total
            .wrapping_add(i32::from(copy.wrapping_sub(self.last) as i16))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn follows_the_true_position_through_wraps_and_reversals() {
        // Reference: closed form. The counter is the position modulo 2^16, so the extended
        // value must equal the position as long as steps stay below 2^15.
        let start = -70_000i32;
        let mut e = Extended::new(start as u16);
        let mut pos = start;
        for step in [
            30_000, 32_767, 1, -32_768, -20_000, -32_768, 5, 32_767, 32_767,
        ] {
            let index = pos + step / 3;
            pos += step;
            assert_eq!(e.update(pos as u16), pos - start);
            if (pos - index).abs() < 32_768 {
                assert_eq!(e.at(index as u16), index - start);
            }
        }
    }
}
