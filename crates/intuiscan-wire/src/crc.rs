//! CRC-32/ISO-HDLC, the frame check sequence of IEEE 802.3 (reflected polynomial 0xEDB88320).

const TABLE: [u32; 256] = {
    let mut t = [0u32; 256];
    let mut i = 0;
    while i < 256 {
        let mut c = i as u32;
        let mut k = 0;
        while k < 8 {
            c = if c & 1 != 0 {
                c >> 1 ^ 0xEDB8_8320
            } else {
                c >> 1
            };
            k += 1;
        }
        t[i] = c;
        i += 1;
    }
    t
};

pub fn crc32(data: &[u8]) -> u32 {
    !data.iter().fold(!0u32, |c, b| {
        c >> 8 ^ TABLE[((c ^ u32::from(*b)) & 0xFF) as usize]
    })
}

#[cfg(test)]
mod tests {
    #[test]
    fn check_value() {
        // Reference: CRC RevEng catalogue, CRC-32/ISO-HDLC: check("123456789") = 0xCBF43926.
        assert_eq!(super::crc32(b"123456789"), 0xCBF4_3926);
    }
}
