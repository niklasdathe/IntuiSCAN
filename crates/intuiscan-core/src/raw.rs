//! Raw capture format v1 (`docs/formats/raw-v1.md`): data model, parsing and encoding.
//!
//! The core never touches the file system: the caller hands in the bytes of
//! `meta.json`, `frames.u16` and `aux.csv`, and gets bytes back when writing.

use serde::{Deserialize, Serialize};

/// Format identifier written to `meta.json`.
pub const RAW_FORMAT: &str = "intuiscan-raw-v1";

/// TCD1304DG element counts (Toshiba TCD1304DG datasheet: 3694 output elements =
/// 32 leading dummy/shielded + 3648 active + 14 trailing dummy).
pub const TCD1304_ELEMENTS: usize = 3694;
pub const TCD1304_ACTIVE_FIRST: usize = 32;
pub const TCD1304_ACTIVE: usize = 3648;

/// `meta.json` of a raw-v1 capture.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Meta {
    pub format: String,
    pub sensor: String,
    pub pixels: usize,
    pub active_first: usize,
    pub active_count: usize,
    pub pitch_um: f64,
    pub adc_bits: u32,
    pub polarity: String,
    pub dark_ref_pixels: [usize; 2],
    pub frame_rate_hz: f64,
    pub params_version: String,
    pub source: Source,
    pub kind: String,
    /// Z scale factor (µm per count); absent → Z = 0.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub z_um_per_count: Option<f64>,
    /// Spindle encoder counts per revolution; absent → θ unavailable.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub theta_counts_per_rev: Option<f64>,
    /// Optional relative paths to the dark / flat captures of this measurement.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dark_capture: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub flat_capture: Option<String>,
    /// Optional id of the certified artifact in a calibration capture.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub artifact_id: Option<String>,
    pub notes: String,
}

/// Where frames come from (raw-v1 `source`). A result made from several captures is
/// simulated as soon as one of them was, so that a simulated part of the chain is never
/// presented as measured (issue #84).
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "lowercase")]
pub enum Source {
    Sim,
    Sensor,
}

impl Source {
    pub fn as_str(self) -> &'static str {
        match self {
            Source::Sim => "sim",
            Source::Sensor => "sensor",
        }
    }

    pub fn parse(s: &str) -> Result<Self, String> {
        match s {
            "sim" => Ok(Source::Sim),
            "sensor" => Ok(Source::Sensor),
            _ => Err(format!("source {s:?}, expected \"sim\" or \"sensor\"")),
        }
    }

    /// Origin of a result that also uses data from `other`.
    #[must_use]
    pub fn with(self, other: Source) -> Self {
        if self == Source::Sim {
            self
        } else {
            other
        }
    }
}

impl Meta {
    /// A TCD1304 default meta block.
    pub fn tcd1304(source: Source) -> Self {
        Meta {
            format: RAW_FORMAT.into(),
            sensor: "TCD1304DG".into(),
            pixels: TCD1304_ELEMENTS,
            active_first: TCD1304_ACTIVE_FIRST,
            active_count: TCD1304_ACTIVE,
            pitch_um: 8.0,
            adc_bits: 12,
            polarity: "inverted".into(),
            dark_ref_pixels: [16, 28],
            frame_rate_hz: 0.0,
            params_version: String::new(),
            source,
            kind: "measure".into(),
            z_um_per_count: None,
            theta_counts_per_rev: None,
            dark_capture: None,
            flat_capture: None,
            artifact_id: None,
            notes: String::new(),
        }
    }

    pub fn parse(json: &str) -> Result<Self, String> {
        let m: Meta = serde_json::from_str(json).map_err(|e| format!("meta.json: {e}"))?;
        m.validate()?;
        Ok(m)
    }

    pub fn validate(&self) -> Result<(), String> {
        if self.format != RAW_FORMAT {
            return Err(format!(
                "meta.json: format {:?}, expected {RAW_FORMAT:?}",
                self.format
            ));
        }
        if self.active_first + self.active_count > self.pixels {
            return Err("meta.json: active range exceeds pixels".into());
        }
        if self.dark_ref_pixels[0] > self.dark_ref_pixels[1]
            || self.dark_ref_pixels[1] > self.pixels
        {
            return Err("meta.json: bad dark_ref_pixels".into());
        }
        if self.polarity != "inverted" && self.polarity != "normal" {
            return Err(format!("meta.json: polarity {:?}", self.polarity));
        }
        Ok(())
    }

    pub fn inverted(&self) -> bool {
        self.polarity == "inverted"
    }

    pub fn adc_max(&self) -> u16 {
        if self.adc_bits >= 16 {
            u16::MAX
        } else {
            ((1u32 << self.adc_bits) - 1) as u16
        }
    }

    pub fn to_json(&self) -> String {
        serde_json::to_string_pretty(self).expect("meta serialises")
    }
}

/// One row of `aux.csv`.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct AuxRow {
    pub frame: u64,
    pub t_us: f64,
    pub z_counts: i64,
    pub theta_counts: i64,
    pub exposure_us: f64,
    pub led_ma: f64,
    pub temp_head_c: f64,
    pub temp_lens_c: f64,
    pub flags: u32,
}

/// aux flag bits (raw-v1).
pub mod aux_flags {
    pub const SATURATED: u32 = 1 << 0;
    pub const LED_NOT_SETTLED: u32 = 1 << 1;
    /// The spindle angle is not referenced to the index: θ is unusable, Z is good.
    pub const ENCODER_INDEX_MISSING: u32 = 1 << 2;
    /// No θ/Z row arrived for this frame: `z_counts` and `theta_counts` are placeholders.
    pub const AUX_MISSING: u32 = 1 << 3;
    /// The 5 V supply at the electronics box was low during this frame.
    pub const SUPPLY_LOW: u32 = 1 << 4;
    /// Z counts were found to be lost or added: from at most one motor turn before this frame, Z
    /// is off against the frames before.
    pub const Z_SLIP: u32 = 1 << 5;
    /// No Z index within the last motor turn: nothing shows that the Z encoder works.
    pub const Z_UNCONFIRMED: u32 = 1 << 6;
    /// Spindle counts were found to be lost or added: θ is off for up to a turn before this frame.
    pub const THETA_SLIP: u32 = 1 << 7;
}

pub const AUX_HEADER: &str =
    "frame,t_us,z_counts,theta_counts,exposure_us,led_mA,temp_head_C,temp_lens_C,flags";

/// Parse `aux.csv`: the header is [`AUX_HEADER`], and every row has a number in every
/// column (`nan` only for a temperature that was not read).
pub fn parse_aux(text: &str) -> Result<Vec<AuxRow>, String> {
    let mut lines = text.lines();
    let header = lines.next().unwrap_or_default();
    if header != AUX_HEADER {
        return Err(format!(
            "aux.csv: header {header:?}, expected {AUX_HEADER:?}"
        ));
    }
    lines
        .enumerate()
        .map(|(ln, line)| {
            let bad = |what: &str| format!("aux.csv line {}: {what}: {line:?}", ln + 2);
            let f: Vec<&str> = line.split(',').collect();
            let &[frame, t_us, z, theta, exposure, led, head, lens, flags] = f.as_slice() else {
                return Err(bad("not 9 columns"));
            };
            fn int<T: core::str::FromStr>(s: &str) -> Option<T> {
                s.parse().ok()
            }
            let num = |s: &str| s.parse::<f64>().ok().filter(|v| v.is_finite());
            let temp = |s: &str| s.parse::<f64>().ok();
            Ok(AuxRow {
                frame: int(frame).ok_or(bad("frame"))?,
                t_us: num(t_us).ok_or(bad("t_us"))?,
                z_counts: int(z).ok_or(bad("z_counts"))?,
                theta_counts: int(theta).ok_or(bad("theta_counts"))?,
                exposure_us: num(exposure).ok_or(bad("exposure_us"))?,
                led_ma: num(led).ok_or(bad("led_mA"))?,
                temp_head_c: temp(head).ok_or(bad("temp_head_C"))?,
                temp_lens_c: temp(lens).ok_or(bad("temp_lens_C"))?,
                flags: int(flags).ok_or(bad("flags"))?,
            })
        })
        .collect()
}

/// Encode one aux row as CSV (no newline).
pub fn aux_row_csv(r: &AuxRow) -> String {
    format!(
        "{},{},{},{},{},{:.1},{:.3},{:.3},{}",
        r.frame,
        r.t_us,
        r.z_counts,
        r.theta_counts,
        r.exposure_us,
        r.led_ma,
        r.temp_head_c,
        r.temp_lens_c,
        r.flags
    )
}

/// Encode a whole aux table (header + rows).
pub fn encode_aux(rows: &[AuxRow]) -> String {
    let mut s = String::from(AUX_HEADER);
    s.push('\n');
    for r in rows {
        s.push_str(&aux_row_csv(r));
        s.push('\n');
    }
    s
}

/// Decode `frames.u16` (little-endian u16, row-major) into frames of `pixels` elements.
pub fn decode_frames(bytes: &[u8], pixels: usize) -> Result<Vec<Vec<u16>>, String> {
    let fb = pixels * 2;
    if pixels == 0 || !bytes.len().is_multiple_of(fb) {
        return Err(format!(
            "frames.u16: {} bytes is not a multiple of {} pixels × 2",
            bytes.len(),
            pixels
        ));
    }
    Ok(bytes
        .chunks_exact(fb)
        .map(|c| {
            c.as_chunks::<2>()
                .0
                .iter()
                .map(|b| u16::from_le_bytes(*b))
                .collect()
        })
        .collect())
}

/// Encode one frame as little-endian bytes.
pub fn encode_frame(frame: &[u16]) -> Vec<u8> {
    let mut v = Vec::with_capacity(frame.len() * 2);
    for p in frame {
        v.extend_from_slice(&p.to_le_bytes());
    }
    v
}

/// A complete capture in memory.
#[derive(Debug, Clone)]
pub struct Capture {
    pub meta: Meta,
    pub frames: Vec<Vec<u16>>,
    pub aux: Vec<AuxRow>,
}

impl Capture {
    /// Build from the three file contents: one aux row per frame. What the flags of the
    /// rows say is reported in the returned warnings.
    pub fn from_parts(
        meta_json: &str,
        frames: &[u8],
        aux_csv: &str,
    ) -> Result<(Self, Vec<String>), String> {
        let meta = Meta::parse(meta_json)?;
        let frames = decode_frames(frames, meta.pixels)?;
        let aux = parse_aux(aux_csv)?;
        if aux.len() != frames.len() {
            return Err(format!(
                "aux.csv has {} rows for {} frames",
                aux.len(),
                frames.len()
            ));
        }
        let mut warnings = Vec::new();
        let cap = Capture { meta, frames, aux };
        warnings.extend(cap.z_invalid());
        for (flag, what) in [
            (
                aux_flags::Z_UNCONFIRMED,
                "frames without a Z index within the last motor turn: Z not confirmed",
            ),
            (
                aux_flags::THETA_SLIP,
                "times spindle counts were lost or added: angles off for up to a turn",
            ),
        ] {
            let n = cap.flagged(flag);
            if n > 0 {
                warnings.push(format!("{n} {what}"));
            }
        }
        Ok((cap, warnings))
    }

    /// Frames with any of these [`aux_flags`].
    pub fn flagged(&self, flags: u32) -> usize {
        self.aux.iter().filter(|r| r.flags & flags != 0).count()
    }

    /// Why Z must not be trusted; `None` when no lost count was found.
    pub fn z_invalid(&self) -> Option<String> {
        let first = self.aux.iter().find(|r| r.flags & aux_flags::Z_SLIP != 0)?;
        Some(format!(
            "Z counts lost or added {}x, first seen at frame {}: repeat the scan",
            self.flagged(aux_flags::Z_SLIP),
            first.frame
        ))
    }

    /// Z in mm (0 without a scale factor), or NaN when the frame's aux row was lost.
    pub fn z_mm(&self, i: usize) -> f64 {
        if self.meta.z_um_per_count.is_some() && self.aux[i].flags & aux_flags::AUX_MISSING != 0 {
            return f64::NAN;
        }
        match self.meta.z_um_per_count {
            Some(k) => self.aux[i].z_counts as f64 * k * 1e-3,
            None => 0.0,
        }
    }

    /// Spindle angle in rad, or NaN when no encoder scale is known, the index was missing
    /// or the frame's aux row was lost.
    pub fn theta_rad(&self, i: usize) -> f64 {
        let bad = aux_flags::ENCODER_INDEX_MISSING | aux_flags::AUX_MISSING;
        if self.aux[i].flags & bad != 0 {
            return f64::NAN;
        }
        match self.meta.theta_counts_per_rev {
            Some(n) if n > 0.0 => {
                let c = self.aux[i].theta_counts as f64;
                (c.rem_euclid(n)) / n * core::f64::consts::TAU
            }
            _ => f64::NAN,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frames_without_position_do_not_get_one() {
        // Reference: docs/formats/raw-v1.md, aux.csv `flags` bits 2 and 3. A lost row must
        // not put its frame at Z = 0, θ = 0.
        let mut meta = Meta::tcd1304(Source::Sensor);
        meta.z_um_per_count = Some(1.0);
        meta.theta_counts_per_rev = Some(4.0);
        let frames = vec![0u8; 3 * TCD1304_ELEMENTS * 2];
        let aux = format!(
            "{AUX_HEADER}\n0,0,-5000,1,1,1,20,20,0\n1,1,-5000,1,1,1,20,20,4\n2,2,0,0,1,1,20,20,8\n"
        );
        let (c, w) = Capture::from_parts(&meta.to_json(), &frames, &aux).unwrap();
        assert!(w.is_empty(), "{w:?}");
        assert_eq!(
            (c.z_mm(0), c.theta_rad(0)),
            (-5.0, core::f64::consts::FRAC_PI_2)
        );
        assert!(c.z_mm(1) == -5.0 && c.theta_rad(1).is_nan());
        assert!(c.z_mm(2).is_nan() && c.theta_rad(2).is_nan());
    }

    #[test]
    fn damaged_captures_are_refused() {
        // Reference: docs/formats/raw-v1.md: every key and column is always there, one row
        // per frame, `source` is `sim` or `sensor`.
        let meta = Meta::tcd1304(Source::Sensor).to_json();
        let frames = vec![0u8; TCD1304_ELEMENTS * 2];
        let row = "0,8000,-5000,1,200,350.0,20.0,nan,0";
        let aux = format!("{AUX_HEADER}\n{row}\n");
        assert!(Capture::from_parts(&meta, &frames, &aux).is_ok());
        for bad in [
            String::new(),
            format!("{AUX_HEADER}\n"),
            format!("{AUX_HEADER}\n{row}\n{row}\n"),
            aux.replace(",flags", "").replace("nan,0", "nan"),
            aux.replace("nan,0", "nan"),
            aux.replace("nan,0", "nan,"),
            aux.replace("-5000", "-5000.5"),
        ] {
            assert!(Capture::from_parts(&meta, &frames, &bad).is_err(), "{bad}");
        }
        let v: serde_json::Value = serde_json::from_str(&meta).unwrap();
        for k in v.as_object().unwrap().keys() {
            let mut w = v.clone();
            w.as_object_mut().unwrap().remove(k);
            assert!(Meta::parse(&w.to_string()).is_err(), "without {k}");
        }
        for (k, x) in [("source", "camera"), ("theta_counts_per_turn", "2400")] {
            let mut w = v.clone();
            w[k] = x.into();
            assert!(Meta::parse(&w.to_string()).is_err(), "{k}: {x}");
        }
    }

    #[test]
    fn a_saved_capture_says_that_counts_were_lost() {
        // Reference: docs/formats/raw-v1.md, aux.csv `flags` bits 5 to 7.
        let meta = Meta::tcd1304(Source::Sensor).to_json();
        let frames = vec![0u8; 4 * TCD1304_ELEMENTS * 2];
        let read = |flags: [u32; 4]| {
            let rows: String = (0..4)
                .map(|k| format!("{},0,0,0,1,1,20,20,{}\n", 10 + k, flags[k]))
                .collect();
            Capture::from_parts(&meta, &frames, &format!("{AUX_HEADER}\n{rows}")).unwrap()
        };
        let (c, w) = read([64, 64, 32, 32 + 128]);
        assert_eq!(w.len(), 3, "{w:?}");
        assert_eq!(Some(&w[0]), c.z_invalid().as_ref());
        assert!(w[0].contains("2x, first seen at frame 12"), "{w:?}");
        assert!(w[1].starts_with("2 frames without a Z index"), "{w:?}");
        assert!(w[2].starts_with("1 times spindle"), "{w:?}");
        let (c, w) = read([0, 1, 2, 16]);
        assert!(c.z_invalid().is_none() && w.is_empty());
    }

    #[test]
    fn meta_example_from_format_doc_parses() {
        // Reference: docs/formats/raw-v1.md, meta.json example without its `//` comments.
        let doc = include_str!("../../../docs/formats/raw-v1.md");
        let j = doc.split("```json").nth(1).unwrap();
        let j: String = j
            .split("```")
            .next()
            .unwrap()
            .lines()
            .map(|l| l.split("//").next().unwrap())
            .collect();
        let m = Meta::parse(&j).unwrap();
        // Reference: Toshiba TCD1304DG datasheet — 3648 active elements, 8 µm pitch.
        assert_eq!(m.active_count, 3648);
        assert_eq!(m.pixels, 3694);
        assert_eq!(m.kind, "measure");
        assert!(m.inverted());
        assert_eq!(m.adc_max(), 4095);
        let back = Meta::parse(&m.to_json()).unwrap();
        assert_eq!(back, m);
    }

    #[test]
    fn frames_and_aux_round_trip() {
        // Reference: docs/formats/raw-v1.md — little-endian u16, row-major, no header;
        // aux.csv example row `0,0,0,0,200,350.0,22.10,22.05,0`.
        let f0: Vec<u16> = (0..3694).map(|i| (i * 7 % 4096) as u16).collect();
        let f1: Vec<u16> = (0..3694).map(|i| (4095 - i % 4096) as u16).collect();
        let mut bytes = encode_frame(&f0);
        bytes.extend(encode_frame(&f1));
        assert_eq!(bytes.len(), 2 * 3694 * 2);
        assert_eq!(&bytes[2..4], &7u16.to_le_bytes());
        let back = decode_frames(&bytes, 3694).unwrap();
        assert_eq!(back, vec![f0, f1]);

        let doc = format!("{AUX_HEADER}\n0,0,0,0,200,350.0,22.10,22.05,0\n");
        let rows = parse_aux(&doc).unwrap();
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0].exposure_us, 200.0);
        assert_eq!(rows[0].led_ma, 350.0);
        assert!((rows[0].temp_head_c - 22.10).abs() < 1e-12);
        let again = parse_aux(&encode_aux(&rows)).unwrap();
        assert_eq!(again, rows);
    }

    #[test]
    fn theta_wraps_modulo_counts_per_rev() {
        // Reference: raw-v1.md — theta_counts modulo theta_counts_per_rev; closed form
        // θ = 2π·(c mod N)/N, N = 2400 (params/tls1.yaml machine.spindle_encoder…).
        let mut m = Meta::tcd1304(Source::Sim);
        m.theta_counts_per_rev = Some(2400.0);
        let cap = Capture {
            meta: m,
            frames: vec![vec![0; 3694]],
            aux: vec![AuxRow {
                theta_counts: 3000,
                ..Default::default()
            }],
        };
        assert!((cap.theta_rad(0) - core::f64::consts::TAU * 600.0 / 2400.0).abs() < 1e-12);
    }
}
