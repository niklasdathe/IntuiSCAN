//! raw-v1 capture directories (`docs/formats/raw-v1.md`): read and write.
//!
//! Only `meta.json`, `frames.u16` and `aux.csv` are ever opened. `truth.json`
//! (simulation ground truth) is never read; `crates/intuiscan-cli/tests/e2e.rs` (test `truth_json_is_never_read`) checks
//! this by making the file unreadable garbage.

use crate::AcqError;
use intuiscan_core::raw::{encode_aux, encode_frame, Capture};
use std::fs;
use std::path::Path;

pub const META_FILE: &str = "meta.json";
pub const FRAMES_FILE: &str = "frames.u16";
pub const AUX_FILE: &str = "aux.csv";

/// Read a capture directory. Returns the capture and non-fatal warnings.
pub fn read_capture(dir: &Path) -> Result<(Capture, Vec<String>), AcqError> {
    let rd = |name: &str| -> Result<Vec<u8>, AcqError> {
        fs::read(dir.join(name))
            .map_err(|e| AcqError::Format(format!("{}: {e}", dir.join(name).display())))
    };
    let meta = String::from_utf8(rd(META_FILE)?)
        .map_err(|e| AcqError::Format(format!("meta.json: {e}")))?;
    let frames = rd(FRAMES_FILE)?;
    let aux = match fs::read_to_string(dir.join(AUX_FILE)) {
        Ok(t) => Some(t),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => None,
        Err(e) => return Err(e.into()),
    };
    Capture::from_parts(&meta, &frames, aux.as_deref()).map_err(AcqError::Format)
}

/// Write a capture directory (creates it). Never writes `truth.json`.
pub fn write_capture(dir: &Path, cap: &Capture) -> Result<(), AcqError> {
    fs::create_dir_all(dir)?;
    fs::write(dir.join(META_FILE), cap.meta.to_json())?;
    let mut bytes = Vec::with_capacity(cap.frames.len() * cap.meta.pixels * 2);
    for f in &cap.frames {
        bytes.extend_from_slice(&encode_frame(f));
    }
    fs::write(dir.join(FRAMES_FILE), bytes)?;
    fs::write(dir.join(AUX_FILE), encode_aux(&cap.aux))?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use intuiscan_core::raw::{AuxRow, Meta};

    #[test]
    fn write_read_round_trip() {
        // Reference: docs/formats/raw-v1.md (LE u16 row-major, aux.csv header).
        let mut meta = Meta::tcd1304("sim");
        meta.pixels = 6;
        meta.active_first = 1;
        meta.active_count = 4;
        meta.dark_ref_pixels = [0, 1];
        let frames = vec![vec![1u16, 2, 3, 4, 5, 65535], vec![9, 8, 7, 6, 5, 4]];
        let aux = vec![
            AuxRow {
                frame: 0,
                t_us: 10.0,
                theta_counts: 5,
                temp_head_c: 21.5,
                temp_lens_c: 22.0,
                ..Default::default()
            },
            AuxRow {
                frame: 1,
                t_us: 20.0,
                theta_counts: 6,
                temp_head_c: 21.5,
                temp_lens_c: 22.0,
                ..Default::default()
            },
        ];
        let cap = Capture { meta, frames, aux };
        let d = std::env::temp_dir().join(format!("intuiscan_rt_{}", std::process::id()));
        write_capture(&d, &cap).unwrap();
        assert!(!d.join("truth.json").exists());
        let (back, w) = read_capture(&d).unwrap();
        assert!(w.is_empty(), "{w:?}");
        assert_eq!(back.frames, cap.frames);
        assert_eq!(back.aux[1].theta_counts, 6);
        let _ = fs::remove_dir_all(&d);
    }
}
