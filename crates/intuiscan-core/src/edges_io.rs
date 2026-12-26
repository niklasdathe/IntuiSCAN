//! edges-v1 CSV (`docs/formats/edges-v1.md`).
//!
//! The first ten columns are the v1 columns in the documented order; three optional
//! diagnostic columns follow (`sigma_px, width_px, contrast`). Readers find columns by
//! header name, so older files without the extra columns are read as well.
//! Non-finite numbers are written as `nan`.
//!
//! Lines before the header that start with `#` are `# key=value` comments ([`EdgesInfo`]):
//! where the frames came from and the Z of the X datum. Readers that do not know them
//! must skip them.

/// Capture-wide facts carried with the edges (`# key=value` lines).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct EdgesInfo {
    /// raw-v1 `source` of the frames: `sim` or `sensor`; `None` when unknown.
    pub source: Option<String>,
    /// Z (mm) at which the X datum was measured on a re-zero (`replay --rezero`).
    pub datum_z_mm: Option<f64>,
    /// Change of the centerline between the reference readings before and after the scan
    /// (µm, `replay --ref --band --band-after`).
    pub datum_drift_um: Option<f64>,
    /// Why the centerline must not be trusted (a failed check of the reference readings).
    pub datum_invalid: Option<String>,
    /// Lowest and highest Z (mm) of the frames that had light, also those without an edge: tells
    /// where the part ended.
    pub z_range_mm: Option<(f64, f64)>,
    /// Why Z must not be trusted ([`crate::raw::Capture::z_invalid`]).
    pub z_invalid: Option<String>,
}

impl EdgesInfo {
    fn encode(&self) -> String {
        let mut s = String::new();
        if let Some(v) = &self.source {
            // One line per key: line breaks in a hand-written meta.json must not add rows.
            s.push_str(&format!("# source={}\n", v.replace(['\r', '\n'], " ")));
        }
        if let Some(z) = self.datum_z_mm {
            s.push_str(&format!("# datum_z_mm={z:.6}\n"));
        }
        if let Some(d) = self.datum_drift_um {
            s.push_str(&format!("# datum_drift_um={d:.3}\n"));
        }
        if let Some((a, b)) = self.z_range_mm {
            s.push_str(&format!("# z_range_mm={a:.6} {b:.6}\n"));
        }
        for (k, v) in [
            ("datum_invalid", &self.datum_invalid),
            ("z_invalid", &self.z_invalid),
        ] {
            if let Some(v) = v {
                s.push_str(&format!("# {k}={}\n", v.replace(['\r', '\n'], " ")));
            }
        }
        s
    }
}

/// Read the `# key=value` lines; unknown keys are ignored.
pub fn parse_info(text: &str) -> Result<EdgesInfo, String> {
    let mut info = EdgesInfo::default();
    for l in text.lines().filter_map(|l| l.strip_prefix('#')) {
        let Some((k, v)) = l.split_once('=') else {
            continue;
        };
        let v = v.trim();
        match k.trim() {
            "source" if !v.is_empty() => info.source = Some(v.into()),
            "datum_z_mm" => {
                let z: f64 = v
                    .parse()
                    .map_err(|_| format!("edges csv: bad datum_z_mm {v:?}"))?;
                info.datum_z_mm = z.is_finite().then_some(z);
            }
            "datum_drift_um" => {
                let d: f64 = v
                    .parse()
                    .map_err(|_| format!("edges csv: bad datum_drift_um {v:?}"))?;
                info.datum_drift_um = d.is_finite().then_some(d);
            }
            "z_range_mm" => {
                let bad = || format!("edges csv: bad z_range_mm {v:?}");
                let mut it = v.split_whitespace().map(str::parse::<f64>);
                let (Some(Ok(a)), Some(Ok(b)), None) = (it.next(), it.next(), it.next()) else {
                    return Err(bad());
                };
                info.z_range_mm = (a.is_finite() && b.is_finite()).then_some((a, b));
            }
            "datum_invalid" if !v.is_empty() => info.datum_invalid = Some(v.into()),
            "z_invalid" if !v.is_empty() => info.z_invalid = Some(v.into()),
            _ => {}
        }
    }
    Ok(info)
}

#[derive(Debug, Clone, PartialEq)]
pub struct EdgeRow {
    pub frame: u64,
    pub t_us: f64,
    pub z_mm: f64,
    pub theta_rad: f64,
    pub u_px: f64,
    pub x_mm: f64,
    pub sigma_um: f64,
    pub polarity: i8,
    pub method: String,
    pub flags: u32,
    pub sigma_px: f64,
    pub width_px: f64,
    pub contrast: f64,
}

pub const EDGES_HEADER: &str =
    "frame,t_us,z_mm,theta_rad,u_px,x_mm,sigma_um,polarity,method,flags,sigma_px,width_px,contrast";

fn num(v: f64, prec: usize) -> String {
    if v.is_finite() {
        format!("{v:.prec$}")
    } else {
        "nan".into()
    }
}

pub fn row_csv(r: &EdgeRow) -> String {
    format!(
        "{},{},{},{},{},{},{},{},{},{},{},{},{}",
        r.frame,
        num(r.t_us, 1),
        num(r.z_mm, 6),
        num(r.theta_rad, 6),
        num(r.u_px, 5),
        num(r.x_mm, 6),
        num(r.sigma_um, 4),
        r.polarity,
        r.method,
        r.flags,
        num(r.sigma_px, 5),
        num(r.width_px, 4),
        num(r.contrast, 4),
    )
}

pub fn encode(rows: &[EdgeRow]) -> String {
    encode_with(rows, &EdgesInfo::default())
}

/// As [`encode`], with the `# key=value` lines of `info` first.
pub fn encode_with(rows: &[EdgeRow], info: &EdgesInfo) -> String {
    let mut s = info.encode();
    s.push_str(EDGES_HEADER);
    s.push('\n');
    for r in rows {
        s.push_str(&row_csv(r));
        s.push('\n');
    }
    s
}

pub fn parse(text: &str) -> Result<Vec<EdgeRow>, String> {
    let mut lines = text
        .lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with('#'));
    let header = lines.next().ok_or("edges csv: empty")?;
    let cols: Vec<&str> = header.split(',').map(|s| s.trim()).collect();
    let idx = |n: &str| cols.iter().position(|c| *c == n);
    let need = |n: &str| idx(n).ok_or(format!("edges csv: missing column {n}"));
    let (i_f, i_z, i_th, i_x) = (
        need("frame")?,
        need("z_mm")?,
        need("theta_rad")?,
        need("x_mm")?,
    );
    let opt = [
        "t_us", "u_px", "sigma_um", "polarity", "method", "flags", "sigma_px", "width_px",
        "contrast",
    ]
    .map(idx);
    let mut out = Vec::new();
    for (ln, line) in lines.enumerate() {
        let f: Vec<&str> = line.split(',').map(|s| s.trim()).collect();
        let getf = |i: Option<usize>| -> Result<f64, String> {
            match i.and_then(|i| f.get(i)) {
                None => Ok(f64::NAN),
                Some(s) if s.is_empty() || s.eq_ignore_ascii_case("nan") => Ok(f64::NAN),
                Some(s) => s
                    .parse()
                    .map_err(|_| format!("edges csv line {}: bad number {s:?}", ln + 2)),
            }
        };
        out.push(EdgeRow {
            frame: getf(Some(i_f))? as u64,
            t_us: getf(opt[0])?,
            z_mm: getf(Some(i_z))?,
            theta_rad: getf(Some(i_th))?,
            u_px: getf(opt[1])?,
            x_mm: getf(Some(i_x))?,
            sigma_um: getf(opt[2])?,
            polarity: getf(opt[3]).map(|v| if v.is_finite() { v as i8 } else { 0 })?,
            method: opt[4]
                .and_then(|i| f.get(i))
                .map(|s| s.to_string())
                .unwrap_or_default(),
            flags: getf(opt[5]).map(|v| if v.is_finite() { v as u32 } else { 0 })?,
            sigma_px: getf(opt[6])?,
            width_px: getf(opt[7])?,
            contrast: getf(opt[8])?,
        });
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trip_and_v1_minimal_header() {
        // Reference: docs/formats/edges-v1.md column list
        // `frame,t_us,z_mm,theta_rad,u_px,x_mm,sigma_um,polarity,method,flags`.
        let r = EdgeRow {
            frame: 3,
            t_us: 24000.0,
            z_mm: -12.3,
            theta_rad: 1.5,
            u_px: 1234.56789,
            x_mm: 9.998512,
            sigma_um: 0.4321,
            polarity: -1,
            method: "fit".into(),
            flags: 8,
            sigma_px: 0.027,
            width_px: 2.1,
            contrast: -0.95,
        };
        let back = parse(&encode(std::slice::from_ref(&r))).unwrap();
        assert_eq!(back, vec![r.clone()]);
        // The `#` lines of the same document (issues #83, #84) do not disturb the rows.
        let info = EdgesInfo {
            source: Some("sim".into()),
            datum_z_mm: Some(-10.0),
            ..Default::default()
        };
        let text = encode_with(std::slice::from_ref(&r), &info);
        assert!(text.starts_with("# source=sim\n# datum_z_mm=-10.000000\nframe,"));
        let bad = EdgesInfo {
            datum_drift_um: Some(-1.25),
            datum_invalid: Some("dirt = 3 um".into()),
            z_invalid: Some("counts lost".into()),
            ..info.clone()
        };
        let back = parse_info(&encode_with(std::slice::from_ref(&r), &bad)).unwrap();
        assert_eq!(back, bad);
        assert_eq!(parse(&text).unwrap(), vec![r]);
        assert_eq!(parse_info(&text).unwrap(), info);
        let v1 = "frame,t_us,z_mm,theta_rad,u_px,x_mm,sigma_um,polarity,method,flags\n0,0,0,nan,10.5,1.25,0.3,1,thr,0\n";
        let rows = parse(v1).unwrap();
        assert_eq!(parse_info(v1).unwrap(), EdgesInfo::default());
        assert_eq!(rows[0].x_mm, 1.25);
        assert!(rows[0].theta_rad.is_nan());
        assert_eq!(rows[0].method, "thr");
        assert!(rows[0].sigma_px.is_nan());
    }
}
