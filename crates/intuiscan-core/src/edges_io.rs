//! edges-v1 CSV (`docs/formats/edges-v1.md`).
//!
//! The header is always [`EDGES_HEADER`]. Non-finite numbers are written as `nan`.
//!
//! Lines before the header that start with `#` are `# key=value` comments ([`EdgesInfo`]):
//! where the frames came from and the Z of the X datum.

use crate::edge::Method;
use crate::raw::Source;

/// Capture-wide facts carried with the edges (`# key=value` lines).
#[derive(Debug, Clone, PartialEq)]
pub struct EdgesInfo {
    /// raw-v1 `source` of the frames.
    pub source: Source,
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
    pub fn new(source: Source) -> Self {
        EdgesInfo {
            source,
            datum_z_mm: None,
            datum_drift_um: None,
            datum_invalid: None,
            z_range_mm: None,
            z_invalid: None,
        }
    }

    fn encode(&self) -> String {
        let mut s = format!("# source={}\n", self.source.as_str());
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

/// Read the `# key=value` lines.
pub fn parse_info(text: &str) -> Result<EdgesInfo, String> {
    let mut source = None;
    let mut info = EdgesInfo::new(Source::Sim);
    for l in text.lines().filter_map(|l| l.strip_prefix('#')) {
        let bad = || format!("edges csv: bad line #{l}");
        let num = |s: &str| {
            s.parse::<f64>()
                .ok()
                .filter(|v| v.is_finite())
                .ok_or_else(bad)
        };
        let (k, v) = l.split_once('=').ok_or_else(bad)?;
        let v = v.trim();
        match k.trim() {
            "source" => source = Some(Source::parse(v).map_err(|e| format!("edges csv: {e}"))?),
            "datum_z_mm" => info.datum_z_mm = Some(num(v)?),
            "datum_drift_um" => info.datum_drift_um = Some(num(v)?),
            "z_range_mm" => {
                let (a, b) = v.split_once(' ').ok_or_else(bad)?;
                info.z_range_mm = Some((num(a)?, num(b)?));
            }
            "datum_invalid" => info.datum_invalid = Some(v.into()),
            "z_invalid" => info.z_invalid = Some(v.into()),
            _ => return Err(bad()),
        }
    }
    info.source = source.ok_or("edges csv: no `# source=` line")?;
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
    pub method: Method,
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
        r.method.as_str(),
        r.flags,
        num(r.sigma_px, 5),
        num(r.width_px, 4),
        num(r.contrast, 4),
    )
}

/// The `# key=value` lines of `info`, the header and the rows.
pub fn encode(rows: &[EdgeRow], info: &EdgesInfo) -> String {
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
        .enumerate()
        .filter(|(_, l)| !l.starts_with('#'));
    let header = lines.next().map_or("", |(_, l)| l);
    if header != EDGES_HEADER {
        return Err(format!(
            "edges csv: header {header:?}, expected {EDGES_HEADER:?}"
        ));
    }
    lines
        .map(|(ln, line)| {
            let bad = |what: &str| format!("edges csv line {}: {what}: {line:?}", ln + 1);
            let f: Vec<&str> = line.split(',').collect();
            let &[frame, t_us, z, theta, u, x, sigma_um, polarity, method, flags, sigma_px, width, contrast] =
                f.as_slice()
            else {
                return Err(bad("not 13 columns"));
            };
            let num = |s: &str, name: &str| s.parse::<f64>().map_err(|_| bad(name));
            Ok(EdgeRow {
                frame: frame.parse().map_err(|_| bad("frame"))?,
                t_us: num(t_us, "t_us")?,
                z_mm: Some(num(z, "z_mm")?)
                    .filter(|z| z.is_finite())
                    .ok_or_else(|| bad("z_mm"))?,
                theta_rad: num(theta, "theta_rad")?,
                u_px: num(u, "u_px")?,
                x_mm: num(x, "x_mm")?,
                sigma_um: num(sigma_um, "sigma_um")?,
                polarity: polarity.parse().map_err(|_| bad("polarity"))?,
                method: Method::parse(method).ok_or_else(|| bad("method"))?,
                flags: flags.parse().map_err(|_| bad("flags"))?,
                sigma_px: num(sigma_px, "sigma_px")?,
                width_px: num(width, "width_px")?,
                contrast: num(contrast, "contrast")?,
            })
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn example() -> EdgeRow {
        EdgeRow {
            frame: 3,
            t_us: 24000.0,
            z_mm: -12.3,
            theta_rad: 1.5,
            u_px: 1234.56789,
            x_mm: 9.998512,
            sigma_um: 0.4321,
            polarity: -1,
            method: Method::Fit,
            flags: 8,
            sigma_px: 0.027,
            width_px: 2.1,
            contrast: -0.95,
        }
    }

    #[test]
    fn round_trip() {
        // Reference: docs/formats/edges-v1.md, column list and `#` lines.
        let doc = include_str!("../../../docs/formats/edges-v1.md");
        assert!(doc.contains(&format!("```\n{EDGES_HEADER}\n```")));
        let r = example();
        let info = EdgesInfo {
            datum_z_mm: Some(-10.0),
            datum_drift_um: Some(-1.25),
            datum_invalid: Some("dirt = 3 um".into()),
            z_range_mm: Some((-60.0, 2.0)),
            z_invalid: Some("counts lost".into()),
            ..EdgesInfo::new(Source::Sensor)
        };
        let text = encode(std::slice::from_ref(&r), &info);
        assert!(text.starts_with("# source=sensor\n# datum_z_mm=-10.000000\n"));
        assert_eq!(parse(&text).unwrap(), vec![r]);
        assert_eq!(parse_info(&text).unwrap(), info);
        let a = doc.find("```\n# source=").unwrap() + 4;
        let b = a + doc[a..].find("```").unwrap();
        let info = parse_info(&doc[a..b]).unwrap();
        assert_eq!((info.source, info.datum_z_mm), (Source::Sim, Some(-10.0)));
        assert!(info.z_range_mm.is_some() && info.z_invalid.is_some());
    }

    #[test]
    fn damaged_files_are_refused() {
        // Reference: docs/formats/edges-v1.md: every column and `source` are always there.
        // A missing `flags` read as 0 would turn a bad edge into a good one.
        let good = encode(&[example()], &EdgesInfo::new(Source::Sim));
        for (from, to) in [
            (",flags", ""),
            (",8,", ",nan,"),
            (",8,", ",,"),
            (",-0.9500", ""),
            ("-12.300000", ""),
            ("-12.300000", "nan"),
            (",fit,", ",erf,"),
        ] {
            let bad = good.replacen(from, to, 1);
            assert_ne!(bad, good);
            assert!(parse(&bad).is_err(), "{from:?} -> {to:?}");
        }
        for bad in [
            "# source=\n",
            "",
            "# source=sim\n# datum_z=1\n",
            "# source=sim\n# datum_z_mm=x\n",
        ] {
            assert!(parse_info(bad).is_err(), "{bad:?}");
        }
    }
}
