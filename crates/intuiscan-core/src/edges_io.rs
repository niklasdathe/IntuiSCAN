//! edges-v1 CSV (`docs/formats/edges-v1.md`).
//!
//! The first ten columns are the v1 columns in the documented order; three optional
//! diagnostic columns follow (`sigma_px, width_px, contrast`). Readers find columns by
//! header name, so older files without the extra columns are read as well.
//! Non-finite numbers are written as `nan`.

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
    let mut s = String::from(EDGES_HEADER);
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
        assert_eq!(back, vec![r]);
        let v1 = "frame,t_us,z_mm,theta_rad,u_px,x_mm,sigma_um,polarity,method,flags\n0,0,0,nan,10.5,1.25,0.3,1,thr,0\n";
        let rows = parse(v1).unwrap();
        assert_eq!(rows[0].x_mm, 1.25);
        assert!(rows[0].theta_rad.is_nan());
        assert_eq!(rows[0].method, "thr");
        assert!(rows[0].sigma_px.is_nan());
    }
}
