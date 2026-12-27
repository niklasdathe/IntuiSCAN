//! Where the flat faces of a part are along Z, and how well that is known (issue #212).
//!
//! The scanner lights a slice of the part of height h along Z (the image of the field-mask
//! slot). While a face passes through the slice, part of the light sees the radius before it
//! and the rest the radius behind it. The reading changes over, or passes the middle of a
//! small step, where the shares are equal: at the middle of the slice (closed form for an
//! evenly lit slice).
//!
//! 1. **Where to look**: neighbouring bins of the profile that step the same way.
//! 2. **Position**: the Z that best divides the frames there into those nearer the radius
//!    before and those nearer the radius after. A few bad edges do not move it.
//! 3. **Is it a face?** A quarter and three quarters of the step must lie no further apart
//!    than they do for a face (h/2). A taper, or a chamfer that makes up most of the step,
//!    gives none.
//!
//! The ends of the part are faces too, when the scan went on past them. There the shadow only
//! gets lighter until no edge is found any more, which is before the middle of the slice. So
//! the contrast of the last edges is drawn on in a straight line to one half (an evenly lit slice
//! gives a straight line, closed form).
//!
//! The chamfer at an end is no face of its own. The slice hides that it belongs to the step from
//! nothing to the end, so a slope that starts at the end is told by its steepness ([`edge_break`]).
//! The radius given for the end is the one right behind its chamfer, or right at the end where it
//! has none ([`end_radius`]). It comes from the single edges and not from the bins.
//!
//! Uncertainty (GUM, JCGM 100:2008; every bound is the half-width of a rectangular
//! distribution, 4.3.7):
//!
//! | Source | Bound |
//! |---|---|
//! | slice not evenly lit, equal shares found late | h/4: the reading changes at a share between 25 and 75 % (**assumed**) |
//! | distance g of the two frames around the face | g/2 |
//! | Z scale, e over the length L (given) | e·\|z\|/L |
//! | part warmer or colder than 20 °C by ΔT (given; ISO 1) | α·\|z\|·ΔT |

use crate::harmonic::max_gap;
use crate::math::lstsq;
use crate::profile::Sample;
use serde::{Deserialize, Serialize};

/// Height along Z of the lit slice on the part (mm): the 90 µm slot of the field mask
/// (`params/tls2.yaml`, `field_mask_slot_um`) through the lateral magnification 0.4959.
pub const SLICE_MM: f64 = 0.181;
/// The reading changes over within this part of the slice height either side of its middle.
/// Assumed.
const CHANGEOVER: f64 = 0.25;
/// A slope that starts at an end of the part is its chamfer up to this steepness (radius over
/// Z): 45 deg with room for 60 deg and for the frame distance.
const CHAMFER_SLOPE: f64 = 2.0;
/// The least steepness of a chamfer (10 deg): below it is a taper. Assumed.
const TAPER_SLOPE: f64 = 0.176;
/// The deepest chamfer along Z (mm) that the radius of an end is read beyond. Assumed.
const CHAMFER_MM: f64 = 2.0;
/// Thermal expansion of steel, 1/K (EN 10088-1 and handbooks give 10 to 13 for common
/// steels; the value for the scanner's other calculations).
pub const ALPHA_STEEL: f64 = 11.5e-6;

/// What `u95_z_um` can leave out ([`Axial::excludes`]).
pub mod excludes {
    /// Scale error of the Z axis (not given).
    pub const Z_SCALE: &str = "z-scale";
    /// Temperature of the part (not given).
    pub const TEMPERATURE: &str = "temperature";
    /// Beam not square to the spindle: t mrad moves faces at different radii by t µm per mm
    /// of that difference against each other.
    pub const BEAM_TILT: &str = "beam-tilt";
}

#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct AxialOptions {
    /// Height of the lit slice (mm), default [`SLICE_MM`].
    pub slice_mm: Option<f64>,
    /// Largest error (µm) of the Z axis over a length (mm).
    pub z_scale: Option<(f64, f64)>,
    /// The part is within so many kelvin of 20 °C.
    pub part_temp_k: Option<f64>,
}

/// What went into the axial uncertainty.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Axial {
    pub slice_mm: f64,
    /// Standard uncertainty (k = 1) that grows with the length, µm per mm: scale and
    /// temperature. The same for every face, so only the distance of two faces counts.
    pub u_per_mm_um: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub z_scale_um: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub z_scale_over_mm: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub part_temp_k: Option<f64>,
    /// Known sources that are not contained ([`excludes`]).
    pub excludes: Vec<String>,
}

impl Axial {
    pub fn new(o: &AxialOptions) -> Result<Self, String> {
        let good = |v: f64| v.is_finite() && v >= 0.0;
        let slice_mm = o.slice_mm.unwrap_or(SLICE_MM);
        if !good(slice_mm) {
            return Err(format!("faces: bad slice height {slice_mm} mm"));
        }
        let mut excludes = vec![excludes::BEAM_TILT.to_string()];
        let mut var = 0.0;
        match o.z_scale {
            Some((e, l)) if good(e) && good(l) && l > 0.0 => var += (e / l).powi(2) / 3.0,
            Some((e, l)) => return Err(format!("faces: bad Z scale error {e} um over {l} mm")),
            None => excludes.push(self::excludes::Z_SCALE.into()),
        }
        match o.part_temp_k {
            Some(k) if good(k) => var += (1e3 * ALPHA_STEEL * k).powi(2) / 3.0,
            Some(k) => return Err(format!("faces: bad temperature difference {k} K")),
            None => excludes.push(self::excludes::TEMPERATURE.into()),
        }
        Ok(Axial {
            slice_mm,
            u_per_mm_um: var.sqrt(),
            z_scale_um: o.z_scale.map(|s| s.0),
            z_scale_over_mm: o.z_scale.map(|s| s.1),
            part_temp_k: o.part_temp_k,
            excludes,
        })
    }

    /// Expanded uncertainty (k = 2, µm) of the distance between two faces: their own parts
    /// are taken as independent, the common part counts over the distance.
    pub fn u95_length_um(&self, a: &Face, b: &Face) -> f64 {
        2.0 * a
            .u_um
            .hypot(b.u_um)
            .hypot(self.u_per_mm_um * (a.z - b.z).abs())
    }
}

/// The outer edge of one frame.
#[derive(Debug, Clone, Copy)]
pub struct Edge {
    pub z: f64,
    /// Place of the edge (mm from the centerline).
    pub x: f64,
    /// Radius (mm): half the width where the frame shows both edges, else `x`.
    pub r: f64,
    /// Spindle angle (rad), not finite without an encoder.
    pub theta: f64,
    pub contrast: f64,
}

/// A flat face square to the spindle.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Face {
    pub z: f64,
    /// Radius on the side of smaller and of larger Z (mm); 0 beyond an end of the part.
    pub r_before: f64,
    pub r_after: f64,
    /// Standard uncertainty (k = 1, µm) of this face alone: slice and frame distance.
    pub u_um: f64,
    /// Expanded uncertainty (k = 2, µm) of `z` against Z = 0.
    pub u95_z_um: f64,
}

/// The Z that best divides `pts` (sorted by Z) into "before" and "after", with the distance
/// of the two frames around it. `None` when every frame is on one side.
fn divide(pts: &[Edge], after: impl Fn(f64) -> bool) -> Option<(f64, f64)> {
    let total = pts.iter().filter(|p| !after(p.x)).count();
    // wrong frames when the cut lies before frame i
    let (mut wrong, mut best) = (total, (usize::MAX, 0, 0));
    for (i, p) in pts.iter().enumerate() {
        if i > 0 && wrong < best.0 {
            best = (wrong, i, i);
        } else if i > 0 && wrong == best.0 {
            best.2 = i;
        }
        if after(p.x) {
            wrong += 1;
        } else {
            wrong -= 1;
        }
    }
    let (_, first, last) = best;
    if first == 0 || total == 0 || total == pts.len() {
        return None;
    }
    let (a, b) = (pts[first - 1].z, pts[last].z);
    Some((0.5 * (a + b), b - a))
}

fn face(z: f64, r: [f64; 2], gap: f64, spread: f64, axial: &Axial) -> Face {
    let bound = (CHANGEOVER * axial.slice_mm).max(0.5 * spread);
    let u_um = 1e3 * bound.hypot(0.5 * gap) / 3f64.sqrt();
    Face {
        z,
        r_before: r[0],
        r_after: r[1],
        u_um,
        u95_z_um: 2.0 * u_um.hypot(axial.u_per_mm_um * z.abs()),
    }
}

/// How far from the last edge the face at an end of the part is (mm), and whether the contrast
/// told. `end` = (distance from the last edge inwards, contrast), nearest first.
fn beyond(end: impl Iterator<Item = (f64, f64)>, h: f64) -> Option<f64> {
    let v: Vec<(f64, f64)> = end
        .take_while(|p| p.0 <= 0.25 * h)
        .filter(|p| p.1.is_finite())
        .collect();
    let n = v.len() as f64;
    if n < 3.0 {
        return None;
    }
    let (mx, my) = (
        v.iter().map(|p| p.0).sum::<f64>() / n,
        v.iter().map(|p| p.1).sum::<f64>() / n,
    );
    let sxx: f64 = v.iter().map(|p| (p.0 - mx).powi(2)).sum();
    let slope = v.iter().map(|p| (p.0 - mx) * (p.1 - my)).sum::<f64>() / sxx;
    let d = (my - 0.5) / slope - mx;
    (slope > 0.0 && d.is_finite() && (0.0..=0.5 * h).contains(&d)).then_some(d)
}

/// Whether a step of the radius by `r` (mm) at `z` is the chamfer of an end of the part at
/// `end`: right behind it and no steeper than [`CHAMFER_SLOPE`]. `spread` is the distance of a
/// quarter and three quarters of the step along Z, frame distance included. A chamfer that gets
/// this far (spread up to h/2) has its middle within 1.5 h of the end.
fn edge_break(z: f64, end: f64, r: f64, spread: f64, h: f64) -> bool {
    (z - end).abs() <= 1.5 * h && 0.5 * r <= CHAMFER_SLOPE * spread
}

/// The radius of the end of the part at `end`: right behind its chamfer, or right at the end
/// where it has none or is a cone longer than [`CHAMFER_MM`]. `edges` from the end inwards.
///
/// The chamfer is followed in pieces of half a slice. The radius is that of the [`surface`]
/// behind it; where that is not straight (a groove, a pilot or a rounding close to the end), it is
/// the median of the first piece.
fn end_radius(end: f64, edges: &[Edge], min_step: f64, max_gap_rad: f64, h: f64) -> f64 {
    let w = 0.5 * h;
    let depth = |e: &Edge| (e.z - end).abs();
    let d0 = depth(&edges[0]);
    let mut pieces: Vec<Vec<f64>> = Vec::new();
    for e in edges
        .iter()
        .take_while(|e| depth(e) - d0 < CHAMFER_MM + 3.0 * w)
    {
        let k = ((depth(e) - d0) / w) as usize;
        pieces.resize(pieces.len().max(k + 1), Vec::new());
        pieces[k].push(e.r);
    }
    let r: Vec<f64> = pieces
        .iter_mut()
        .map_while(|v| {
            // the median, against a bad edge
            v.sort_by(f64::total_cmp);
            v.get(v.len() / 2).copied()
        })
        .collect();
    let least = min_step.max(TAPER_SLOPE * w);
    let rises: Vec<f64> = r
        .windows(2)
        .map(|p| p[1] - p[0])
        .take_while(|d| *d > least)
        .collect();
    let slope = rises.len();
    let chamfer = slope > 0
        && slope as f64 * w <= CHAMFER_MM + w
        && slope + 1 < r.len()
        && rises.iter().all(|d| *d <= CHAMFER_SLOPE * w);
    // Where the radius counts, and the first piece of the surface that has it. The slice still
    // blurs the corner of a chamfer into the first piece that does not rise. Without a chamfer the
    // first slice can still hide an edge break too small to be told, so it is not used.
    let behind = |pieces: usize| d0 + pieces as f64 * w;
    let (at, first, from) = match chamfer {
        true => (behind(slope + 1), slope + 1, behind(slope + 1)),
        false => (0.0, 0, behind(2)),
    };
    let edges: Vec<(f64, f64, f64)> = edges
        .iter()
        .filter(|e| depth(e) >= from)
        .map(|e| (depth(e) - at, e.r, e.theta))
        .collect();
    surface(&edges, min_step, max_gap_rad, h).unwrap_or(r[first])
}

/// The radius at depth 0 of the straight surface (cylinder or cone) through `v` = (depth,
/// radius, spindle angle), nearest first: least squares over its first two slices, with the run-out
/// (closed form, [`crate::harmonic`]) if the angles go around. The length grows up to
/// [`CHAMFER_MM`] until they do. `None` when an edge lies more than half of `min_step` off.
fn surface(v: &[(f64, f64, f64)], min_step: f64, max_gap_rad: f64, h: f64) -> Option<f64> {
    let start = v.first()?.0;
    let within = |len: f64| &v[..v.partition_point(|e| e.0 - start <= len)];
    let around = |v: &[(f64, f64, f64)]| {
        let theta: Vec<f64> = v.iter().map(|e| e.2).collect();
        theta.iter().all(|t| t.is_finite()) && max_gap(&theta) <= max_gap_rad
    };
    let turn = (4..)
        .map(|k| 0.5 * h * f64::from(k))
        .take_while(|len| *len <= CHAMFER_MM)
        .map(within)
        .find(|v| around(v));
    let (v, terms) = match turn {
        Some(v) => (v, 4),
        None => (within(2.0 * h), 2),
    };
    if v.len() <= terms {
        return None;
    }
    let row = |e: &(f64, f64, f64)| [1.0, e.0, e.2.cos(), e.2.sin()];
    let a: Vec<f64> = v
        .iter()
        .flat_map(|e| row(e).into_iter().take(terms))
        .collect();
    let r: Vec<f64> = v.iter().map(|e| e.1).collect();
    let fit = lstsq(&a, &r, v.len(), terms)?;
    let off = |e: &(f64, f64, f64)| e.1 - fit.x.iter().zip(row(e)).map(|(c, t)| c * t).sum::<f64>();
    v.iter()
        .all(|e| off(e).abs() <= 0.5 * min_step)
        .then_some(fit.x[0])
}

/// Faces between the bins `samples` (sorted, `dz` apart) from the outer edge `pts`
/// of every frame, sorted by Z. `min_step` mm is the smallest step looked at, `max_gap_rad` the
/// largest gap between spindle angles that go around, and `scan` the Z range of all lit frames,
/// those without an edge included.
pub fn find(
    pts: &[Edge],
    samples: &[Sample],
    dz: f64,
    min_step: f64,
    max_gap_rad: f64,
    scan: Option<(f64, f64)>,
    axial: &Axial,
) -> Vec<Face> {
    let h = axial.slice_mm;
    let step = |i: usize| -> f64 {
        // bins that are not neighbours do not step
        if samples[i + 1].z - samples[i].z > 1.5 * dz {
            0.0
        } else {
            samples[i + 1].r_mean - samples[i].r_mean
        }
    };
    let between = |from: f64, to: f64| {
        let a = pts.partition_point(|p| p.z < from);
        &pts[a..pts.partition_point(|p| p.z <= to).max(a)]
    };
    // The ends, when lit frames without an edge follow for longer than the slice.
    let (mut start, mut end) = (None, None);
    if let (Some((from, to)), true) = (scan, pts.len() > 1) {
        let mut d: Vec<f64> = pts.windows(2).map(|w| w[1].z - w[0].z).collect();
        d.sort_by(f64::total_cmp);
        let pitch = d[d.len() / 2];
        // without the contrast the face is somewhere in the half of the slice that follows
        let place = |d: Option<f64>| match d {
            Some(d) => (d, 0.0),
            None => (0.25 * h, 0.5 * h),
        };
        let (z0, z1) = (pts[0].z, pts[pts.len() - 1].z);
        let inwards = |i: usize, from: f64| ((pts[i].z - from).abs(), pts[i].contrast.abs());
        if z0 - from > h {
            let (d, spread) = place(beyond((0..pts.len()).map(|i| inwards(i, z0)), h));
            let z = z0 - d;
            let r = end_radius(z, pts, min_step, max_gap_rad, h);
            start = Some(face(z, [0.0, r], pitch, spread, axial));
        }
        if to - z1 > h {
            let (d, spread) = place(beyond((0..pts.len()).rev().map(|i| inwards(i, z1)), h));
            let z = z1 + d;
            let inwards: Vec<Edge> = pts.iter().rev().copied().collect();
            let r = end_radius(z, &inwards, min_step, max_gap_rad, h);
            end = Some(face(z, [r, 0.0], pitch, spread, axial));
        }
    }
    let mut out = Vec::new();
    let n = samples.len().saturating_sub(1);
    let mut done = 0;
    let mut i = 0;
    while i < n {
        let s = step(i);
        if s.abs() <= min_step {
            i += 1;
            continue;
        }
        let same = |j: usize, least: f64| step(j) * s.signum() > least;
        let mut last = i;
        while last + 1 < n && same(last + 1, min_step) {
            last += 1;
        }
        // The slice blurs a small step into the bins next to it.
        let reach = (h / dz).ceil() as usize;
        let mut lo = i;
        while lo > done && i - lo < reach && same(lo - 1, 0.1 * min_step) {
            lo -= 1;
        }
        let mut hi = last;
        while hi + 1 < n && hi - last < reach && same(hi + 1, 0.1 * min_step) {
            hi += 1;
        }
        i = last + 1;
        done = i;
        let (a, b) = (&samples[lo], &samples[hi + 1]);
        let near = between(a.z - 0.5 * dz, b.z + 0.5 * dz);
        let r = [a.r_mean, b.r_mean];
        let at = |share: f64| {
            let x = r[0] + share * (r[1] - r[0]);
            divide(near, |v| (v > x) == (r[1] > r[0]))
        };
        if let (Some(q), Some((z, gap)), Some(t)) = (at(0.25), at(0.5), at(0.75)) {
            let spread = (t.0 - q.0).abs();
            // the radius grows from the end of the part inwards
            let outer = if r[1] > r[0] { &start } else { &end };
            let chamfer = outer.as_ref().is_some_and(|e: &Face| {
                let blur = spread + 0.5 * (q.1 + t.1);
                edge_break(z, e.z, (r[1] - r[0]).abs(), blur, h)
            });
            if spread <= 0.5 * h + q.1 + t.1 && !chamfer {
                out.push(face(z, r, gap, spread, axial));
            }
        }
    }
    start.into_iter().chain(out).chain(end).collect()
}

#[cfg(test)]
mod tests {
    use crate::edge::Method;
    use crate::edges_io::{EdgeRow, EdgesInfo};
    use crate::profile::{build_with, Profile, ProfileOptions};

    /// A scan of radius `r(z)` seen through an evenly lit slice: the reading is the radius that
    /// has the larger share of the light for steps, and the mean for `blend`.
    fn scan(r: impl Fn(f64) -> f64, z: (f64, f64), feed: f64, opts: ProfileOptions) -> Profile {
        // share of the evenly lit slice that still sees the part
        let share = |z: f64| {
            let n = 1810;
            let at = |k: i32| z + super::SLICE_MM * ((f64::from(k) + 0.5) / f64::from(n) - 0.5);
            (0..n).filter(|k| r(at(*k)) > 0.0).count() as f64 / f64::from(n)
        };
        let n = ((z.1 - z.0) / feed) as usize;
        let rows: Vec<EdgeRow> = (0..n)
            .map(|i| (i, z.0 + i as f64 * feed))
            .map(|(i, z)| (i, z, share(z)))
            // the edge is lost at 0.64
            .filter(|(_, z, share)| r(*z) > 0.0 && *share > 0.64)
            .map(|(i, z, share)| EdgeRow {
                frame: i as u64,
                t_us: 8e3 * i as f64,
                z_mm: z,
                theta_rad: i as f64 * 0.506,
                u_px: 1000.0,
                x_mm: r(z),
                sigma_um: 0.4,
                polarity: 1,
                method: "fit".into(),
                flags: 0,
                sigma_px: 0.02,
                width_px: 2.0,
                contrast: share,
            })
            .collect();
        let info = EdgesInfo {
            z_range_mm: Some(z),
            ..Default::default()
        };
        build_with(&rows, &info, &opts, None, Method::Fit).unwrap()
    }

    fn shaft(z: f64) -> f64 {
        match z {
            z if z < -20.013 => 15.0,
            z if z < -8.257 => 10.0,
            z if z < 0.0 => 9.95,
            _ => 0.0,
        }
    }

    // Reference: closed form, faces of a given shaft at -20.013, -8.257 and 0. A frame every
    // 7 um leaves +-3.5 um. GUM (JCGM 100:2008) 4.3.7 for the uncertainty, worked by hand:
    // sqrt(45.25^2 + 3.5^2)/sqrt 3 = 26.20 um for the face; per mm 10/1000/sqrt 3 = 5.774e-3
    // and 1e3*11.5e-6*2/sqrt 3 = 1.3279e-2, together 1.4480e-2 um.
    #[test]
    fn faces_and_lengths_of_a_shaft() {
        let mut o = ProfileOptions::default();
        o.axial.z_scale = Some((10.0, 1000.0));
        o.axial.part_temp_k = Some(2.0);
        let p = scan(shaft, (-30.0, 1.0), 0.007, o);
        let z: Vec<f64> = p.faces.iter().map(|f| f.z).collect();
        assert_eq!(z.len(), 3, "{:?}", p.faces);
        for (got, want) in z.iter().zip([-20.013, -8.257, 0.0]) {
            assert!((got - want).abs() <= 0.0035 + 1e-9, "{got} {want}");
        }
        assert_eq!(p.faces[2].r_after, 0.0);
        assert!((p.faces[0].r_before - 15.0).abs() < 1e-9);
        let ax = p.axial.as_ref().unwrap();
        assert_eq!(ax.excludes, ["beam-tilt"]);
        assert!(
            (p.faces[0].u_um - 26.20).abs() < 0.01,
            "{}",
            p.faces[0].u_um
        );
        assert!((ax.u_per_mm_um - 1.4480e-2).abs() < 1e-6);
        let u = ax.u95_length_um(&p.faces[0], &p.faces[2]);
        assert!((u - 2.0 * (2.0f64 * 26.20 * 26.20 + 0.2898 * 0.2898).sqrt()).abs() < 0.05);
        // and it survives the file
        assert_eq!(Profile::parse(&p.to_json()).unwrap(), p);
    }

    // Reference: closed form. A step smeared evenly over the slice passes its middle at the
    // face; a 45 deg chamfer as high as the step and a cone have no face; a chamfer of a
    // fifth of the step leaves the face where it is.
    #[test]
    fn blurred_steps_tapers_and_chamfers() {
        let o = ProfileOptions::default;
        let h = super::SLICE_MM;
        let small = |z: f64| 10.0 - 0.05 * ((z + 5.0) / h + 0.5).clamp(0.0, 1.0);
        let p = scan(small, (-10.0, -1.0), 0.007, o());
        assert_eq!(p.faces.len(), 1, "{:?}", p.faces);
        assert!((p.faces[0].z + 5.0).abs() < 0.007, "{:?}", p.faces);

        let cone = |z: f64| 10.0 - (z + 5.0).clamp(0.0, 2.0);
        assert!(scan(cone, (-10.0, -1.0), 0.007, o()).faces.is_empty());

        let chamfered = |z: f64| {
            if z < -5.0 {
                10.0 - (z + 6.0).max(0.0)
            } else {
                5.0
            }
        };
        let p = scan(chamfered, (-10.0, -1.0), 0.007, o());
        assert_eq!(p.faces.len(), 1, "{:?}", p.faces);
        assert!((p.faces[0].z + 5.0).abs() < 0.007, "{:?}", p.faces);
    }

    // Reference: closed form, faces of a given shaft (issue #223). The 0.2 x 45 deg chamfers at
    // its ends (IntuiCAM's edge break) are no faces; neither are 0.1 mm ones, nor 30 and 60 deg.
    // The end of the part stays where it is.
    #[test]
    fn the_chamfer_at_an_end_is_no_face() {
        for dz in [0.05, 0.1, 0.2] {
            for (len, high) in [(0.2, 0.2), (0.1, 0.1), (0.2, 0.115), (0.115, 0.2)] {
                let part = |z: f64| {
                    let from_end = (z + 12.45).min(-z);
                    if from_end < 0.0 {
                        return 0.0;
                    }
                    let r = if z < -6.0 { 15.0 } else { 10.0 };
                    r - high * (1.0 - from_end / len).max(0.0)
                };
                let o = ProfileOptions {
                    dz_mm: dz,
                    ..Default::default()
                };
                let p = scan(part, (-13.5, 1.0), 0.016, o);
                assert_eq!(p.faces.len(), 3, "{dz} {len} {high}: {:?}", p.faces);
                for (f, want) in p.faces.iter().zip([-12.45, -6.0, 0.0]) {
                    assert!((f.z - want).abs() <= 0.0081, "{dz} {len} {high}: {f:?}");
                }
            }
        }
    }

    // Reference: closed form, radii of a given shaft (issue #225). The end has the radius beyond
    // its chamfer at every bin width, also when a groove follows or the chamfer is longer than
    // the slice. A cone, a slight taper (issue #227) and a pilot have the radius
    // right at the end.
    #[test]
    fn the_radius_of_an_end_does_not_depend_on_the_bins() {
        let ends = |part: &dyn Fn(f64) -> f64, dz: f64| {
            let o = ProfileOptions {
                dz_mm: dz,
                ..Default::default()
            };
            let p = scan(part, (-13.5, 1.0), 0.016, o);
            let (a, b) = (p.faces.first().unwrap(), p.faces.last().unwrap());
            assert_eq!((a.r_before, b.r_after), (0.0, 0.0), "{:?}", p.faces);
            (a.r_after, b.r_before)
        };
        let from_end = |z: f64| (z + 12.45).min(-z);
        for dz in [0.05, 0.1, 0.2, 0.4] {
            let chamfers = [
                (0.0, 0.0),
                (0.1, 0.1),
                (0.2, 0.2),
                (0.2, 0.115),
                (0.115, 0.2),
                (0.5, 0.5),
                (1.5, 1.5),
            ];
            for (len, high) in chamfers {
                let part = |z: f64| {
                    let d = from_end(z);
                    match d {
                        d if d < 0.0 => 0.0,
                        // a groove 2.4 mm behind the front end
                        d if z > -4.0 && d > 2.4 => 8.0,
                        d if d < len => 10.0 - high * (1.0 - d / len),
                        _ => 10.0,
                    }
                };
                let (a, b) = ends(&part, dz);
                for r in [a, b] {
                    assert!((r - 10.0).abs() < 1e-3, "{dz} {len} {high}: {r}");
                }
            }
            // 1:20 on the radius, turning 4 um off centre: 0.8 um for the end found to half a frame
            let taper = |z: f64| match from_end(z) {
                d if d < 0.0 => 0.0,
                d => 10.0 + d / 20.0 + 0.004 * ((z + 13.5) / 0.016 * 0.506).cos(),
            };
            let (a, b) = ends(&taper, dz);
            assert!(
                (a - 10.0).abs() < 1e-3 && (b - 10.0).abs() < 1e-3,
                "{dz}: {a} {b}"
            );
        }
        // a 45 deg cone 4 mm long: its radius at the end; the end is found to half a frame (8 um)
        for dz in [0.05, 0.1, 0.2, 0.4] {
            let cone = |z: f64| match from_end(z) {
                d if d < 0.0 => 0.0,
                d => 6.0 + d.min(4.0),
            };
            let (a, b) = ends(&cone, dz);
            assert!(
                (a - 6.0).abs() < 0.0081 && (b - 6.0).abs() < 0.0081,
                "{dz}: {a} {b}"
            );
        }
        let pilot = |z: f64| match from_end(z) {
            d if d < 0.0 => 0.0,
            d if d < 0.3 => 10.0,
            _ => 15.0,
        };
        for dz in [0.05, 0.1, 0.2, 0.4] {
            assert_eq!(ends(&pilot, dz), (10.0, 10.0));
        }
    }

    // Reference: closed form. A real face right behind an end stays: a pilot 0.2 mm long, and
    // a small step 1 mm from the end that the slice blurs.
    #[test]
    fn a_face_close_to_an_end_stays() {
        let pilot = |z: f64| match z {
            z if z < -0.2 => 15.0,
            z if z < 0.0 => 10.0,
            _ => 0.0,
        };
        let h = super::SLICE_MM;
        let small = |z: f64| match z {
            z if z < 0.0 => 10.0 - 0.05 * ((z + 1.0) / h + 0.5).clamp(0.0, 1.0),
            _ => 0.0,
        };
        for (p, want) in [
            (
                scan(pilot, (-5.0, 1.0), 0.007, ProfileOptions::default()),
                -0.2,
            ),
            (
                scan(small, (-5.0, 1.0), 0.007, ProfileOptions::default()),
                -1.0,
            ),
        ] {
            assert_eq!(p.faces.len(), 2, "{:?}", p.faces);
            assert!((p.faces[0].z - want).abs() <= 0.007, "{:?}", p.faces);
        }
    }

    // Reference: docs/formats/edges-v1.md, `faces`: no end where the scan stopped on the part,
    // and none at all when Z counts were lost.
    #[test]
    fn no_faces_that_were_not_seen() {
        let p = scan(shaft, (-7.0, -1.0), 0.007, ProfileOptions::default());
        assert!(p.faces.is_empty(), "{:?}", p.faces);
        assert_eq!(
            p.axial.unwrap().excludes,
            ["beam-tilt", "z-scale", "temperature"]
        );
    }
}
