//! One profile from two scans of a part that was turned around in between (issue #191).
//!
//! The scanner reaches 151 mm from the jaws, and what sits in the jaws is hidden. So a
//! longer part is scanned, turned end for end and scanned again. Both scans have their free
//! end towards +Z (ISO 841). A point at z₂ in the second scan is at
//!
//! `z₁ = offset − z₂`
//!
//! in the first (closed form: a turn by 180° about an axis square to the spindle, and a
//! shift). The joined profile keeps the Z of the first scan.
//!
//! 1. **Offset from the shape**: every offset is tried at which the scans share at least
//!    `min_shared_mm`; one fits when the radii agree within `tolerance_um`, apart from
//!    single samples at shoulders, and the shared stretch is not plain. It is then refined
//!    to where the area between the two radius curves is smallest. An offset that fits
//!    elsewhere too is an error, not a guess.
//! 2. **Offset from the length** L between the end faces, for a plain shaft: the faces lie
//!    at `face₁` and `offset − face₂`, so `offset = face₁ + face₂ − L`. When the shape gives
//!    an offset as well, the length only has to agree with it.
//! 3. **Seam**: below it the samples of the second scan, above it those of the first, as
//!    they were measured. Nothing is averaged. It lies as near to the middle of the shared
//!    stretch as unflagged samples of both scans allow.
//! 4. **Checks**: the difference of the diameters over the shared stretch, and how the part
//!    ran in each clamping.
//!
//! [`extend`] is the simpler case (IntuiLATHE issue #164): the part stays in the chuck and the
//! scanner itself is pushed along the slide to a second stop, from where it sees the rest.

use crate::math::{lstsq, median};
use crate::profile::{flags::Z_INVALID, Profile, Sample, Shoulder};
use crate::raw::combine_sources;
use serde::{Deserialize, Serialize};

/// How closely a given length has to agree with the shape (mm): a calliper reading, and the
/// last sample of a scan standing for the end face. This module's choice.
pub const LENGTH_TOL_MM: f64 = 0.5;

/// So many common samples may disagree for a chip or a bad edge. This module's choice.
const MISFITS: usize = 5;

/// An offset with up to this many more misfits than the best one fits as well.
const MISFIT_MARGIN: usize = 3;

/// A shared stretch whose radius changes less than this many tolerances is plain.
const FEATURE_TOLERANCES: f64 = 5.0;

#[derive(Debug, Clone)]
pub struct JoinOptions {
    /// Distance between the end faces (mm), if known.
    pub length_mm: Option<f64>,
    /// Z of the free end face in the first and the second scan, each in its own Z. Default:
    /// the last sample, right only if the scan ran past the end.
    pub face_mm: [Option<f64>; 2],
    /// Largest radius difference (µm) between the scans that still counts as the same.
    pub tolerance_um: f64,
    /// Shortest shared stretch tried (mm).
    pub min_shared_mm: f64,
}

impl Default for JoinOptions {
    fn default() -> Self {
        JoinOptions {
            length_mm: None,
            face_mm: [None; 2],
            tolerance_um: 20.0,
            min_shared_mm: 5.0,
        }
    }
}

/// How the part ran in one clamping: a straight line through the centres of its sections,
/// from the run-out and its phase. It contains the error motion of the spindle.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq)]
pub struct Clamping {
    /// Circular run-out (2e, ISO 1101) next to the jaws and at the free end, µm.
    pub runout_jaws_um: f64,
    pub runout_free_um: f64,
    /// Tilt of the part's axis against the spindle axis, µm per 100 mm.
    pub tilt_um_per_100mm: f64,
}

/// Second scan minus first scan over the unflagged samples both have, on the diameter.
///
/// Small differences do not prove the diameters: turned around, each section is read at
/// another place of the slide, but an error of the slide that is the same on both sides of
/// the middle of the shared stretch, and a wrong centerline, are in both scans alike.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq)]
pub struct DiameterDifference {
    pub mean_um: f64,
    /// Largest difference, with its sign.
    pub max_um: f64,
    /// Change along Z, µm per 100 mm.
    pub slope_um_per_100mm: f64,
    pub n: usize,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq)]
pub struct Stretch {
    pub from: f64,
    pub to: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Join {
    /// z in the first scan = `offset_mm` − z in the second.
    pub offset_mm: f64,
    /// `shape` or `length`.
    pub found_by: String,
    /// Samples with z below this come from the second scan, the others from the first.
    pub seam_z: f64,
    /// What both scans saw.
    pub shared: Stretch,
    /// What neither scan saw, where the length or the faces tell.
    pub hidden: Vec<Stretch>,
    /// Length neither scan saw, also when it is not known at which end.
    pub missing_mm: f64,
    /// Distance between the end faces: as given, else from the joined samples.
    pub length_mm: f64,
    pub diameter_difference: Option<DiameterDifference>,
    /// First and second clamping; absent without spindle angles.
    pub clamping: [Option<Clamping>; 2],
}

/// Neither scan may have lost Z counts: its samples then lie at the wrong place.
fn z_counts_ok(first: &Profile, second: &Profile) -> Result<(), String> {
    for (p, which) in [(first, "first"), (second, "second")] {
        if p.samples.iter().any(|s| s.flags & Z_INVALID != 0) {
            return Err(format!(
                "join: Z counts were lost or added in the {which} scan: repeat it"
            ));
        }
    }
    Ok(())
}

/// Join `first` and `second` (the same part turned around).
pub fn join(first: &Profile, second: &Profile, opts: &JoinOptions) -> Result<Profile, String> {
    for (v, what) in [
        (opts.length_mm.unwrap_or(1.0), "length"),
        (opts.tolerance_um, "tolerance"),
        (opts.min_shared_mm, "shared stretch"),
    ] {
        if !(v.is_finite() && v > 0.0) {
            return Err(format!("join: bad {what} {v}"));
        }
    }
    if opts.face_mm.iter().flatten().any(|z| !z.is_finite()) {
        return Err("join: bad Z of an end face".into());
    }
    z_counts_ok(first, second)?;
    let a = Curve::new(first, "first")?;
    let b = Curve::new(second, "second")?;
    let mut warnings = Vec::new();

    let mut found = a.offsets(&b, opts);
    let n_shape = found.len();
    // Front and back face for an offset: as given, else the outermost sample of either scan.
    let faces = |o: f64| {
        (
            opts.face_mm[0].unwrap_or(a.hi().max(o - b.lo())),
            opts.face_mm[1].map_or(a.lo().min(o - b.hi()), |f| o - f),
        )
    };
    let span = |o: f64| {
        let (front, back) = faces(o);
        front - back
    };
    // For a plain part: both scans are taken to end at the faces.
    let by_length = opts
        .length_mm
        .map(|l| opts.face_mm[0].unwrap_or(a.hi()) + opts.face_mm[1].unwrap_or(b.hi()) - l);
    let mut by_length_wins = false;
    if let Some(l) = opts.length_mm {
        let exact: Vec<f64> = found
            .iter()
            .copied()
            .filter(|&o| (l - span(o)).abs() <= LENGTH_TOL_MM)
            .collect();
        if !exact.is_empty() {
            found = exact;
        } else if opts.face_mm.iter().any(Option::is_none) {
            // A face nobody gave can lie beyond the last sample, never before it. But when
            // the length alone fits without a missing piece, that is the simpler reading.
            let whole = by_length
                .and_then(|o| a.misfit(&b, o, opts))
                .is_some_and(|m| m.off <= MISFITS);
            found.retain(|&o| !whole && l - span(o) > LENGTH_TOL_MM);
            by_length_wins = whole;
        } else {
            found.clear();
        }
    }
    let (offset, found_by) = match (found.as_slice(), by_length) {
        (&[o], _) => (o, "shape"),
        (&[], Some(_)) if n_shape > 0 && !by_length_wins => {
            return Err(format!(
            "join: the length {} mm does not agree with the shapes: they fit for another length",
            opts.length_mm.unwrap()
        ))
        }
        (&[], Some(o)) => {
            let m = a.misfit(&b, o, opts).ok_or(format!(
                "join: at that length the scans share less than {} mm",
                opts.min_shared_mm
            ))?;
            if m.off > MISFITS {
                return Err(format!(
                    "join: the diameters do not agree: {} of {} shared samples differ by more \
                     than {} um on the radius",
                    m.off, m.n, opts.tolerance_um
                ));
            }
            if opts.face_mm.iter().any(Option::is_none) {
                warnings.push(
                    "placed by the length alone: right only if both scans ran past the free end"
                        .into(),
                );
            }
            (o, "length")
        }
        (&[], None) => {
            return Err(
                "join: no place where the shapes of both scans fit: plain where they overlap \
                 (then give the length), or not the same part turned around"
                    .into(),
            )
        }
        (many, _) => {
            return Err(format!(
                "join: the shapes fit at {} places, for lengths of {}: give the length",
                many.len(),
                many.iter()
                    .map(|o| format!("{:.1}", span(*o)))
                    .collect::<Vec<_>>()
                    .join(", ")
            ))
        }
    };

    let shared = Stretch {
        from: a.lo().max(offset - b.hi()),
        to: a.hi().min(offset - b.lo()),
    };
    let seam_z = seam(&a, &b, offset, &shared)
        .ok_or("join: no unflagged samples of both scans side by side for the seam")?;

    // End faces in the Z of the first scan. The far one is known from its own scan or, with
    // the length, from the other face.
    let (mut front, mut back) = faces(offset);
    let mut unplaced = 0.0;
    if let Some(l) = opts.length_mm {
        match opts.face_mm {
            [Some(_), None] => back = front - l,
            [None, Some(_)] => front = back + l,
            _ => {
                let rest = l - (front - back);
                if rest > LENGTH_TOL_MM {
                    unplaced = rest;
                    warnings.push(format!(
                        "{rest:.1} mm of the part are missing, at one end or both: give the Z \
                         of an end face to see where"
                    ));
                }
            }
        }
    }
    let seen = Stretch {
        from: a.lo().min(offset - b.hi()),
        to: a.hi().max(offset - b.lo()),
    };
    // a sample stands for one bin, so a face can lie one bin beyond the last sample
    let slack = first.dz.max(second.dz);
    let hidden: Vec<Stretch> = [(back, seen.from), (seen.to, front)]
        .into_iter()
        .filter(|(from, to)| to - from > slack)
        .map(|(from, to)| Stretch { from, to })
        .collect();
    for h in &hidden {
        warnings.push(format!(
            "no scan saw z {:.1} to {:.1} mm: {:.1} mm of the part are missing",
            h.from,
            h.to,
            h.to - h.from
        ));
    }

    let diameter_difference = difference(&a, &b, offset, &shared);
    match &diameter_difference {
        None => warnings.push("no unflagged samples to compare the diameters on".into()),
        Some(d) => {
            // standard uncertainties of two readings add in squares (GUM, JCGM 100:2008, 5.1.2)
            let limit = a.median_u95(&shared).hypot(b.median_u95(&Stretch {
                from: offset - shared.to,
                to: offset - shared.from,
            }));
            let most =
                d.mean_um.abs() + d.slope_um_per_100mm.abs() * (shared.to - shared.from) / 200.0;
            if most > limit {
                warnings.push(format!(
                    "the diameters of the two scans differ by up to {most:.1} um (mean {:+.1}), more \
                     than their uncertainty of {limit:.1} um explains: slide straightness, a \
                     moved centerline, or a part marked by the jaws",
                    d.mean_um
                ));
            }
        }
    }

    let mut samples: Vec<Sample> =
        b.s.iter()
            .rev()
            .map(|s| Sample {
                z: offset - s.z,
                // the spindle angle of the second clamping says nothing about the first's
                ecc_phase: None,
                ..(*s).clone()
            })
            .filter(|s| s.z < seam_z)
            .collect();
    samples.extend(a.s.iter().filter(|s| s.z >= seam_z).map(|s| (*s).clone()));
    let mut shoulders: Vec<Shoulder> = second
        .shoulders
        .iter()
        .rev()
        .map(|s| Shoulder {
            z: offset - s.z,
            r_before: s.r_after,
            r_after: s.r_before,
        })
        .filter(|s| s.z < seam_z)
        .collect();
    shoulders.extend(first.shoulders.iter().filter(|s| s.z >= seam_z).cloned());

    let either = |x: &str, y: &str, what: &str, warnings: &mut Vec<String>| {
        if x == y {
            return x.to_string();
        }
        warnings.push(format!("the scans were made with different {what}s"));
        format!("{x} / {y}")
    };
    let calibration = either(
        &first.calibration,
        &second.calibration,
        "calibration",
        &mut warnings,
    );
    let method = either(&first.method, &second.method, "method", &mut warnings);
    if first.surface != second.surface {
        warnings.push("the scans were given different roughness: left out".into());
    }
    for (p, which) in [(first, "first"), (second, "second")] {
        warnings.extend(p.warnings.iter().map(|w| format!("{which} scan: {w}")));
    }
    let mut u95_excludes = first.u95_excludes.clone();
    for e in &second.u95_excludes {
        if !u95_excludes.contains(e) {
            u95_excludes.push(e.clone());
        }
    }
    Ok(Profile {
        format: first.format.clone(),
        units: first.units.clone(),
        axes: first.axes.clone(),
        calibration,
        method,
        dz: slack,
        source: combine_sources([first.source.as_deref(), second.source.as_deref()]),
        // each scan has its own datum Z; the term is in every sample's u95_um already
        guideway: None,
        surface: first.surface.filter(|_| first.surface == second.surface),
        u95_excludes,
        samples,
        shoulders,
        // the turn adds an uncertainty along Z that is not known: only what the first scan saw
        faces: (first.faces.iter())
            .filter(|f| f.z >= seam_z)
            .cloned()
            .collect(),
        axial: first.axial.clone(),
        extend: None,
        join: Some(Join {
            offset_mm: offset,
            found_by: found_by.into(),
            seam_z,
            shared,
            missing_mm: unplaced + hidden.iter().map(|h| h.to - h.from).sum::<f64>(),
            hidden,
            length_mm: opts.length_mm.unwrap_or(front - back),
            diameter_difference,
            clamping: [clamping(&a), clamping(&b)],
        }),
        warnings,
    })
}

/// How a profile was put together from two places of the scanner ([`extend`]).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Extend {
    /// z in the first scan = z in the second + `shift_mm`: the way between the two stops, as
    /// given, or found from the shape within [`STOP_TOL_MM`] of it.
    pub shift_mm: f64,
    /// Taken off the second scan's radii (µm): how far its centerline had moved.
    pub centerline_um: f64,
    /// Samples from this z on come from the second scan.
    pub seam_z: f64,
    /// What both scans saw.
    pub shared: Stretch,
    /// Second minus first scan, once the centerline is taken off.
    pub diameter_difference: DiameterDifference,
}

/// How well the stop is taken to repeat (mm). This module's choice.
pub const STOP_TOL_MM: f64 = 0.3;

/// Largest centerline shift taken for a pushed scanner (mm). More is a scanner that does not
/// sit on its stop, or another part. This module's choice.
pub const CENTERLINE_TOL_MM: f64 = 0.5;

/// Extend `first` with `second`: the same part in the same clamping, seen from a second place
/// of the scanner, `shift_mm` nearer to the free end.
///
/// Both scans keep the Z of the slide, so that the slide's straightness is looked up where the
/// slide stood. The scanner does not come back to the same height at its other stop, so its
/// centerline moves by an unknown amount c. On a one-edge radius that is a constant,
/// `r₂ = r₁ + c` (closed form), which the shared stretch gives. A two-edge radius does not
/// contain it.
pub fn extend(first: &Profile, second: &Profile, shift_mm: f64) -> Result<Profile, String> {
    if !shift_mm.is_finite() {
        return Err(format!("extend: bad shift {shift_mm}"));
    }
    z_counts_ok(first, second)?;
    let one_edge = |s: &Sample| s.datum == "centerline";
    let opts = JoinOptions::default();
    // Mirrored, the second scan is one of a part turned around, so the tools above fit.
    let mut turned = second.clone();
    turned.samples.reverse();
    for s in &mut turned.samples {
        s.z = -s.z;
    }
    let a = Curve::new(first, "first")?;
    let moved = |turned: &Profile, offset: f64| -> Result<f64, String> {
        let b = Curve::new(turned, "second")?;
        let w = a.shared(&b, offset);
        if w.to - w.from < opts.min_shared_mm {
            return Err(format!(
                "extend: the scans share less than {} mm",
                opts.min_shared_mm
            ));
        }
        let d: Vec<f64> = a
            .within(&w)
            .iter()
            .filter(|s| s.flags == 0 && one_edge(s))
            .filter_map(|s| {
                let (p, q, _) = b.around(offset - s.z)?;
                (one_edge(p) && one_edge(q)).then_some(b.r_clean(offset - s.z)? - s.r_mean)
            })
            .collect();
        if d.is_empty() {
            if second.samples.iter().any(one_edge) {
                return Err(
                    "extend: no unflagged one-edge samples in both scans, so the moved \
                            centerline is not known"
                        .into(),
                );
            }
            return Ok(0.0);
        }
        Ok(median(&d))
    };
    let set = |turned: &mut Profile, c: f64| {
        for s in turned.samples.iter_mut().filter(|s| one_edge(s)) {
            s.r_mean -= c;
            s.r_min -= c;
            s.r_max -= c;
        }
    };
    let c0 = moved(&turned, shift_mm)?;
    set(&mut turned, c0);
    // the stop, from the shape where there is one
    let mut shift = shift_mm;
    {
        let b = Curve::new(&turned, "second")?;
        if a.misfit(&b, shift_mm, &opts).is_some_and(|m| m.features) {
            let n = (STOP_TOL_MM / 0.005) as i32;
            shift = (-n..=n)
                .map(|k| shift_mm + f64::from(k) * 0.005)
                .map(|o| (a.area(&b, o), o))
                .min_by(|x, y| x.0.total_cmp(&y.0))
                .map_or(shift_mm, |x| x.1);
        }
    }
    let c1 = moved(&turned, shift)?;
    set(&mut turned, c1);
    let c = c0 + c1;
    if c.abs() > CENTERLINE_TOL_MM {
        return Err(format!(
            "extend: the radii differ by {:.0} um on average: the scanner does not sit on its \
             stop, or it is another part",
            1e3 * c
        ));
    }
    let b = Curve::new(&turned, "second")?;
    let m = a
        .misfit(&b, shift, &opts)
        .ok_or("extend: too few samples that both scans have")?;
    if m.off > MISFITS {
        return Err(format!(
            "extend: the shapes do not agree: {} of {} shared samples differ by more than {} um \
             on the radius",
            m.off, m.n, opts.tolerance_um
        ));
    }
    let shared = a.shared(&b, shift);
    let seam_z = seam(&a, &b, shift, &shared)
        .ok_or("extend: no unflagged samples of both scans side by side for the seam")?;
    let d = difference(&a, &b, shift, &shared).ok_or("extend: nothing to compare")?;

    let mut warnings = Vec::new();
    // standard uncertainties of two readings add in squares (GUM, JCGM 100:2008, 5.1.2)
    let limit = a.median_u95(&shared).hypot(b.median_u95(&Stretch {
        from: shift - shared.to,
        to: shift - shared.from,
    }));
    let bent = d.slope_um_per_100mm.abs() * (shared.to - shared.from) / 200.0;
    if bent > limit {
        warnings.push(format!(
            "over the shared stretch the diameters run apart by {bent:.1} um to either side, more \
             than their uncertainty of {limit:.1} um explains: slide straightness, or the scanner \
             moved during a scan"
        ));
    }
    if first.calibration != second.calibration || first.method != second.method {
        warnings.push("the scans were made with different calibrations or methods".into());
    }
    let mut samples: Vec<Sample> =
        a.s.iter()
            .filter(|s| s.z < seam_z)
            .map(|s| (*s).clone())
            .collect();
    samples.extend(
        b.s.iter()
            .rev()
            .map(|s| Sample {
                z: shift - s.z,
                ..(*s).clone()
            })
            .filter(|s| s.z >= seam_z),
    );
    let mut shoulders: Vec<Shoulder> = first
        .shoulders
        .iter()
        .filter(|s| s.z < seam_z)
        .cloned()
        .collect();
    // a shoulder is a step, and does not say which edges it was read with
    let near = |z: f64| {
        samples
            .iter()
            .min_by(|p, q| (p.z - z).abs().total_cmp(&(q.z - z).abs()))
            .is_some_and(one_edge)
    };
    shoulders.extend(
        second
            .shoulders
            .iter()
            .map(|s| {
                let (z, c) = (s.z + shift, if near(s.z + shift) { c } else { 0.0 });
                Shoulder {
                    z,
                    r_before: s.r_before - c,
                    r_after: s.r_after - c,
                }
            })
            .filter(|s| s.z >= seam_z),
    );
    for (p, which) in [(first, "first"), (second, "second")] {
        warnings.extend(p.warnings.iter().map(|w| format!("{which} scan: {w}")));
    }
    let mut out = first.clone();
    for e in &second.u95_excludes {
        if !out.u95_excludes.contains(e) {
            out.u95_excludes.push(e.clone());
        }
    }
    out.dz = first.dz.max(second.dz);
    out.source = combine_sources([first.source.as_deref(), second.source.as_deref()]);
    out.surface = first.surface.filter(|_| first.surface == second.surface);
    // each scan has its own slide position; the term is in every sample's u95_um already
    out.guideway = None;
    out.samples = samples;
    out.shoulders = shoulders;
    // the shift adds an uncertainty along Z that is not known: only what the first scan saw
    out.faces.retain(|f| f.z < seam_z);
    out.warnings = warnings;
    out.extend = Some(Extend {
        shift_mm: shift,
        centerline_um: 1e3 * c,
        seam_z,
        shared,
        diameter_difference: d,
    });
    Ok(out)
}

/// The radius curve of one scan, sorted by Z.
struct Curve<'a> {
    s: Vec<&'a Sample>,
    /// Neighbours further apart than this leave a gap.
    gap: f64,
    dz: f64,
}

struct Misfit {
    /// Samples both scans have, and how many differ by more than the tolerance.
    n: usize,
    off: usize,
    /// The shared stretch is not plain.
    features: bool,
}

impl<'a> Curve<'a> {
    fn new(p: &'a Profile, which: &str) -> Result<Self, String> {
        if p.join.is_some() || p.extend.is_some() {
            return Err(format!("join: the {which} profile is joined already"));
        }
        if !(p.dz.is_finite() && p.dz > 0.0) {
            return Err(format!("join: {which} profile: bad dz {}", p.dz));
        }
        let mut s: Vec<&Sample> = p
            .samples
            .iter()
            .filter(|s| s.z.is_finite() && s.r_mean.is_finite())
            .collect();
        if s.len() < 2 {
            return Err(format!("join: the {which} profile has no samples"));
        }
        s.sort_by(|x, y| x.z.total_cmp(&y.z));
        Ok(Curve {
            s,
            gap: 1.5 * p.dz,
            dz: p.dz,
        })
    }
    fn lo(&self) -> f64 {
        self.s[0].z
    }
    fn hi(&self) -> f64 {
        self.s[self.s.len() - 1].z
    }
    /// The samples on both sides of `z`, and how far `z` is from the first to the second.
    fn around(&self, z: f64) -> Option<(&'a Sample, &'a Sample, f64)> {
        let i = self.s.partition_point(|s| s.z < z);
        if i == 0 {
            return (self.s[0].z - z < 1e-9).then(|| (self.s[0], self.s[0], 0.0));
        }
        let (p, q) = (self.s[i - 1], *self.s.get(i)?);
        (q.z - p.z <= self.gap).then_some((p, q, (z - p.z) / (q.z - p.z)))
    }
    /// Radius at `z`, linear between neighbours; `None` outside and in gaps.
    fn r(&self, z: f64) -> Option<f64> {
        let (p, q, t) = self.around(z)?;
        Some(p.r_mean + t * (q.r_mean - p.r_mean))
    }
    /// As [`Self::r`], where both neighbours carry no flag.
    fn r_clean(&self, z: f64) -> Option<f64> {
        let (p, q, t) = self.around(z)?;
        (p.flags == 0 && q.flags == 0).then_some(p.r_mean + t * (q.r_mean - p.r_mean))
    }
    fn within(&self, w: &Stretch) -> &[&'a Sample] {
        let i = self.s.partition_point(|s| s.z < w.from);
        let j = self.s.partition_point(|s| s.z <= w.to);
        &self.s[i..j.max(i)]
    }
    fn shared(&self, b: &Curve, offset: f64) -> Stretch {
        Stretch {
            from: self.lo().max(offset - b.hi()),
            to: self.hi().min(offset - b.lo()),
        }
    }
    fn median_u95(&self, w: &Stretch) -> f64 {
        let u: Vec<f64> = self
            .within(w)
            .iter()
            .filter(|s| s.flags == 0 && s.u95_um.is_finite())
            .map(|s| s.u95_um)
            .collect();
        if u.is_empty() {
            f64::INFINITY
        } else {
            median(&u)
        }
    }

    /// How well the turned curve `b` fits at `offset`; `None` when too little is shared.
    fn misfit(&self, b: &Curve, offset: f64, opts: &JoinOptions) -> Option<Misfit> {
        let w = self.shared(b, offset);
        if w.to - w.from < opts.min_shared_mm {
            return None;
        }
        let tol = opts.tolerance_um * 1e-3;
        let step = self.dz.max(b.dz);
        let (mut n, mut off) = (0usize, 0usize);
        // plain or not is asked of both scans, where they agree: a chip in one is no feature
        let mut range = [(f64::INFINITY, f64::NEG_INFINITY); 2];
        for s in self.within(&w) {
            let Some(rb) = b.r(offset - s.z) else {
                continue;
            };
            n += 1;
            // on a shoulder the bins of the two scans lie differently: the radius has to be
            // among those within one bin
            let near = [-1.0, -0.5, 0.0, 0.5, 1.0]
                .iter()
                .filter_map(|k| b.r(offset - s.z + k * step))
                .fold((f64::INFINITY, f64::NEG_INFINITY), |m, r| {
                    (m.0.min(r), m.1.max(r))
                });
            if s.r_mean < near.0 - tol || s.r_mean > near.1 + tol {
                off += 1;
                continue;
            }
            for (x, r) in range.iter_mut().zip([s.r_mean, rb]) {
                *x = (x.0.min(r), x.1.max(r));
            }
        }
        // most of the stretch must really have samples of both scans
        if (n as f64) * self.dz < 0.5 * (w.to - w.from) {
            return None;
        }
        Some(Misfit {
            n,
            off,
            features: range.iter().all(|x| x.1 - x.0 > FEATURE_TOLERANCES * tol),
        })
    }

    /// Mean distance between the two radius curves over what they share.
    fn area(&self, b: &Curve, offset: f64) -> f64 {
        let w = self.shared(b, offset);
        let h = 0.1 * self.dz.min(b.dz);
        let (mut sum, mut n) = (0.0, 0usize);
        for i in 0..=((w.to - w.from) / h) as usize {
            let z = w.from + i as f64 * h;
            if let (Some(ra), Some(rb)) = (self.r(z), b.r(offset - z)) {
                sum += (ra - rb).abs();
                n += 1;
            }
        }
        if n == 0 {
            f64::INFINITY
        } else {
            sum / n as f64
        }
    }

    /// All offsets at which the shapes fit, each refined.
    fn offsets(&self, b: &Curve, opts: &JoinOptions) -> Vec<f64> {
        let step = 0.5 * self.dz.min(b.dz);
        let (from, to) = (self.lo() + b.lo(), self.hi() + b.hi());
        let fits: Vec<(f64, usize)> = (0..=((to - from) / step) as usize)
            .map(|i| from + i as f64 * step)
            .filter_map(|o| Some((o, self.misfit(b, o, opts)?)))
            .filter(|(_, m)| m.features && m.off <= MISFITS)
            .map(|(o, m)| (o, m.off))
            .collect();
        let best = fits.iter().map(|f| f.1).min().unwrap_or(0);
        // neighbouring offsets that fit are one place
        let mut places: Vec<(f64, f64)> = Vec::new();
        for (o, _) in fits.into_iter().filter(|f| f.1 <= best + MISFIT_MARGIN) {
            match places.last_mut() {
                Some(p) if o - p.1 <= 2.5 * step => p.1 = o,
                _ => places.push((o, o)),
            }
        }
        places
            .into_iter()
            .map(|(lo, hi)| {
                let (mut lo, mut hi) = (lo - step, hi + step);
                let mut best = lo;
                // the area has one minimum here only roughly, so look at the whole range
                // each time and close in on the best
                while hi - lo > 1e-4 {
                    let h = (hi - lo) / 20.0;
                    best = (0..=20)
                        .map(|k| lo + k as f64 * h)
                        .map(|o| (self.area(b, o), o))
                        .min_by(|x, y| x.0.total_cmp(&y.0))
                        .unwrap()
                        .1;
                    (lo, hi) = (best - 2.0 * h, best + 2.0 * h);
                }
                best
            })
            .collect()
    }
}

/// Z of the seam: between two samples of the first scan, nearest to the middle of the shared
/// stretch, with unflagged samples of both scans for 0.5 mm on either side (or, on a part
/// without such a place, one sample on either side).
fn seam(a: &Curve, b: &Curve, offset: f64, shared: &Stretch) -> Option<f64> {
    let mid = 0.5 * (shared.from + shared.to);
    let w = a.within(shared);
    [0.5, a.dz].iter().find_map(|reach| {
        let k = (reach / a.dz).round().max(1.0) as usize;
        w.windows(2 * k)
            .filter(|w| {
                w.iter()
                    .all(|s| s.flags == 0 && b.r_clean(offset - s.z).is_some())
            })
            .map(|w| 0.5 * (w[k - 1].z + w[k].z))
            .min_by(|x, y| (x - mid).abs().total_cmp(&(y - mid).abs()))
    })
}

fn difference(a: &Curve, b: &Curve, offset: f64, w: &Stretch) -> Option<DiameterDifference> {
    let d: Vec<(f64, f64)> = a
        .within(w)
        .iter()
        .filter(|s| s.flags == 0)
        .filter_map(|s| Some((s.z, 2e3 * (b.r_clean(offset - s.z)? - s.r_mean))))
        .collect();
    let n = d.len();
    if n == 0 {
        return None;
    }
    let mean = |f: &dyn Fn(&(f64, f64)) -> f64| d.iter().map(f).sum::<f64>() / n as f64;
    let (z0, mean_um) = (mean(&|x| x.0), mean(&|x| x.1));
    let zz = mean(&|x| (x.0 - z0).powi(2));
    let zd = mean(&|x| (x.0 - z0) * (x.1 - mean_um));
    Some(DiameterDifference {
        mean_um,
        max_um: d
            .iter()
            .map(|x| x.1)
            .max_by(|x, y| x.abs().total_cmp(&y.abs()))
            .unwrap(),
        slope_um_per_100mm: if zz > 0.0 { 100.0 * zd / zz } else { 0.0 },
        n,
    })
}

fn clamping(c: &Curve) -> Option<Clamping> {
    let p: Vec<(f64, f64, f64)> =
        c.s.iter()
            .filter(|s| s.flags == 0)
            .filter_map(|s| {
                let f = s.ecc_phase?;
                Some((s.z, 0.5e3 * s.runout * f.cos(), 0.5e3 * s.runout * f.sin()))
            })
            .collect();
    if p.len() < 2 {
        return None;
    }
    let zs = [p[0].0, p[p.len() - 1].0];
    let m: Vec<f64> = p.iter().flat_map(|q| [1.0, q.0 - zs[0]]).collect();
    let line = |v: Vec<f64>| lstsq(&m, &v, p.len(), 2).map(|r| (r.x[0], r.x[1]));
    let x = line(p.iter().map(|q| q.1).collect())?;
    let y = line(p.iter().map(|q| q.2).collect())?;
    let runout = |z: f64| {
        let d = z - zs[0];
        2.0 * (x.0 + x.1 * d).hypot(y.0 + y.1 * d)
    };
    Some(Clamping {
        runout_jaws_um: runout(zs[0]),
        runout_free_um: runout(zs[1]),
        tilt_um_per_100mm: 100.0 * x.1.hypot(y.1),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::profile::{excludes, flags, PROFILE_FORMAT};

    /// How a part of length `l` stands in one scan.
    struct Setup {
        /// Z of the free end face.
        face: f64,
        /// Distance from the free end over which the scan reaches, from .. to.
        seen: (f64, f64),
        /// Runout vector (µm, eccentricity) at the free face and its change per mm.
        ecc: [f64; 2],
        ecc_per_mm: [f64; 2],
        /// Added to every radius (mm): a centerline that moved.
        dr: f64,
    }

    /// Setup with a scan of `reach` mm from the free end.
    fn setup(face: f64, reach: f64) -> Setup {
        Setup {
            face,
            seen: (0.0, reach),
            ecc: [0.0; 2],
            ecc_per_mm: [0.0; 2],
            dr: 0.0,
        }
    }

    /// profile-v1 of a part whose radius at distance s from the free end is `r(s)`: each
    /// 0.1 mm bin holds the mean radius over the bin (closed form, 200 points per bin).
    fn scan(r: impl Fn(f64) -> f64, u: &Setup) -> Profile {
        let dz = 0.1;
        let (lo, hi) = (u.face - u.seen.1, u.face - u.seen.0);
        let mut samples = Vec::new();
        for k in (lo / dz).ceil() as i64..=(hi / dz).floor() as i64 {
            let z = k as f64 * dz;
            let v: Vec<f64> = (0..200)
                .map(|i| z + ((i as f64 + 0.5) / 200.0 - 0.5) * dz)
                .filter(|z| (lo..=hi).contains(z))
                .map(|z| r(u.face - z))
                .collect();
            let (min, max) = v
                .iter()
                .fold((f64::MAX, f64::MIN), |m, x| (m.0.min(*x), m.1.max(*x)));
            let e = [0, 1].map(|i| u.ecc[i] + u.ecc_per_mm[i] * (z - u.face));
            samples.push(Sample {
                z,
                r_mean: v.iter().sum::<f64>() / v.len() as f64 + u.dr,
                r_min: min,
                r_max: max,
                runout: 2e-3 * e[0].hypot(e[1]),
                n: 12,
                u95_um: 1.0,
                flags: if max - min > 0.02 {
                    flags::TRANSITION
                } else {
                    0
                },
                datum: "centerline".into(),
                ecc_phase: Some(e[1].atan2(e[0])),
                form: None,
            });
        }
        let shoulders = samples
            .windows(2)
            .filter(|w| (w[1].r_mean - w[0].r_mean).abs() > 0.02)
            .map(|w| Shoulder {
                z: 0.5 * (w[0].z + w[1].z),
                r_before: w[0].r_mean,
                r_after: w[1].r_mean,
            })
            .collect();
        Profile {
            format: PROFILE_FORMAT.into(),
            units: "mm".into(),
            axes: "ISO 841".into(),
            calibration: "cal-x".into(),
            method: "fit".into(),
            dz,
            source: Some("sim".into()),
            guideway: None,
            surface: None,
            u95_excludes: vec![excludes::SURFACE.into()],
            samples,
            shoulders,
            faces: vec![],
            axial: None,
            join: None,
            extend: None,
            warnings: vec![],
        }
    }

    const L: f64 = 171.0;
    /// Radius of the shaft of issue #191 at distance s from its front face.
    fn shaft(s: f64) -> f64 {
        if s < 40.03 {
            7.0
        } else if s < 121.07 {
            10.0
        } else {
            8.0
        }
    }
    fn turned(s: f64) -> f64 {
        shaft(L - s)
    }
    fn with_length(l: f64) -> JoinOptions {
        JoinOptions {
            length_mm: Some(l),
            ..Default::default()
        }
    }
    fn first() -> Setup {
        setup(0.0, 151.0)
    }
    fn second() -> Setup {
        setup(0.337, 151.0)
    }

    // Reference: closed form. z1 = -s and z2 = f2 - (L - s), so z1 + z2 = f2 - L.
    #[test]
    fn two_shoulders_place_the_second_scan() {
        let (p1, p2) = (scan(shaft, &first()), scan(turned, &second()));
        let p = join(&p1, &p2, &JoinOptions::default()).unwrap();
        let j = p.join.clone().unwrap();
        assert_eq!(j.found_by, "shape");
        assert!((j.offset_mm - (0.337 - L)).abs() < 0.02, "{}", j.offset_mm);
        assert!((j.length_mm - L).abs() < 0.12, "{}", j.length_mm);
        // seen twice: 151 + 151 - 171 mm, and nothing is hidden
        assert!((j.shared.to - j.shared.from - 131.0).abs() < 0.25);
        assert!(j.hidden.is_empty() && j.missing_mm == 0.0);
        // every sample away from the shoulders has the radius of the shaft
        for s in p.samples.iter().filter(|s| s.flags == 0) {
            assert!((s.r_mean - shaft(-s.z)).abs() < 1e-9, "{s:?}");
        }
        // whole, in order, without a gap or a double at the seam
        for w in p.samples.windows(2) {
            let d = w[1].z - w[0].z;
            assert!(d > 0.0 && d < 0.2, "{d}");
        }
        assert!((p.samples[0].z + L).abs() < 0.12);
        // the shoulder only the second scan could give with its sides the right way round
        let ends: Vec<_> = p
            .shoulders
            .iter()
            .map(|s| (s.r_before, s.r_after))
            .collect();
        assert_eq!(ends.first().unwrap().0, 8.0);
        assert_eq!(ends.last().unwrap().1, 7.0);
        assert!(p
            .samples
            .iter()
            .all(|s| (s.z < j.seam_z) == s.ecc_phase.is_none()));
        // and it survives the file; an ordinary profile does not mention joining
        let q = Profile::parse(&p.to_json()).unwrap();
        assert_eq!(q.samples.len(), p.samples.len());
        assert_eq!(q.join.unwrap().found_by, j.found_by);
        assert!(!p1.to_json().contains("\"join\""));
        assert!(join(&p, &p2, &JoinOptions::default()).is_err());
    }

    // Reference: closed form, as above with a cone and a groove instead of shoulders.
    #[test]
    fn a_groove_or_a_cone_places_it_too() {
        for r in [
            (|s: f64| if (90.0..91.0).contains(&s) { 9.7 } else { 10.0 }) as fn(f64) -> f64,
            |s| 10.0 + (s - 80.0).clamp(0.0, 20.0) * 2f64.to_radians().tan(),
        ] {
            let p = join(
                &scan(r, &first()),
                &scan(|s| r(L - s), &second()),
                &JoinOptions::default(),
            )
            .unwrap();
            let o = p.join.unwrap().offset_mm;
            assert!((o - (0.337 - L)).abs() < 0.02, "{o}");
        }
    }

    // Reference: closed form, offset = face1 + face2 - L.
    #[test]
    fn a_plain_shaft_needs_its_length() {
        let (p1, p2) = (scan(|_| 10.0, &first()), scan(|_| 10.0, &second()));
        let e = join(&p1, &p2, &JoinOptions::default()).unwrap_err();
        assert!(e.contains("give the length"), "{e}");
        let p = join(&p1, &p2, &with_length(L)).unwrap();
        let j = p.join.unwrap();
        assert_eq!(j.found_by, "length");
        // the last sample stands for the face: up to one bin short
        assert!((j.offset_mm - (0.337 - L)).abs() < 0.1, "{}", j.offset_mm);
        let o = JoinOptions {
            face_mm: [Some(0.0), Some(0.337)],
            ..with_length(L)
        };
        let j = join(&p1, &p2, &o).unwrap().join.unwrap();
        assert!((j.offset_mm - (0.337 - L)).abs() < 1e-9);
        // too long to share anything
        assert!(join(&p1, &p2, &with_length(300.0)).is_err());
        // another diameter is another part
        let e = join(&p1, &scan(|_| 10.1, &second()), &with_length(L)).unwrap_err();
        assert!(e.contains("do not agree"), "{e}");
    }

    // Reference: closed form. Two equal grooves 60 mm apart, one seen by each scan only:
    // the shapes fit as if they were one groove. The length tells.
    #[test]
    fn a_fit_at_the_wrong_place_is_not_taken() {
        let r = |s: f64| {
            if (40.0..41.0).contains(&s) || (100.0..101.0).contains(&s) {
                9.0
            } else {
                10.0
            }
        };
        let l = 141.0;
        let (p1, p2) = (
            scan(r, &setup(0.0, 71.0)),
            scan(|s| r(l - s), &setup(0.0, 95.0)),
        );
        // true: 25 mm shared, plain; wrong: grooves on each other, all 95 mm of the second scan
        let wrong = join(&p1, &p2, &JoinOptions::default());
        let wrong = wrong.map(|p| p.join.unwrap());
        assert!(
            wrong
                .as_ref()
                .is_ok_and(|j| (j.length_mm - 95.0).abs() < 0.3),
            "{wrong:?}"
        );
        let right = join(&p1, &p2, &with_length(l)).unwrap().join.unwrap();
        assert_eq!(right.found_by, "length");
        assert!((right.offset_mm + l).abs() < 0.2, "{}", right.offset_mm);
        // the same step on both ends, turned: it falls in one scan and rises in the other
        let one = |s: f64| if s < 30.0 { 7.0 } else { 10.0 };
        let short = scan(one, &setup(0.0, 60.0));
        assert!(join(&short, &short, &JoinOptions::default()).is_err());
        // equal teeth fit at every pitch when each scan sees only teeth
        let teeth = |s: f64| if s.rem_euclid(10.0) < 5.0 { 9.0 } else { 10.0 };
        let t = scan(teeth, &setup(0.0, 60.0));
        let e = join(&t, &t, &JoinOptions::default()).unwrap_err();
        assert!(e.contains("places"), "{e}");
    }

    // Reference: closed form. 200 mm shaft standing 180 mm out of the jaws, the scanner
    // reaches 151 mm from them: 29 mm at the free end and 20 mm in the jaws stay hidden,
    // and the other scan does not reach the outer 20 mm either: 20 mm hidden at both ends.
    #[test]
    fn what_no_scan_saw_is_marked() {
        let l = 200.0;
        let r = |s: f64| {
            if s < 70.0 {
                7.0
            } else if s < 130.0 {
                10.0
            } else {
                8.0
            }
        };
        let mut u = setup(0.0, 180.0);
        u.seen.0 = 29.0;
        let (p1, p2) = (scan(r, &u), scan(|s| r(l - s), &u));
        let faces = JoinOptions {
            face_mm: [Some(0.0); 2],
            ..Default::default()
        };
        let one = JoinOptions {
            face_mm: [None, Some(0.0)],
            ..with_length(l)
        };
        for o in [&faces, &one] {
            let p = join(&p1, &p2, o).unwrap();
            let j = p.join.unwrap();
            assert_eq!(j.found_by, "shape");
            assert!((j.length_mm - l).abs() < 0.05, "{}", j.length_mm);
            assert_eq!(j.hidden.len(), 2);
            for (h, want) in j.hidden.iter().zip([(-200.0, -180.0), (-20.0, 0.0)]) {
                assert!(
                    (h.from - want.0).abs() < 0.15 && (h.to - want.1).abs() < 0.15,
                    "{h:?}"
                );
            }
            assert!(p.warnings.iter().any(|w| w.contains("missing")));
        }
        // without a face the length still tells how much is missing
        let j = join(&p1, &p2, &with_length(l)).unwrap().join.unwrap();
        assert!((j.missing_mm - 40.0).abs() < 0.25, "{}", j.missing_mm);
        assert!(j.hidden.is_empty());
        // a part cannot be shorter than what was seen of it
        assert!(join(&p1, &p2, &with_length(150.0)).is_err());
    }

    // Reference: closed form. A radius offset of 3 um is 6 um on the diameter. An axis
    // 10 um off at the free end and tilted by 0.1 um/mm runs out by 2e = 20 um there and
    // 20 + 2*0.1*151 = 50.2 um at the jaws (z = -151 mm).
    #[test]
    fn the_second_clamping_is_judged() {
        let mut u = second();
        u.dr = 0.003;
        u.ecc = [0.0, 10.0];
        u.ecc_per_mm = [0.0, -0.1];
        let p = join(
            &scan(shaft, &first()),
            &scan(turned, &u),
            &JoinOptions::default(),
        )
        .unwrap();
        let j = p.join.unwrap();
        let d = j.diameter_difference.unwrap();
        assert!(
            (d.mean_um - 6.0).abs() < 1e-6 && (d.max_um - 6.0).abs() < 1e-6,
            "{d:?}"
        );
        assert!(d.slope_um_per_100mm.abs() < 1e-6 && d.n > 1200);
        assert!((j.offset_mm - (0.337 - L)).abs() < 0.02);
        // 6 um against sqrt(1 + 1) um
        assert!(
            p.warnings.iter().any(|w| w.contains("mean +6.0")),
            "{:?}",
            p.warnings
        );
        let c = j.clamping[1].unwrap();
        assert!((c.tilt_um_per_100mm - 10.0).abs() < 1e-6, "{c:?}");
        assert!((c.runout_free_um - 20.0).abs() < 0.1, "{c:?}");
        assert!((c.runout_jaws_um - 50.2).abs() < 0.1, "{c:?}");
        assert!(j.clamping[0].unwrap().runout_jaws_um < 1e-9);
    }

    /// Steps of a 201 mm shaft, by the distance from its free end.
    fn long_shaft(s: f64) -> f64 {
        match s {
            s if s < 25.0 => 7.0,
            s if s < 70.0 => 10.0,
            _ => 12.0,
        }
    }

    /// The same part from both places: the back one sees the 150 mm next to the jaws.
    fn two_places(r: impl Fn(f64) -> f64 + Copy, c: f64, stop: f64) -> [Profile; 2] {
        let mut back = setup(200.0, 200.0);
        back.seen = (50.0, 200.0);
        let mut front = setup(200.0 - 49.5 - stop, 90.0);
        front.dr = c;
        [scan(r, &back), scan(r, &front)]
    }

    #[test]
    fn extended_profile_is_the_part_whatever_the_centerline() {
        // Reference: closed form. A constant c on every one-edge radius of the second scan and
        // a stop that is 0.12 mm off are both found from what the scans share.
        let [a, b] = two_places(long_shaft, 0.035, 0.12);
        let p = extend(&a, &b, 49.5).unwrap();
        let e = p.extend.as_ref().unwrap();
        assert!((e.centerline_um - 35.0).abs() < 0.01, "{e:?}");
        assert!((e.shift_mm - 49.62).abs() < 0.011, "{e:?}");
        assert!((e.shared.from - 110.0).abs() < 0.2 && (e.shared.to - 150.0).abs() < 0.2);
        assert!(p.samples.windows(2).all(|w| w[1].z > w[0].z));
        assert!(p.samples[0].z < 0.1 && p.samples.last().unwrap().z > 199.8);
        for s in p.samples.iter().filter(|s| s.flags == 0) {
            let at = 200.0 - s.z;
            if (at - 25.0).abs() > 0.2 && (at - 70.0).abs() > 0.2 {
                assert!((s.r_mean - long_shaft(at)).abs() < 1e-6, "{s:?}");
            }
        }
        assert!(p.warnings.is_empty(), "{:?}", p.warnings);
        let again = Profile::parse(&p.to_json()).unwrap();
        assert_eq!(again.extend, p.extend);
    }

    #[test]
    fn plain_shaft_is_extended_by_the_stop() {
        // Reference: closed form. A plain shaft shows no place, so the given way counts.
        let [a, b] = two_places(|_| 10.0, -0.02, 0.0);
        let p = extend(&a, &b, 49.5).unwrap();
        let e = p.extend.as_ref().unwrap();
        assert_eq!(e.shift_mm, 49.5);
        assert!((e.centerline_um + 20.0).abs() < 1e-6);
        assert!(p.samples.iter().all(|s| (s.r_mean - 10.0).abs() < 1e-9));
    }

    #[test]
    fn two_edge_radii_are_not_shifted() {
        // Reference: closed form. (X_top - X_bot) / 2 does not contain the centerline.
        let [mut a, mut b] = two_places(|_| 3.0, 0.0, 0.0);
        for s in a.samples.iter_mut().chain(&mut b.samples) {
            s.datum = "two-edge".into();
        }
        let p = extend(&a, &b, 49.5).unwrap();
        assert_eq!(p.extend.unwrap().centerline_um, 0.0);
    }

    #[test]
    fn what_does_not_fit_is_refused() {
        // Reference: definition: both must be scans of one part, from the two stops.
        let [a, b] = two_places(long_shaft, 0.0, 0.0);
        assert!(extend(&a, &b, 20.0).is_err());
        assert!(extend(&a, &b, 120.0).unwrap_err().contains("share less"));
        let [_, off] = two_places(long_shaft, 0.8, 0.0);
        assert!(extend(&a, &off, 49.5).unwrap_err().contains("stop"));
        let done = extend(&a, &b, 49.5).unwrap();
        assert!(extend(&done, &b, 49.5).unwrap_err().contains("already"));
        // docs/formats/edges-v1.md, flag 128: lost Z counts
        let mut bad = b.clone();
        bad.samples[7].flags |= flags::Z_INVALID;
        assert!(extend(&a, &bad, 49.5)
            .unwrap_err()
            .contains("lost or added"));
    }

    #[test]
    fn a_scan_with_lost_z_counts_is_not_joined() {
        // Reference: docs/formats/edges-v1.md, flag 128.
        let good = scan(|_| 10.0, &setup(0.0, 60.0));
        let mut bad = good.clone();
        bad.samples[7].flags |= flags::Z_INVALID;
        let e = join(&good, &bad, &JoinOptions::default()).unwrap_err();
        assert!(e.contains("lost or added in the second scan"), "{e}");
    }
}
