//! End-to-end tests of the `intuiscan` binary on synthetic raw-v1 captures.
//!
//! The synthetic sensor is the closed-form pixel-integrated Gaussian-blurred edge
//! (Abramowitz & Stegun 7.1; the pixel integral of Φ is G(x) = xΦ(x) + φ(x)) through a
//! known nonlinear head map x_h(u) = k·(u−u_ref)·(1 + κ ũ²). Everything the estimator
//! must find is therefore known in closed form by construction.

use intuiscan_acq::capture_io::{read_capture, write_capture};
use intuiscan_core::calib::Calibration;
use intuiscan_core::edge::Method;
use intuiscan_core::edges_io;
use intuiscan_core::math::{norm_cdf_integral as g, SplitMix64};
use intuiscan_core::profile::Profile;
use intuiscan_core::raw::{AuxRow, Capture, Meta, Source};
use std::path::{Path, PathBuf};
use std::process::Command;

const N: usize = 3648;
const K: f64 = 0.016; // mm per px at the optical centre
const KAPPA: f64 = 0.01; // cubic distortion
const XC: f64 = -12.0; // spindle axis in head coordinates (mm)
const SIGMA_PX: f64 = 1.6; // ESF σ
const LEVEL: f64 = 2500.0; // open-beam counts
const OB: f64 = 3900.0;
const READ_NOISE: f64 = 3.0;

fn u_ref() -> f64 {
    (N as f64 - 1.0) / 2.0
}
fn xh_of_u(u: f64) -> f64 {
    let t = (u - u_ref()) / (N as f64 / 2.0);
    K * (u - u_ref()) * (1.0 + KAPPA * t * t)
}
fn u_of_xh(x: f64) -> f64 {
    let mut u = u_ref() + x / K;
    for _ in 0..50 {
        let d = (xh_of_u(u + 1e-4) - xh_of_u(u - 1e-4)) / 2e-4;
        u -= (xh_of_u(u) - x) / d;
    }
    u
}

fn tmp(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("intuiscan_e2e_{}_{tag}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn meta(kind: &str) -> Meta {
    let mut m = Meta::tcd1304(Source::Sim);
    m.kind = kind.into();
    m.z_um_per_count = Some(1.0);
    m.theta_counts_per_rev = Some(4096.0);
    m
}

fn flat_level(k: usize) -> f64 {
    let t = (k as f64 - u_ref()) / (N as f64 / 2.0);
    LEVEL * (1.0 - 0.2 * t * t) // vignetting, removed by the flat field
}

fn raw_frame(l: impl Fn(usize) -> f64, rng: &mut SplitMix64) -> Vec<u16> {
    let mut f = vec![OB as u16; 3694];
    for v in f.iter_mut().take(28).skip(16) {
        *v = (OB + READ_NOISE * rng.normal()).round() as u16;
    }
    for k in 0..N {
        f[32 + k] = (OB - l(k) - READ_NOISE * rng.normal())
            .round()
            .clamp(0.0, 4095.0) as u16;
    }
    f
}

fn ref_capture(kind: &str, level: bool, n: usize, seed: u64) -> Capture {
    let mut rng = SplitMix64(seed);
    let frames = (0..n)
        .map(|_| raw_frame(|k| if level { flat_level(k) } else { 0.0 }, &mut rng))
        .collect();
    let aux = (0..n)
        .map(|i| AuxRow {
            frame: i as u64,
            t_us: i as f64 * 8000.0,
            temp_head_c: 21.0,
            temp_lens_c: 21.0,
            ..Default::default()
        })
        .collect();
    Capture {
        meta: meta(kind),
        frames,
        aux,
    }
}

/// Shadow of a rod of radius `r` centred at head coordinate `xc` (both edges), plus an
/// optional single top edge when the bottom edge is outside the field (`r` huge).
/// Transmittance of pixel k = 1 − shadow, pixel-integrated, Gaussian-blurred.
fn shadow_t(k: usize, u1: f64, u2: f64) -> f64 {
    let k = k as f64;
    let s = SIGMA_PX;
    let band = |u: f64| s * (g((k + 0.5 - u) / s) - g((k - 0.5 - u) / s));
    1.0 - (band(u1) - band(u2))
}

/// One capture of a rotating rod: radius/offset per frame from `profile(i)`.
#[allow(clippy::too_many_arguments)]
fn rod_capture(
    n: usize,
    rev: f64,
    ecc: f64,
    phase: f64,
    seed: u64,
    profile: impl Fn(usize) -> (f64, f64, f64),
    artifact: Option<&str>,
) -> Capture {
    let mut rng = SplitMix64(seed);
    let mut frames = Vec::new();
    let mut aux = Vec::new();
    for i in 0..n {
        let counts = ((i as f64 * 4096.0 * rev / n as f64).round() as i64).rem_euclid(4096);
        let th = counts as f64 / 4096.0 * std::f64::consts::TAU;
        let (z, r, off) = profile(i);
        let x0 = XC + off + ecc * (th - phase).cos();
        let u_lo = u_of_xh(x0 - r);
        let u_hi = u_of_xh(x0 + r);
        frames.push(raw_frame(
            |k| flat_level(k) * shadow_t(k, u_lo, u_hi),
            &mut rng,
        ));
        aux.push(AuxRow {
            frame: i as u64,
            t_us: i as f64 * 8000.0,
            z_counts: (z * 1000.0).round() as i64,
            theta_counts: counts,
            exposure_us: 1000.0,
            led_ma: 350.0,
            temp_head_c: 21.0,
            temp_lens_c: 21.0,
            flags: 0,
        });
    }
    let mut m = meta("measure");
    m.artifact_id = artifact.map(String::from);
    m.dark_capture = Some("../dark".into());
    m.flat_capture = Some("../flat".into());
    Capture {
        meta: m,
        frames,
        aux,
    }
}

fn bin() -> Command {
    Command::new(env!("CARGO_BIN_EXE_intuiscan"))
}

fn run(args: &[&str]) -> (bool, String) {
    let o = bin().args(args).output().unwrap();
    let s = format!(
        "{}{}",
        String::from_utf8_lossy(&o.stdout),
        String::from_utf8_lossy(&o.stderr)
    );
    (o.status.success(), s)
}

fn s(p: &Path) -> &str {
    p.to_str().unwrap()
}

struct World {
    root: PathBuf,
    calib: PathBuf,
}

/// Certified pins (DIN 2269 style gauge pins): (id, diameter mm, centre offset mm).
const PINS: [(&str, f64, f64); 9] = [
    ("p3", 3.0, 0.0),
    ("p8", 8.0, 0.0),
    ("p14", 14.0, 0.0),
    ("p20", 20.0, 0.0),
    ("p26", 26.0, 0.0),
    ("p6a", 6.0, 10.0),
    ("p6b", 6.0, 18.0),
    ("p6c", 6.0, 26.0),
    ("p6d", 6.0, 33.0),
];

/// Build dark, flat and calibration captures, run `intuiscan calibrate`.
fn world(tag: &str) -> World {
    let root = tmp(tag);
    write_capture(&root.join("dark"), &ref_capture("dark", false, 40, 1)).unwrap();
    write_capture(&root.join("flat"), &ref_capture("flat", true, 40, 2)).unwrap();
    let pins = PINS;
    let mut arts = Vec::new();
    for (i, (id, d, off)) in pins.iter().enumerate() {
        let mut cap = rod_capture(
            240,
            6.0,
            0.02,
            0.7 + i as f64,
            100 + i as u64,
            |_| (0.0, d / 2.0, *off),
            Some(id),
        );
        cap.meta.dark_capture = Some("../../dark".into());
        cap.meta.flat_capture = Some("../../flat".into());
        write_capture(&root.join("cal").join(id), &cap).unwrap();
        arts.push(format!(r#"{{"id":"{id}","kind":"pin","diameter_mm":{d},"u_diameter_um":0.5,"center_x_mm":{off},"certificate":"synthetic"}}"#));
    }
    let art = root.join("artifacts.json");
    std::fs::write(
        &art,
        format!(
            r#"{{"format":"intuiscan-artifacts-v1","artifacts":[{}]}}"#,
            arts.join(",")
        ),
    )
    .unwrap();
    let calib = root.join("calib.json");
    let dirs: Vec<String> = pins
        .iter()
        .map(|p| s(&root.join("cal").join(p.0)).to_string())
        .collect();
    let mut args: Vec<&str> = vec!["calibrate"];
    args.extend(dirs.iter().map(|x| x.as_str()));
    args.extend([
        "--artifacts",
        s(&art),
        "--out",
        s(&calib),
        "--created",
        "2026-12-20T00:00:00Z",
    ]);
    let (ok, out) = run(&args);
    assert!(ok, "calibrate failed:\n{out}");
    eprintln!("{out}");
    World { root, calib }
}

#[test]
fn calibrate_then_measure_unseen_pin_and_shaft() {
    // Reference: closed-form construction. The synthetic pins have certified diameter D
    // and the shaft a known radius; the head map is x_h(u) = k(u-u_ref)(1+κũ²) (cubic
    // distortion) and the axis sits at X_c = -12 mm. After calibration on 9 pins the
    // frozen map must reproduce the unseen radii (calibration recovering a known
    // closed-form distortion; GUM JCGM 100:2008 for the combination of uncertainties).
    let w = world("full");
    let cal = Calibration::parse(&std::fs::read_to_string(&w.calib).unwrap()).unwrap();
    assert_eq!(cal.format, "intuiscan-calib-v1");
    let fit = cal.maps.get("fit").expect("fit map");
    // Centerline: X_c is the axis position in head coordinates, fitted from both edges.
    assert!(
        (fit.x_c_mm - XC).abs() < 0.01,
        "x_c {} vs {}",
        fit.x_c_mm,
        XC
    );

    // Unseen stepped shaft: R = 24 mm for z in [-20,-10), R = 18 mm for [-10,0], single
    // top edge in view (bottom edge is outside the field), eccentricity 0.03 mm.
    let n = 3000;
    let shaft = rod_capture(
        n,
        40.0,
        0.03,
        1.1,
        7,
        |i| {
            let z = -20.0 + 20.0 * i as f64 / n as f64;
            (z, if z < -10.0 { 24.0 } else { 18.0 }, 0.0)
        },
        None,
    );
    write_capture(&w.root.join("shaft"), &shaft).unwrap();
    let edges = w.root.join("edges.csv");
    let (ok, out) = run(&[
        "replay",
        s(&w.root.join("shaft")),
        "--calib",
        s(&w.calib),
        "--out",
        s(&edges),
    ]);
    assert!(ok, "{out}");
    let rows = edges_io::parse(&std::fs::read_to_string(&edges).unwrap()).unwrap();
    assert!(rows.len() >= n);
    let prof = w.root.join("profile.json");
    let (ok, out) = run(&[
        "profile",
        s(&edges),
        "--calib",
        s(&w.calib),
        "--out",
        s(&prof),
        "--dz",
        "0.5",
        "--guideway",
        "10/300",
    ]);
    assert!(ok, "{out}");
    let p = Profile::parse(&std::fs::read_to_string(&prof).unwrap()).unwrap();
    // The synthetic frames say `"source": "sim"` (raw-v1): so must every file made from
    // them (issue #84). The pins stood at z = 0, the datum of the slide term (#83).
    assert_eq!(cal.source, Source::Sim);
    assert_eq!(p.source, Source::Sim);
    assert_eq!(p.guideway.unwrap().datum_z_mm, 0.0);
    let clean: Vec<_> = p.samples.iter().filter(|x| x.flags == 0).collect();
    assert!(clean[0].u95_um > clean[clean.len() - 1].u95_um + 2.0);
    assert!(!p.samples.is_empty());
    let mut worst: f64 = 0.0;
    let mut n_clean = 0;
    for smp in &p.samples {
        if smp.flags != 0 {
            continue;
        }
        n_clean += 1;
        let truth = if smp.z < -10.0 { 24.0 } else { 18.0 };
        worst = worst.max((smp.r_mean - truth).abs());
        // Run-out of a pure eccentricity e is 2e (ISO 1101 total run-out of a circle).
        assert!(
            (smp.runout - 0.06).abs() < 0.01,
            "runout {} at z {}",
            smp.runout,
            smp.z
        );
    }
    eprintln!(
        "shaft: {} clean bins of {}, worst |r - R| = {:.2} um",
        n_clean,
        p.samples.len(),
        worst * 1000.0
    );
    for smp in p.samples.iter().filter(|x| x.flags != 0) {
        eprintln!("flagged z {} flags {}", smp.z, smp.flags);
        assert!(
            smp.flags == 1 || (smp.z + 10.0).abs() < 1.1 || smp.z < -19.7 || smp.z > -0.3,
            "unexpected flag at z {}: {}",
            smp.z,
            smp.flags
        );
    }
    assert!(worst < 0.003, "radius error {} mm", worst);
    // The step at z = -10 is found.
    assert!(
        p.shoulders.iter().any(|s| (s.z + 10.0).abs() < 0.6),
        "{:?}",
        p.shoulders
    );
    let _ = std::fs::remove_dir_all(&w.root);
}

#[test]
fn threshold_method_is_selectable_and_biased_by_construction_only_slightly() {
    // Reference: same closed-form scene; the 50 % threshold on a symmetric Gaussian ESF
    // sampled at 1 px is unbiased to O(10 mpx) (ISO 12233:2017 edge-position idea).
    let w = world("thr");
    let pin = rod_capture(120, 4.0, 0.0, 0.0, 9, |_| (0.0, 2.5, 0.0), None);
    write_capture(&w.root.join("pin"), &pin).unwrap();
    let edges = w.root.join("e_thr.csv");
    let (ok, out) = run(&[
        "replay",
        s(&w.root.join("pin")),
        "--calib",
        s(&w.calib),
        "--out",
        s(&edges),
        "--method",
        "thr",
    ]);
    assert!(ok, "{out}");
    let rows = edges_io::parse(&std::fs::read_to_string(&edges).unwrap()).unwrap();
    assert!(rows.iter().all(|r| r.method == Method::Thr));
    // Diameter = x_top − x_bot per frame.
    let mut d = Vec::new();
    for pair in rows.chunks(2) {
        if pair.len() == 2 && pair[0].frame == pair[1].frame {
            d.push((pair[0].x_mm - pair[1].x_mm).abs());
        }
    }
    let mean = d.iter().sum::<f64>() / d.len() as f64;
    assert!((mean - 5.0).abs() < 0.005, "thr diameter {mean}");
    let _ = std::fs::remove_dir_all(&w.root);
}

#[test]
fn truth_json_is_never_read() {
    // Reference: docs/formats/raw-v1.md ("truth.json ... the estimator must never open
    // it"). Output with a booby-trapped truth.json (a directory, which makes any read
    // fail, plus garbage in a sibling capture) must equal output without it, and the
    // sources must not name the file in code.
    let root = tmp("truth");
    let cap = rod_capture(30, 2.0, 0.0, 0.0, 3, |_| (0.0, 3.0, 0.0), None);
    let mut cap = cap;
    cap.meta.dark_capture = None;
    cap.meta.flat_capture = None;
    write_capture(&root.join("a"), &cap).unwrap();
    write_capture(&root.join("b"), &cap).unwrap();
    std::fs::create_dir(root.join("b").join("truth.json")).unwrap();
    std::fs::write(
        root.join("a").join("truth.json"),
        b"\xff\xfe not json at all",
    )
    .unwrap();
    let (oka, _) = run(&[
        "replay",
        s(&root.join("a")),
        "--out",
        s(&root.join("a.csv")),
    ]);
    let (okb, _) = run(&[
        "replay",
        s(&root.join("b")),
        "--out",
        s(&root.join("b.csv")),
    ]);
    assert!(oka && okb);
    assert_eq!(
        std::fs::read(root.join("a.csv")).unwrap(),
        std::fs::read(root.join("b.csv")).unwrap()
    );
    let (ok, out) = run(&["info", s(&root.join("b"))]);
    assert!(ok, "{out}");
    // Source scan: no non-comment line of the runtime sources mentions truth.json.
    let here = Path::new(env!("CARGO_MANIFEST_DIR"));
    for rel in [
        "src/main.rs",
        "../intuiscan-acq/src/lib.rs",
        "../intuiscan-acq/src/capture_io.rs",
        "../intuiscan-acq/src/scanner.rs",
        "../intuiscan-core/src/raw.rs",
        "../intuiscan-core/src/pipeline.rs",
    ] {
        let t = std::fs::read_to_string(here.join(rel)).unwrap();
        for l in t.lines().take_while(|l| !l.contains("#[cfg(test)]")) {
            let c = l.trim_start();
            if !c.starts_with("//") && !c.starts_with("///") && !c.starts_with("//!") {
                assert!(!l.contains("truth"), "{rel}: {l}");
            }
        }
    }
    let _ = std::fs::remove_dir_all(&root);
}

#[test]
fn capture_round_trip_via_read_capture() {
    // Reference: docs/formats/raw-v1.md.
    let root = tmp("rt");
    let cap = ref_capture("flat", true, 3, 5);
    write_capture(&root.join("c"), &cap).unwrap();
    let (back, w) = read_capture(&root.join("c")).unwrap();
    assert!(w.is_empty());
    assert_eq!(back.frames, cap.frames);
    let (ok, out) = run(&["info", s(&root.join("c"))]);
    assert!(ok && out.contains("3 x 3694"), "{out}");
    let _ = std::fs::remove_dir_all(&root);
}

#[test]
fn usage_errors_exit_nonzero() {
    let (ok, _) = run(&["replay"]);
    assert!(!ok);
    let (ok, out) = run(&["help"]);
    assert!(ok && out.contains("calibrate"));
}

/// Predicted centerline temperature coefficient of the head on X (mm/K):
/// docs/sim/report.md §8 (model −3.2 µm/K, −6.4 µm/K on D).
const K_THERMAL: f64 = -3.2e-3;

/// A pin capture with the head at `dT` above the 21 °C of the calibration: the head's
/// view of the axis moves by K_THERMAL·dT (closed-form drift model).
fn warm_pin(root: &Path, name: &str, d: f64, dt: f64, seed: u64) -> PathBuf {
    let mut cap = rod_capture(
        120,
        3.0,
        0.0,
        0.0,
        seed,
        |_| (0.0, d / 2.0, K_THERMAL * dt),
        None,
    );
    for a in cap.aux.iter_mut() {
        a.temp_head_c = 21.0 + dt;
    }
    cap.meta.dark_capture = Some("../../dark".into());
    cap.meta.flat_capture = Some("../../flat".into());
    let dir = root.join("t").join(name);
    write_capture(&dir, &cap).unwrap();
    dir
}

/// Mean calibrated X of the top (largest X) edge over the frames of a replay.
fn mean_top_x(root: &Path, cap: &Path, calib: &Path, extra: &[&str]) -> f64 {
    let out_csv = root.join(format!(
        "{}.csv",
        cap.file_name().unwrap().to_string_lossy()
    ));
    let mut args = vec!["replay", s(cap), "--calib", s(calib), "--out", s(&out_csv)];
    args.extend_from_slice(extra);
    let (ok, out) = run(&args);
    assert!(ok, "{out}");
    let rows = edges_io::parse(&std::fs::read_to_string(&out_csv).unwrap()).unwrap();
    let mut top = std::collections::BTreeMap::<u64, f64>::new();
    for r in rows.iter().filter(|r| r.flags == 0) {
        let e = top.entry(r.frame).or_insert(f64::NEG_INFINITY);
        *e = e.max(r.x_mm);
    }
    top.values().sum::<f64>() / top.len() as f64
}

#[test]
fn thermal_step_and_rezero_remove_head_temperature_drift() {
    // Reference: closed-form drift model. The head's view of the spindle axis moves by
    // k = −3.2 µm/K (docs/sim/report.md §8, issue #7). A thermal step on a Ø4.5 datum pin
    // (both edges in view, +0 and +2 K) must recover k, and an unseen Ø14 pin read at
    // −1…+3 K must then be within 0.3 µm of its radius (k·dT = −4.8 µm at +1.5 K
    // without the term).
    // Re-zero on the datum pin at the same temperature must do the same with no
    // thermal term.
    let w = world("thermal");
    let d0 = warm_pin(&w.root, "datum0", 4.5, 0.0, 300);
    let d2 = warm_pin(&w.root, "datum2", 4.5, 2.0, 301);
    let calt = w.root.join("calib-thermal.json");
    let dirs: Vec<String> = PINS
        .iter()
        .map(|p| s(&w.root.join("cal").join(p.0)).to_string())
        .collect();
    let thermal = format!("{},{}", s(&d0), s(&d2));
    let mut args: Vec<&str> = vec!["calibrate"];
    args.extend(dirs.iter().map(|x| x.as_str()));
    let art = w.root.join("artifacts.json");
    args.extend([
        "--artifacts",
        s(&art),
        "--out",
        s(&calt),
        "--created",
        "2026-12-20T00:00:00Z",
        "--thermal",
        &thermal,
    ]);
    let (ok, out) = run(&args);
    assert!(ok, "{out}");
    let cal = Calibration::parse(&std::fs::read_to_string(&calt).unwrap()).unwrap();
    let th = cal.thermal.as_ref().expect("thermal term");
    let k = th.coeffs["fit"].k_mm_per_k;
    assert!((k - K_THERMAL).abs() < 0.05e-3, "k {k} mm/K");
    assert!((th.temp_ref_head_c - 21.0).abs() < 1e-9);

    for (i, dt) in [-1.0, 0.5, 1.5, 3.0].into_iter().enumerate() {
        let unseen = warm_pin(&w.root, &format!("p14_{i}"), 14.0, dt, 302 + i as u64);
        let plain = mean_top_x(&w.root, &unseen, &w.calib, &[]) - 7.0;
        let corr = mean_top_x(&w.root, &unseen, &calt, &[]) - 7.0;
        let datum = warm_pin(&w.root, &format!("datum_{i}"), 4.5, dt, 310 + i as u64);
        let rez = mean_top_x(&w.root, &unseen, &w.calib, &["--rezero", s(&datum)]) - 7.0;
        eprintln!(
            "thermal: dT {dt} K, k {:.3} um/K; X error: plain {:.3} um, thermal {:.3} um, re-zero {:.3} um",
            k * 1e3,
            plain * 1e3,
            corr * 1e3,
            rez * 1e3
        );
        assert!((plain - K_THERMAL * dt).abs() < 0.3e-3, "plain {plain}");
        assert!(corr.abs() < 0.3e-3, "thermal {corr}");
        assert!(rez.abs() < 0.3e-3, "re-zero {rez}");
    }
    let _ = std::fs::remove_dir_all(&w.root);
}

#[test]
fn ptc_command_recovers_the_full_well_of_a_synthetic_sensor() {
    // Reference: EMVA 1288 linear camera model; gain and full well are the inputs of the
    // synthetic sensor (0.01 counts per electron, 60 000 e⁻).
    const K: f64 = 0.01;
    const FULL: f64 = 60_000.0;
    let root = tmp("ptc");
    let mut rng = SplitMix64(77);
    let mut write = |name: &str, kind: &str, frac: f64, n: usize| {
        let e_mean = frac * FULL;
        let frames = (0..n)
            .map(|_| {
                (0..3694)
                    .map(|i| {
                        let lit = (32..3680).contains(&i);
                        let e = rng.poisson(if lit { e_mean } else { 0.0 }).min(FULL);
                        (3100.0 - K * (e + 100.0 * rng.normal())).round() as u16
                    })
                    .collect()
            })
            .collect();
        let aux = (0..n)
            .map(|i| AuxRow {
                frame: i as u64,
                exposure_us: 400.0 * frac.max(0.1),
                ..Default::default()
            })
            .collect();
        let cap = Capture {
            meta: meta(kind),
            frames,
            aux,
        };
        write_capture(&root.join(name), &cap).unwrap();
        root.join(name).to_str().unwrap().to_string()
    };
    let dark = write("dark", "dark", 0.0, 40);
    let flats: Vec<String> = [0.1, 0.2, 0.4, 0.6, 0.8, 0.95, 1.2]
        .iter()
        .map(|f| write(&format!("flat{f}"), "flat", *f, 20))
        .collect();
    let out = root.join("ptc.json");
    let mut args = vec!["ptc"];
    args.extend(flats.iter().map(String::as_str));
    args.extend(["--dark", &dark, "--out", s(&out)]);
    let (ok, log) = run(&args);
    assert!(ok, "{log}");
    let j: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&out).unwrap()).unwrap();
    let f = |k: &str| j[k].as_f64().unwrap();
    assert!((f("gain_dn_per_e") / K - 1.0).abs() < 0.03, "{j}");
    assert!((f("full_well_e") / FULL - 1.0).abs() < 0.08, "{j}");
    assert_eq!(j["saturated"], true);
    // A measurement capture is not a flat: refused instead of evaluated.
    args[1] = &dark;
    assert!(!run(&args).0);
    let _ = std::fs::remove_dir_all(&root);
}

/// One revolution (125 frames) of a surface `r(θ)` on an axis displaced by `off`.
fn ring(root: &Path, name: &str, z: f64, off: f64, seed: u64, r: impl Fn(f64) -> f64) -> String {
    let mut cap = rod_capture(
        125,
        1.0,
        0.0,
        0.0,
        seed,
        |i| {
            let th = (i as f64 * 4096.0 / 125.0).round() / 4096.0 * std::f64::consts::TAU;
            (z, r(th), off)
        },
        None,
    );
    cap.meta.dark_capture = Some("../../dark".into());
    cap.meta.flat_capture = Some("../../flat".into());
    let dir = root.join("t").join(name);
    write_capture(&dir, &cap).unwrap();
    s(&dir).to_string()
}

#[test]
fn the_chuck_band_carries_the_axis_through_drift_and_a_chuck_change() {
    // Reference: closed form (docs/optics/reference-ring.md §1, §3b, §4): every reading is
    // X_c + R(θ), so a part read while the axis stands `off` away is right again once
    // X_band(θ) − R_band(θ) is taken off. Limits 2 µm (runout, jump) from the same document.
    let w = world("reference");
    let (root, cal) = (&w.root, s(&w.calib));
    let flange = |t: f64| 13.0 + 0.004 * (t - 0.4).cos();
    let band = |t: f64| 14.0 + 0.015 * (t + 1.1).cos() + 0.002 * (2.0 * t).cos();
    let new = |t: f64| 14.05 + 0.009 * (t - 2.0).cos();
    let rf = root.join("ref.json");
    let rf = s(&rf);
    let ok = |args: &[&str]| {
        let (ok, out) = run(args);
        assert!(ok, "{out}");
        out
    };
    // the flange once, against a pin on an axis that has moved 6 µm since the calibration
    let pin = ring(root, "pin", -60.0, 0.006, 400, |_| 2.25);
    let f0 = ring(root, "f0", -62.0, 0.006, 401, flange);
    ok(&[
        "reference",
        "flange",
        &f0,
        "--pin",
        &pin,
        "--calib",
        cal,
        "--out",
        rf,
    ]);
    // the band from the flange, the axis 11 µm away by now
    let f1 = ring(root, "f1", -62.0, 0.011, 402, flange);
    let b1 = ring(root, "b1", 2.0, 0.011, 403, band);
    ok(&[
        "reference",
        "band",
        &b1,
        "--flange",
        &f1,
        "--ref",
        rf,
        "--calib",
        cal,
        "--out",
        rf,
    ]);
    // scan: the axis goes from 12 to 12.6 µm
    let b2 = ring(root, "b2", 2.0, 0.0120, 404, band);
    let part = ring(root, "part", 40.0, 0.0123, 405, |_| 7.0);
    let b3 = ring(root, "b3", 2.0, 0.0126, 406, band);
    let e = root.join("e.csv");
    let e = s(&e);
    let mean = |e: &str| {
        let t = std::fs::read_to_string(e).unwrap();
        let v: Vec<f64> = edges_io::parse(&t)
            .unwrap()
            .iter()
            .filter(|r| r.flags == 0 && r.x_mm > 0.0)
            .map(|r| r.x_mm)
            .collect();
        (
            v.iter().sum::<f64>() / v.len() as f64,
            edges_io::parse_info(&t).unwrap(),
        )
    };
    ok(&["replay", &part, "--calib", cal, "--out", e]);
    assert!((mean(e).0 - 7.0123).abs() < 0.4e-3, "{:?}", mean(e));
    let with = ["replay", &part, "--calib", cal, "--ref", rf, "--out", e];
    ok(&[&with[..], &["--band", &b2, "--band-after", &b3]].concat());
    let (x, info) = mean(e);
    assert!((x - 7.0).abs() < 0.3e-3, "{x}");
    assert!((info.datum_drift_um.unwrap() - 0.6).abs() < 0.3);
    assert!(info.datum_invalid.is_none(), "{info:?}");
    assert!((info.datum_z_mm.unwrap() - 2.0).abs() < 1e-6);
    // the same from the ring behind the chuck alone (issue #150)
    let f2 = ring(root, "f2", -62.0, 0.0121, 409, flange);
    let f3 = ring(root, "f3", -62.0, 0.0125, 410, flange);
    ok(&[&with[..], &["--flange", &f2, "--flange-after", &f3]].concat());
    let (x, info) = mean(e);
    assert!((x - 7.0).abs() < 0.3e-3, "{x}");
    assert!(info.datum_invalid.is_none(), "{info:?}");
    assert!((info.datum_z_mm.unwrap() + 62.0).abs() < 1e-6);
    let (both, out) = run(&[&with[..], &["--flange", &f2, "--band", &b2]].concat());
    assert!(!both && out.contains("either --flange or --band"), "{out}");
    // the chuck was changed: the old table does not fit, and the scan says so
    let b4 = ring(root, "b4", 2.0, 0.0125, 407, new);
    let out = ok(&[&with[..], &["--band", &b4]].concat());
    assert!(out.contains("datum not valid"), "{out}");
    assert!(mean(e).1.datum_invalid.is_some());
    // it reaches the profile
    let p = root.join("p.json");
    ok(&["profile", e, "--calib", cal, "--dz", "1", "--out", s(&p)]);
    let prof = Profile::parse(&std::fs::read_to_string(&p).unwrap()).unwrap();
    assert!(prof
        .warnings
        .iter()
        .any(|w| w.starts_with("datum not valid")));
    // recorded again from the flange, without a pin
    let f4 = ring(root, "f4", -62.0, 0.0125, 408, flange);
    let args = ["--flange", &f4, "--ref", rf, "--calib", cal];
    let out = ok(&[&["reference", "band", &b4][..], &args, &["--out", rf]].concat());
    assert!(out.contains("CHANGED"), "{out}");
    let out = ok(&[
        &["reference", "check", &b4][..],
        &args,
        &["--minutes", "10"],
    ]
    .concat());
    assert!(
        out.contains("as before") && out.contains("ready        yes"),
        "{out}"
    );
    ok(&[&with[..], &["--band", &b4]].concat());
    assert!((mean(e).0 - 7.0).abs() < 0.4e-3 && mean(e).1.datum_invalid.is_none());
    // tables of another calibration are refused
    let other = root.join("other.json");
    let mut c = Calibration::parse(&std::fs::read_to_string(&w.calib).unwrap()).unwrap();
    c.id = "cal-other".into();
    std::fs::write(&other, c.to_json()).unwrap();
    let (ok, out) = run(&[
        "replay",
        &part,
        "--calib",
        s(&other),
        "--ref",
        rf,
        "--band",
        &b4,
        "--out",
        e,
    ]);
    assert!(!ok && out.contains("belong to calibration"), "{out}");
    let _ = std::fs::remove_dir_all(&w.root);
}

#[test]
fn a_part_turned_in_the_chuck_is_told_from_the_spindle() {
    // Reference: closed form, m(θ) = P(θ − α) + S(θ) + eccentricity: an oval part 2 µm high
    // (peak to valley) on a spindle whose three lobes are 1.2 µm high.
    let w = world("roundness");
    let (root, cal) = (&w.root, s(&w.calib));
    let read = |deg: f64, seed: u64| {
        let r = move |t: f64| {
            let a = deg.to_radians();
            7.0 + 1e-3 * (2.0 * (t - a)).cos() + 0.6e-3 * (3.0 * t).sin() + 5e-3 * (t + a).cos()
        };
        ring(root, &format!("turned{deg}"), -20.0, 0.0, seed, r)
    };
    let d = [read(0.0, 500), read(20.0, 501), read(320.0, 502)];
    let out = root.join("roundness.json");
    let args = ["--turned", "0,20,320", "--calib", cal, "--out", s(&out)];
    let (ok, text) = run(&[&["roundness", &d[0], &d[1], &d[2]][..], &args].concat());
    assert!(ok, "{text}");
    let j: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&out).unwrap()).unwrap();
    let of = |k: &str| j[k].as_f64().unwrap();
    assert!((of("part_um") - 2.0).abs() < 0.5, "{text}");
    assert!((of("spindle_um") - 1.2).abs() < 0.5, "{text}");
    assert_eq!(j["source"], "sim");
    let (ok, text) = run(&[&["roundness", &d[0], &d[1]][..], &args].concat());
    assert!(!ok && text.contains("3 angles"), "{text}");
    let _ = std::fs::remove_dir_all(&w.root);
}

#[test]
fn edges_stay_when_the_light_fades() {
    // Reference: closed form: dimming the lamp multiplies the line by one factor and moves
    // no edge, so a R 7 rod stays R 7 (issue #152: below 70 % there were no edges at all).
    // Only the noise grows: read noise 3 counts of 2500·k, averaged over 125 frames.
    let w = world("light");
    let cal = s(&w.calib);
    let c = Calibration::parse(&std::fs::read_to_string(cal).unwrap()).unwrap();
    // open beam of the synthetic sensor: 2500·(1 − 0.2 t²), median over |t| ≤ 1 at t = 0.5
    let signal = c.signal_counts.unwrap();
    assert!((signal - 2500.0 * 0.95).abs() < 10.0, "{signal}");
    let out = w.root.join("e.csv");
    for (k, warned) in [
        (1.0, false),
        (0.9, false),
        (0.65, true),
        (0.3, true),
        (0.0, true),
    ] {
        let dir = ring(&w.root, "rod", 10.0, 0.0, 500, |_| 7.0);
        let mut cap = read_capture(Path::new(&dir)).unwrap().0;
        for f in cap.frames.iter_mut() {
            for v in f[32..32 + N].iter_mut() {
                *v = (OB - k * (OB - *v as f64)).round() as u16;
            }
        }
        write_capture(Path::new(&dir), &cap).unwrap();
        let (ok, msg) = run(&["replay", &dir, "--calib", cal, "--out", s(&out)]);
        assert!(ok, "{msg}");
        assert_eq!(msg.contains("light is"), warned && k > 0.0, "{k}: {msg}");
        assert_eq!(msg.contains("no open beam"), k == 0.0, "{k}: {msg}");
        let rows = edges_io::parse(&std::fs::read_to_string(&out).unwrap()).unwrap();
        let x: Vec<f64> = rows
            .iter()
            .filter(|r| r.flags == 0 && r.x_mm > 0.0)
            .map(|r| r.x_mm)
            .collect();
        assert_eq!(x.len(), if k > 0.0 { 125 } else { 0 }, "{k}");
        assert!(k > 0.0 || rows.is_empty());
        if k > 0.0 {
            let m = x.iter().sum::<f64>() / 125.0;
            assert!((m - 7.0).abs() < 0.3e-3, "{k}: {m}");
        }
    }
    let _ = std::fs::remove_dir_all(&w.root);
}

// Reference: closed form. A 30 mm part, radius 5 up to 12.05 mm (between two samples) from its
// front face and 8 behind, seen 22 mm deep from either end, free face at z = 0: z1 + z2 = -30.
#[test]
fn join_two_scans_from_the_command_line() {
    let d = tmp("join");
    let file = |name: &str, r: &dyn Fn(f64) -> f64| {
        let samples: Vec<String> = (0..=220)
            .map(|k| {
                let z = -(k as f64) / 10.0;
                let r = r(-z);
                format!(
                    r#"{{"z":{z},"r_mean":{r},"r_min":{r},"r_max":{r},"runout":0.0,"n":12,"u95_um":1.0,"flags":0,"datum":"centerline","ecc_phase":null}}"#
                )
            })
            .collect();
        let p = d.join(name);
        std::fs::write(
            &p,
            format!(
                r#"{{"format":"intuiscan-profile-v1","units":"mm","axes":"","calibration":"c","method":"fit","dz":0.1,"source":"sim","u95_excludes":[],"samples":[{}],"shoulders":[],"faces":[],"axial":{{"slice_mm":0.2,"u_per_mm_um":0.0,"excludes":[]}},"warnings":[]}}"#,
                samples.join(",")
            ),
        )
        .unwrap();
        p
    };
    let part = |s: f64| if s < 12.05 { 5.0 } else { 8.0 };
    let (a, b) = (file("a.json", &part), file("b.json", &|s| part(30.0 - s)));
    let out = d.join("joined.json");
    let run = |files: &[&PathBuf]| {
        Command::new(env!("CARGO_BIN_EXE_intuiscan"))
            .arg("join")
            .args(files)
            .arg("--out")
            .arg(&out)
            .output()
            .unwrap()
    };
    let o = run(&[&a, &b]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let p = Profile::parse(&std::fs::read_to_string(&out).unwrap()).unwrap();
    let j = p.join.unwrap();
    assert!((j.offset_mm + 30.0).abs() < 0.1, "{}", j.offset_mm);
    assert!((j.length_mm - 30.0).abs() < 0.1, "{}", j.length_mm);
    assert!(String::from_utf8_lossy(&o.stdout).contains("placed by shape"));
    assert!(!run(&[&a]).status.success());
    // the same scan twice is no part turned around
    assert!(!run(&[&a, &a]).status.success());
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn what_is_not_understood_is_refused() {
    // Reference: the usage text of the program: an option that is not in it does nothing, so
    // a mistyped --guideway would leave its error out of u95_um without a word.
    let d = tmp("refused");
    let cap = d.join("cap");
    write_capture(&cap, &ref_capture("measure", true, 4, 5)).unwrap();
    let edges = d.join("e.csv");
    let run = |args: &[&str]| {
        let o = Command::new(env!("CARGO_BIN_EXE_intuiscan"))
            .args(args)
            .output()
            .unwrap();
        (
            o.status.success(),
            String::from_utf8_lossy(&o.stderr).into_owned(),
        )
    };
    let (c, e) = (cap.to_str().unwrap(), edges.to_str().unwrap());
    assert!(run(&["replay", c, "--out", e]).0);
    let (ok, err) = run(&["replay", c, "--out", e, "--max-edge", "4"]);
    assert!(!ok && err.contains("unknown option --max-edge"), "{err}");
    let (ok, err) = run(&["profile", e, "--out", e, "--guidway", "10/300"]);
    assert!(!ok && err.contains("unknown option --guidway"), "{err}");
    // The template of method tpl is part of a calibration.
    let (ok, err) = run(&["replay", c, "--out", e, "--method", "tpl"]);
    assert!(!ok && err.contains("needs --calib"), "{err}");
    std::fs::remove_file(cap.join("aux.csv")).unwrap();
    assert!(!run(&["replay", c, "--out", e]).0);
}

#[test]
fn the_example_capture_reads_with_its_calibration() {
    // Reference: docs/sim/report.md §13: the simulated Ø20 mm pin comes back within 2 µm.
    let ex = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../sim/e2e/examples/build1");
    let out = tmp("example").join("e.csv");
    let r = Command::new(env!("CARGO_BIN_EXE_intuiscan"))
        .arg("replay")
        .arg(ex.join("pin20"))
        .arg("--calib")
        .arg(ex.join("calib.json"))
        .arg("--out")
        .arg(&out)
        .output()
        .unwrap();
    assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    let rows = edges_io::parse(&std::fs::read_to_string(&out).unwrap()).unwrap();
    let top: Vec<f64> = rows.iter().map(|r| r.x_mm).filter(|x| *x > 0.0).collect();
    assert_eq!(top.len(), 16);
    let d = 2.0 * top.iter().sum::<f64>() / 16.0;
    assert!((d - 20.0).abs() < 2e-3, "{d}");
}
