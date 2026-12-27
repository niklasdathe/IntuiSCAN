//! `intuiscan` — command-line front end of the IntuiSCAN runtime.
//!
//! ```text
//! intuiscan info <capture-dir>
//! intuiscan record --port PORT --out DIR --frames N --exposure-us US
//!                  --z-um-per-count K --theta-counts-per-rev N [--rate HZ] [...]
//! intuiscan linktest --port PORT [--seconds S]
//! intuiscan bootloader --port PORT
//! intuiscan record --ccd PORT --aux PORT --out DIR --frames N --exposure-us US
//!                  --z-um-per-count K --theta-counts-per-rev N [--rate HZ] [...]
//! intuiscan replay <capture-dir> [--calib calib.json] --out edges.csv [--method fit|thr|tpl]
//!                  [--dark DIR] [--flat DIR]
//! intuiscan calibrate <capture-dir>... --artifacts artifacts.json --out calib.json
//!                  [--dark DIR] [--flat DIR] [--created ISO8601] [--sweep DIR,DIR[,...]]
//! intuiscan profile <edges.csv> --out profile.json [--calib calib.json]
//!                  [--dz MM] [--min-n N] [--shoulder-um UM] [--guideway UM/MM [--datum-z MM]]
//!                  [--z-scale UM/MM] [--part-temp K]
//!                  [--surface-ra UM]
//! intuiscan extend <back.json> <front.json> --shift MM --out profile.json
//! intuiscan join <first.json> <second.json> --out profile.json [--length MM] [--face1 Z] [--face2 Z]
//! intuiscan ptc <flat-dir>... --dark DIR[,DIR...] --out ptc.json
//! intuiscan roundness <capture-dir>... --turned DEG,DEG[,...] --calib calib.json --out roundness.json
//! ```
//!
//! Reads raw-v1 directories (`meta.json`, `frames.u16`, `aux.csv`) and nothing else:
//! the simulation's `truth.json` is never opened (see `tests/e2e.rs`, test `truth_json_is_never_read`).

use intuiscan_acq::capture_io::{read_capture, write_capture};
use intuiscan_core::calib::{calibrate, ArtifactSet, CalCapture, Calibration};
use intuiscan_core::edge::{DetectOptions, Method, Template};
use intuiscan_core::edges_io;
use intuiscan_core::join::{extend, join, JoinOptions};
use intuiscan_core::pipeline::{median_light, process_capture, to_rows_datum, FrameEdges};
use intuiscan_core::preprocess::{estimate_noise, mean_light, Corrector, NoiseModel, MIN_LIGHT};
use intuiscan_core::profile::{self, Profile, ProfileOptions};
use intuiscan_core::ptc;
use intuiscan_core::raw::{aux_flags, Capture, Source};
use intuiscan_core::reference::{self, Reference};
use intuiscan_core::roundness;
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

type Res<T> = Result<T, String>;

const USAGE: &str = "\
intuiscan — IntuiSCAN runtime

USAGE:
  intuiscan info <capture-dir>
  intuiscan record --port PORT --out DIR --frames N --exposure-us US [--rate HZ]
                   --z-um-per-count K --theta-counts-per-rev N [--input gain|unity]
                   [--z-counts-per-turn N]             Z counts per motor turn, 5000 if not given
                   [--kind measure|dark|flat] [--artifact ID]
                                                       from the scanner's own controller
                                                       (untested on hardware)
  intuiscan linktest --port PORT [--seconds S]         how many frames per second USB carries;
                                                       needs only the controller module
  intuiscan bootloader --port PORT                     restart the controller for an update
  intuiscan record --ccd PORT --out DIR --frames N --exposure-us US [--rate HZ]
                   [--aux PORT --z-um-per-count K --theta-counts-per-rev N]
                   [--kind measure|dark|flat] [--artifact ID] [--byte-order le|be]
                   (untested on hardware)
  intuiscan replay <capture-dir> --out edges.csv [--calib calib.json] [--method fit|thr|tpl]
                   [--dark DIR] [--flat DIR] [--max-edges N]
                   [--rezero DATUM-DIR [--rezero-center MM]]
                   [--ref ref.json --flange DIR [--flange-after DIR] [--ref-out ref.json]]
                                                       centerline from the ring on the spindle
                                                       flange, read for one turn before (and
                                                       after) the scan
                   [--ref ref.json --band DIR [--band-after DIR] [--ref-out ref.json]]
                                                       the same from the chuck band
  intuiscan reference flange <DIR> --calib calib.json --out ref.json [--pin DIR [--pin-center MM]]
                                                       record the plate on the spindle flange,
                                                       once, against a gauge pin
  intuiscan reference band <DIR> --flange DIR --ref ref.json --calib calib.json --out ref.json
                                                       record the chuck band, after every chuck
                                                       change; says if the chuck sits as before
  intuiscan reference check <BAND-DIR> --flange DIR --ref ref.json --calib calib.json
                   [--minutes T] [--out ref.json]      seating, and warm enough to scan? T: time
                                                       since the last check
                   All three: [--method fit|thr|tpl] [--dark DIR] [--flat DIR] [--max-edges N]
  intuiscan calibrate <capture-dir>... --artifacts artifacts.json --out calib.json
                   [--dark DIR] [--flat DIR] [--created ISO8601] [--max-edges N]
                   [--thermal DATUM-DIR,DATUM-DIR[,...]]
                   [--sweep PIN-DIR,PIN-DIR[,...]]     certified pins moved across the field:
                                                       fine map, positions need not be known
  intuiscan profile <edges.csv> --out profile.json [--calib calib.json]
                   [--dz MM] [--min-n N] [--shoulder-um UM]
                   [--guideway UM/MM [--datum-z MM]]   straightness of the Z slide, e.g. 10/300
                   [--z-scale UM/MM]   largest error of the Z axis over a length, e.g. 10/300
                   [--part-temp K]     the part is within K kelvin of 20 C
                   [--surface-ra UM]                   Ra of a turned surface: report the
                                                       offset to a micrometer reading
  intuiscan join <first.json> <second.json> --out profile.json [--length MM]
                   [--face1 Z] [--face2 Z]             one profile from two scans of a part
                                                       that was turned around; a plain shaft
                                                       needs its length, and a scan that ended
                                                       before the free end the Z of that face
  intuiscan extend <back.json> <front.json> --shift MM --out profile.json
                                                       one profile of a part longer than the
                                                       reach, from both places of the scanner
                                                       on the slide (Intui lathe: 49.5)
  intuiscan ptc <flat-dir>... --dark DIR[,DIR...] --out ptc.json
                   photon transfer: conversion gain, read noise and full well of the
                   sensor from flats at 5 or more exposures, up to past saturation
  intuiscan roundness <capture-dir>... --turned DEG,DEG[,...] --calib calib.json --out roundness.json
                   roundness of a part without the spindle's error, from one section read with
                   the part turned in the chuck; 0,20,320 is a good set
                   [--method fit|thr|tpl] [--dark DIR] [--flat DIR] [--max-edges N]
";

struct Args {
    pos: Vec<String>,
    opt: BTreeMap<String, String>,
}

fn parse_args(a: &[String]) -> Res<Args> {
    let mut pos = Vec::new();
    let mut opt = BTreeMap::new();
    let mut i = 0;
    while i < a.len() {
        if let Some(k) = a[i].strip_prefix("--") {
            let v = a.get(i + 1).ok_or(format!("--{k} needs a value"))?;
            opt.insert(k.to_string(), v.clone());
            i += 2;
        } else {
            pos.push(a[i].clone());
            i += 1;
        }
    }
    Ok(Args { pos, opt })
}

impl Args {
    /// Every option must stand in the usage of `cmd`: a mistyped one would otherwise be
    /// left out without a word.
    fn only_known(&self, cmd: &str) -> Res<()> {
        let head = format!("intuiscan {cmd}");
        let known: Vec<&str> = USAGE
            .split("\n  ")
            .scan(false, |on, l| {
                if l.starts_with("intuiscan ") {
                    *on = l
                        .strip_prefix(&head)
                        .is_some_and(|r| r.is_empty() || r.starts_with([' ', '\n']));
                }
                Some(if *on { l } else { "" })
            })
            .flat_map(|l| l.split(|c: char| !(c.is_ascii_alphanumeric() || c == '-')))
            .filter_map(|w| w.strip_prefix("--"))
            .collect();
        match self.opt.keys().find(|k| !known.contains(&k.as_str())) {
            Some(k) => Err(format!("{cmd}: unknown option --{k}")),
            None => Ok(()),
        }
    }
    fn get(&self, k: &str) -> Option<&str> {
        self.opt.get(k).map(|s| s.as_str())
    }
    fn need(&self, k: &str) -> Res<&str> {
        self.get(k).ok_or(format!("missing --{k}"))
    }
    fn num<T: std::str::FromStr>(&self, k: &str) -> Res<Option<T>> {
        match self.get(k) {
            None => Ok(None),
            Some(s) => s
                .parse()
                .map(Some)
                .map_err(|_| format!("--{k}: bad value {s:?}")),
        }
    }
    fn method(&self) -> Res<Option<Method>> {
        match self.get("method") {
            None => Ok(None),
            Some(s) => Method::parse(s)
                .map(Some)
                .ok_or(format!("--method: {s:?} is not fit|thr|tpl")),
        }
    }
}

fn load(dir: &Path) -> Res<(Capture, Vec<String>)> {
    read_capture(dir).map_err(|e| e.to_string())
}

/// Dark/flat reference frames of a capture: explicit directories win over the relative
/// paths in `meta.json`. Returns the corrector and the noise model (photon transfer)
/// when both references exist.
fn corrector_for(
    dir: &Path,
    cap: &Capture,
    dark: Option<&str>,
    flat: Option<&str>,
    warn: &mut Vec<String>,
) -> Res<(Corrector, Option<NoiseModel>)> {
    let resolve = |explicit: Option<&str>, meta: &Option<String>| -> Option<PathBuf> {
        explicit
            .map(PathBuf::from)
            .or_else(|| meta.as_ref().map(|r| dir.join(r)))
    };
    let dd = resolve(dark, &cap.meta.dark_capture);
    let fd = resolve(flat, &cap.meta.flat_capture);
    let dcap = dd.as_ref().map(|p| load(p)).transpose()?.map(|c| c.0);
    let fcap = fd.as_ref().map(|p| load(p)).transpose()?.map(|c| c.0);
    if dcap.is_none() {
        warn.push("no dark capture: dark level assumed equal to the optical-black clamp".into());
    }
    if fcap.is_none() {
        warn.push(
            "no flat capture: transmittance normalised by the frame's own bright level".into(),
        );
    }
    let noise = match (&dcap, &fcap) {
        (Some(d), Some(f)) => estimate_noise(&cap.meta, &d.frames, &f.frames),
        _ => None,
    };
    let dark_m = dcap.as_ref().map(|d| mean_light(&cap.meta, &d.frames));
    let flat_m = fcap.as_ref().map(|f| mean_light(&cap.meta, &f.frames));
    Ok((Corrector::new(dark_m, flat_m, noise), noise))
}

fn cmd_info(a: &Args) -> Res<()> {
    let dir = a.pos.first().ok_or("info: capture directory required")?;
    let (cap, warns) = load(Path::new(dir))?;
    let m = &cap.meta;
    println!("capture      {dir}");
    println!(
        "format       {} ({} / {} source, kind {})",
        m.format,
        m.sensor,
        m.source.as_str(),
        m.kind
    );
    println!(
        "frames       {} x {} px (active {}..{})",
        cap.frames.len(),
        m.pixels,
        m.active_first,
        m.active_first + m.active_count
    );
    println!(
        "polarity     {}, {} bit, pitch {} um, frame rate {} Hz",
        m.polarity, m.adc_bits, m.pitch_um, m.frame_rate_hz
    );
    if let (Some(first), Some(last)) = (cap.aux.first(), cap.aux.last()) {
        println!(
            "duration     {:.3} s (t_us {} .. {})",
            (last.t_us - first.t_us) * 1e-6,
            first.t_us,
            last.t_us
        );
    }
    println!(
        "z / theta    {} / {}",
        m.z_um_per_count
            .map_or("n/a".into(), |k| format!("{k} um/count")),
        m.theta_counts_per_rev
            .map_or("n/a".into(), |n| format!("{n} counts/rev"))
    );
    println!(
        "dark / flat  {} / {}",
        m.dark_capture.as_deref().unwrap_or("-"),
        m.flat_capture.as_deref().unwrap_or("-")
    );
    if let Some(id) = &m.artifact_id {
        println!("artifact     {id}");
    }
    println!(
        "saturated    {} frames flagged",
        cap.flagged(aux_flags::SATURATED)
    );
    for w in warns {
        println!("warning      {w}");
    }
    Ok(())
}

/// Record from the scanner's own controller. **Untested on hardware**: checked against the real
/// firmware on a simulated controller (`sim/firmware/`).
#[cfg(unix)]
fn cmd_record_scanner(a: &Args, port: &str) -> Res<()> {
    use intuiscan_acq::link::{check, Timed};
    use intuiscan_acq::record;
    use intuiscan_acq::scanner::{open, ScannerSource, Settings};
    let need = |k: &str| a.num::<f64>(k)?.ok_or(format!("missing --{k}"));
    let e = |x: intuiscan_acq::AcqError| format!("{port}: {x}");
    let out = new_capture(a)?;
    let n: usize = a.num("frames")?.ok_or("missing --frames")?;
    let kind = capture_kind(a)?;
    let set = Settings {
        exposure_us: need("exposure-us")?,
        rate_hz: a.num("rate")?.unwrap_or(125.0),
        led: kind != "dark",
        unity: match a.get("input").unwrap_or("gain") {
            "gain" => false,
            "unity" => true,
            o => return Err(format!("--input: {o:?} is not gain|unity")),
        },
        z_um_per_count: need("z-um-per-count")?,
        theta_counts_per_rev: need("theta-counts-per-rev")?,
        z_counts_per_turn: a.num("z-counts-per-turn")?.unwrap_or(5000),
    };
    // Settings are checked before the port is opened.
    set.command().map_err(e)?;
    let mut src = ScannerSource::new(open(port).map_err(e)?, set).map_err(e)?;
    src.start().map_err(e)?;
    let rate = src.rate_hz();
    let mut t = Timed::new(src);
    let cap = record(&mut t, n);
    let arrived = t.rate_hz();
    let mut src = t.inner;
    // Whatever happened, the LED must go off. A failure to record is the first thing to tell.
    let stopped = src.stop();
    let mut cap = cap.map_err(e)?;
    if let Err(x) = stopped {
        eprintln!("warning: {port}: {x}");
    }
    cap.meta.kind = kind.into();
    cap.meta.artifact_id = a.get("artifact").map(String::from);
    write_capture(out, &cap).map_err(e)?;
    let mut w = check(
        &cap,
        arrived.filter(|_| src.dropped + src.damaged == 0),
        rate,
    );
    if let Some(s) = src.z_slips.first() {
        w.push(format!(
            "{}x Z counts lost or added, first seen at frame {}: Z is off by {} counts \
             (or whole motor turns more) from at most one motor turn before it. Check the Z drive, find Z zero again and repeat the scan",
            src.z_slips.len(),
            s.frame,
            s.counts,
        ));
    }
    let mut count = |n: u64, text: &str| {
        if n > 0 {
            w.push(format!("{n} {text}"));
        }
    };
    let flagged = |f: u32| cap.flagged(f) as u64;
    count(src.dropped, "frames were not sent because USB was too slow");
    count(src.damaged, "frames were damaged on the way");
    count(
        flagged(aux_flags::THETA_SLIP),
        "turns of the spindle encoder with lost or added counts",
    );
    count(
        flagged(aux_flags::Z_UNCONFIRMED),
        "frames without a Z index within the last motor turn: switch the Z drive on and move Z by one motor turn",
    );
    count(
        flagged(aux_flags::LED_NOT_SETTLED),
        "frames with too little LED current",
    );
    count(
        flagged(aux_flags::SUPPLY_LOW),
        "frames with a low 5 V supply",
    );
    count(
        flagged(aux_flags::ENCODER_INDEX_MISSING),
        "frames before the first spindle index: no angle",
    );
    warns_print("record", &w);
    eprintln!(
        "record: {} frames at {rate:.1} Hz -> {}",
        cap.frames.len(),
        out.display()
    );
    Ok(())
}

/// The output directory, which must not hold a capture yet.
#[cfg(unix)]
fn new_capture(a: &Args) -> Res<&Path> {
    let out = Path::new(a.need("out")?);
    if out.join("frames.u16").exists() {
        return Err(format!("{}: already holds a capture", out.display()));
    }
    Ok(out)
}

#[cfg(unix)]
fn capture_kind(a: &Args) -> Res<&str> {
    let kind = a.get("kind").unwrap_or("measure");
    if !matches!(kind, "measure" | "dark" | "flat") {
        return Err(format!("--kind: {kind:?} is not measure|dark|flat"));
    }
    Ok(kind)
}

/// USB rate of the controller (issue #177): the first thing to measure on a bare module.
#[cfg(unix)]
fn cmd_linktest(a: &Args) -> Res<()> {
    use intuiscan_acq::scanner::{link_test, open};
    let port = a.need("port")?;
    let e = |x: intuiscan_acq::AcqError| format!("{port}: {x}");
    let s: f64 = a.num("seconds")?.unwrap_or(10.0);
    if !(s > 0.0 && s <= 3600.0) {
        return Err("--seconds: 0 to 3600".into());
    }
    let r = link_test(
        open(port).map_err(e)?,
        std::time::Duration::from_secs_f64(s),
    )
    .map_err(e)?;
    println!("frames       {} ({} wrong)", r.frames, r.wrong);
    println!("rate         {:.0} kB/s", r.bytes_per_s / 1000.0);
    println!("carries      {:.0} frames/s", r.frames_per_s());
    let ok = r.wrong == 0 && r.frames_per_s() >= 125.0;
    println!(
        "verdict      {}",
        if ok {
            "enough for full frames at 125 frames/s"
        } else {
            "NOT enough for full frames at 125 frames/s"
        }
    );
    if ok {
        Ok(())
    } else {
        Err("link test failed".into())
    }
}

#[cfg(unix)]
fn cmd_bootloader(a: &Args) -> Res<()> {
    use intuiscan_acq::scanner::{open, Link};
    use intuiscan_wire::{Command, Op};
    let port = a.need("port")?;
    let e = |x: intuiscan_acq::AcqError| format!("{port}: {x}");
    Link::new(open(port).map_err(e)?)
        .send(&Command::plain(Op::Bootloader))
        .map_err(e)?;
    eprintln!("the controller restarts as a USB DFU device; see docs/electronics/firmware.md");
    Ok(())
}

#[cfg(not(unix))]
fn cmd_linktest(_: &Args) -> Res<()> {
    Err("linktest: serial ports are only supported on Unix so far".into())
}
#[cfg(not(unix))]
fn cmd_bootloader(_: &Args) -> Res<()> {
    Err("bootloader: serial ports are only supported on Unix so far".into())
}

/// Record a raw-v1 capture from the line sensor board and, with `--aux`, the θ/Z stream of
/// the sync board. **Untested on hardware**: checked over pseudo-terminals only.
#[cfg(unix)]
fn cmd_record(a: &Args) -> Res<()> {
    if let Some(port) = a.get("port") {
        return cmd_record_scanner(a, port);
    }
    use intuiscan_acq::link::{check, Timed};
    use intuiscan_acq::pico::PicoAux;
    use intuiscan_acq::rossel::{open_serial, ByteOrder, Command, RosselSource};
    use intuiscan_acq::{record, LineSource, Merged};
    use std::time::Duration;

    let open = |p: &str| open_serial(p).map_err(|e| format!("{p}: {e}"));
    let need = |k: &str| a.num::<f64>(k)?.ok_or(format!("missing --{k}"));
    let out = new_capture(a)?;
    let n: usize = a.num("frames")?.ok_or("missing --frames")?;
    let order = match a.get("byte-order").unwrap_or("le") {
        "le" => ByteOrder::Little,
        "be" => ByteOrder::Big,
        o => return Err(format!("--byte-order: {o:?} is not le|be")),
    };
    let kind = capture_kind(a)?;
    let e = |e: intuiscan_acq::AcqError| e.to_string();
    let cmd = Command::for_exposure(need("exposure-us")?, a.num("rate")?.unwrap_or(125.0), 1)
        .map_err(e)?;
    // Everything that can be wrong with the arguments is checked before the sensor starts.
    let aux = match a.get("aux") {
        None => None,
        Some(p) => Some((
            p,
            need("z-um-per-count")?,
            need("theta-counts-per-rev")?,
            open(p)?,
        )),
    };
    let mut ccd = RosselSource::new(open(a.need("ccd")?)?, cmd, order, order).map_err(e)?;
    ccd.start().map_err(e)?;
    let (mut cap, rate) = match aux {
        None => {
            let mut t = Timed::new(ccd);
            (record(&mut t, n).map_err(e)?, t.rate_hz())
        }
        Some((port, kz, kt, io)) => {
            let mut pico = PicoAux::new(io, Duration::from_millis(500));
            pico.wait_first(Duration::from_secs(5))
                .map_err(|x| format!("{port}: {x}"))?;
            let mut m = Timed::new(Merged {
                pixels: ccd,
                aux: pico,
            });
            let mut cap = record(&mut m as &mut dyn LineSource, n).map_err(e)?;
            cap.meta.z_um_per_count = Some(kz);
            cap.meta.theta_counts_per_rev = Some(kt);
            if m.inner.aux.bad_lines > 0 {
                eprintln!("warning: {port}: {} damaged lines", m.inner.aux.bad_lines);
            }
            (cap, m.rate_hz())
        }
    };
    cap.meta.kind = kind.into();
    cap.meta.artifact_id = a.get("artifact").map(String::from);
    write_capture(out, &cap).map_err(e)?;
    warns_print("record", &check(&cap, rate, cmd.frame_rate_hz()));
    let lost = cap
        .aux
        .iter()
        .filter(|r| r.flags & aux_flags::AUX_MISSING != 0)
        .count();
    eprintln!(
        "record: {} frames at {:.1} Hz -> {} ({lost} without a θ/Z row)",
        cap.frames.len(),
        cmd.frame_rate_hz(),
        out.display()
    );
    Ok(())
}

#[cfg(not(unix))]
fn cmd_record(_: &Args) -> Res<()> {
    Err("record: serial ports are only supported on Unix so far".into())
}

/// `max_edges`: more edges than this in one frame set edges-v1 bit 4 (default 2, the
/// two silhouette edges; +1 or +2 for each reference blade fixed in the field).
fn detect_opts(noise: Option<NoiseModel>, method: Method, max_edges: usize) -> DetectOptions {
    DetectOptions {
        method,
        noise,
        max_edges,
        ..Default::default()
    }
}

fn read_calib(p: &str) -> Res<Calibration> {
    Calibration::parse(&std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?)
}

/// `calib` can turn the edges of `method` into X.
fn has_map(calib: &Calibration, method: Method) -> Res<()> {
    match calib.map(method) {
        Some(_) => Ok(()),
        None => Err(format!("--calib has no map for method {}", method.as_str())),
    }
}

/// Thermal offset (mm) of a datum capture `dir` with mean head temperature `t`.
fn thermal(calib: &Calibration, m: Method, t: f64, dir: &str) -> Res<f64> {
    let th = calib.thermal_offset_mm(m, t);
    if th.is_finite() {
        Ok(th)
    } else {
        Err(format!(
            "{dir}: no head temperature, which the calibration's thermal term needs"
        ))
    }
}

/// Edges of a further capture (gauge pin, band, flange), found as those of the scan are.
fn aux_edges(
    a: &Args,
    dir: &str,
    calib: &Calibration,
    noise: Option<NoiseModel>,
    opts: &DetectOptions,
    warns: &mut Vec<String>,
) -> Res<(Vec<FrameEdges>, Source)> {
    let dd = Path::new(dir);
    let (cap, mut w) = load(dd)?;
    let (mut corr, own) = corrector_for(dd, &cap, a.get("dark"), a.get("flat"), &mut w)?;
    let noise = noise.or(own);
    corr.noise = noise;
    warns.extend(w.into_iter().map(|w| format!("{dir}: {w}")));
    let opts = DetectOptions {
        noise,
        ..opts.clone()
    };
    let frames = process_capture(&cap, &corr, &opts, calib.template.as_ref(), None);
    Ok((frames, cap.meta.source))
}

fn cmd_roundness(a: &Args) -> Res<()> {
    let out = a.need("out")?;
    let calib = read_calib(a.need("calib")?)?;
    let method = a.method()?.unwrap_or(Method::Fit);
    has_map(&calib, method)?;
    let turned = a
        .need("turned")?
        .split(',')
        .map(|s| s.trim().parse::<f64>())
        .collect::<Result<Vec<_>, _>>()
        .map_err(|_| "--turned: angles in degrees required, e.g. 0,20,320")?;
    let max_edges = a.num::<usize>("max-edges")?.unwrap_or(2);
    let opts = detect_opts(calib.noise, method, max_edges);
    let mut warns = Vec::new();
    let mut source = calib.source;
    let mut readings = Vec::new();
    for d in &a.pos {
        let (f, s) = aux_edges(a, d, &calib, calib.noise, &opts, &mut warns)?;
        source = source.with(s);
        readings.push(reference::read(&f, &calib, method).map_err(|e| format!("{d}: {e}"))?);
    }
    let mut r = roundness::separate(&readings, &turned, source)?;
    r.calibration = calib.id.clone();
    r.method = method.as_str().into();
    warns.append(&mut r.warnings);
    r.warnings = warns;
    println!(
        "part         {:.2} um peak to valley, each point +- {:.2} um (k = 2)",
        r.part_um,
        2.0 * r.u_part_um
    );
    println!("spindle      {:.2} um peak to valley", r.spindle_um);
    for (d, v) in turned.iter().zip(&r.reading_um) {
        println!("at {d:>5} deg {v:.2} um, part and spindle together");
    }
    warns_print("roundness", &r.warnings);
    std::fs::write(out, r.to_json()).map_err(|e| format!("{out}: {e}"))?;
    eprintln!("roundness: -> {out}");
    Ok(())
}

fn cmd_reference(a: &Args) -> Res<()> {
    const WHAT: &str = "reference: flange, band or check and a capture directory required";
    let [what, dir] = a.pos.as_slice() else {
        return Err(WHAT.into());
    };
    let calib = read_calib(a.need("calib")?)?;
    let method = a.method()?.unwrap_or(Method::Fit);
    has_map(&calib, method)?;
    let max_edges = a.num::<usize>("max-edges")?.unwrap_or(2);
    let opts = detect_opts(calib.noise, method, max_edges);
    let mut warns = Vec::new();
    let mut source = calib.source;
    let mut read = |d: &str, warns: &mut Vec<String>| -> Res<reference::Reading> {
        let (f, s) = aux_edges(a, d, &calib, calib.noise, &opts, warns)?;
        source = source.with(s);
        let r = reference::read(&f, &calib, method).map_err(|e| format!("{d}: {e}"))?;
        eprintln!(
            "reference: {d}: Z {:.2} mm, mean X {:.5} mm, runout up to {:.2} um, {} frames ({} left out), rest {:.2} um rms",
            r.z_mm, r.x.mean_mm, r.x.max_runout() * 1e3, r.n, r.outliers, r.rms_mm * 1e3
        );
        if r.extrapolated {
            warns.push(format!(
                "{d}: outside the calibrated field; harmless for the axis as long as the table is used with this calibration"
            ));
        }
        Ok(r)
    };
    let first = read(dir, &mut warns)?;
    let old = || -> Res<Reference> {
        let p = a.need("ref")?;
        let r = Reference::parse(&std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?)?;
        r.belongs_to(&calib, method)?;
        Ok(r)
    };
    let mut out = a.get("out");
    let mut r = match what.as_str() {
        "flange" => {
            out = Some(a.need("out")?);
            let x_c = match a.get("pin") {
                None => {
                    warns.push(
                        "no --pin: the axis is taken to be where the calibration left it".into(),
                    );
                    0.0
                }
                Some(d) => {
                    let (f, s) = aux_edges(a, d, &calib, calib.noise, &opts, &mut warns)?;
                    source = source.with(s);
                    let (mid, t, _) = calib
                        .capture_midpoint(method, &f)
                        .ok_or(format!("--pin {d}: no frame with two clean edges"))?;
                    let th = thermal(&calib, method, t, d)?;
                    mid - th - a.num::<f64>("pin-center")?.unwrap_or(0.0)
                }
            };
            eprintln!("reference: axis at {:+.2} um", x_c * 1e3);
            Reference::from_flange(&calib, method, &first, x_c)
        }
        "band" | "check" => {
            let mut r = old()?;
            let flange = read(a.need("flange")?, &mut warns)?;
            let c = if what == "band" {
                out = Some(a.need("out")?);
                r.record_band(&first, &flange)?
            } else {
                let c = r.check(&first, &flange)?;
                r.last_step_mm = Some(c.step_mm);
                r.last_x_c_mm = r.band.as_ref().map(|b| first.x.mean_mm - b.r.mean_mm);
                Some(c)
            };
            if let Some(c) = c {
                println!(
                    "seating      {} (runout against the flange changed by {:.2} um, limit {:.0})",
                    if c.seated() { "as before" } else { "CHANGED" },
                    c.runout_change_mm * 1e3,
                    reference::RUNOUT_LIMIT_MM * 1e3
                );
                if !c.seated() {
                    warns.push("the chuck does not sit as before: look for a chip on the register, or a different chuck".into());
                }
                if what == "check" {
                    println!(
                        "warm-up      band against flange moved by {:+.2} um since the last check",
                        c.step_change_mm * 1e3
                    );
                    if let Some(t) = a.num::<f64>("minutes")? {
                        println!(
                            "ready        {}",
                            match c.warm(t) {
                                Some(true) => "yes",
                                Some(false) => "no, still warming up",
                                None => "unknown: wait at least 5 min between two checks",
                            }
                        );
                    }
                }
            }
            r
        }
        _ => return Err(WHAT.into()),
    };
    r.source = r.source.with(source);
    if let Some(p) = out {
        std::fs::write(p, r.to_json()).map_err(|e| format!("{p}: {e}"))?;
        eprintln!("reference: -> {p}");
    }
    warns_print("reference", &warns);
    Ok(())
}

/// Light further than this from the calibration's is reported. Assumed: 12 % less light
/// costs up to 0.6 µm on the diameter, 25 % up to 1.7 µm (docs/sim/report.md §5.1).
const LIGHT_CHANGE: f64 = 0.15;

/// Say when a capture is dark, or its light is far from the calibration's (issue #152).
fn light_warnings(
    frames: &[FrameEdges],
    calib: Option<&Calibration>,
    has_flat: bool,
    warns: &mut Vec<String>,
) {
    let dark = frames.iter().filter(|f| f.light.is_none()).count();
    if dark > 0 {
        warns.push(format!(
            "{dark} of {} frames have no open beam (below {:.0} % of the flat): LED off, or the part fills the field; no edges there",
            frames.len(),
            100.0 * MIN_LIGHT
        ));
    }
    let Some((rel, counts)) = median_light(frames) else {
        return;
    };
    let (ratio, what) = match calib.and_then(|c| c.signal_counts) {
        Some(s) if s > 0.0 => (counts / s, "calibration"),
        _ if has_flat => (rel, "flat"),
        _ => return,
    };
    if (ratio - 1.0).abs() > LIGHT_CHANGE {
        warns.push(format!(
            "light is {:.0} % of the {what}'s: the sensor then shifts edges by up to 1 to 2 um on the diameter; clean the windows or set the exposure back",
            100.0 * ratio
        ));
    }
}

fn cmd_replay(a: &Args) -> Res<()> {
    let dir = Path::new(a.pos.first().ok_or("replay: capture directory required")?);
    let out = a.need("out")?;
    let calib = a.get("calib").map(read_calib).transpose()?;
    let method = a.method()?.unwrap_or(Method::Fit);
    let max_edges = a.num::<usize>("max-edges")?.unwrap_or(2);
    let (cap, mut warns) = load(dir)?;
    let (mut corr, noise) = corrector_for(dir, &cap, a.get("dark"), a.get("flat"), &mut warns)?;
    let noise = calib.as_ref().and_then(|c| c.noise).or(noise);
    corr.noise = noise;
    let template = calib.as_ref().and_then(|c| c.template.clone());
    if let Some(c) = &calib {
        has_map(c, method)?;
    } else if method == Method::Tpl {
        return Err("--method tpl needs --calib: the template is part of the calibration".into());
    }
    let opts = detect_opts(noise, method, max_edges);
    let frames = process_capture(&cap, &corr, &opts, template.as_ref(), None);
    if let Some(c) = &calib {
        if c.thermal.is_some() && frames.iter().any(|f| !f.temp_head_c.is_finite()) {
            warns.push("calibration has a head temperature term but frames have no temp_head_C: not applied to those frames".into());
        }
    }
    light_warnings(&frames, calib.as_ref(), corr.has_flat(), &mut warns);
    // Re-zero on a datum pin (issue #7): its two-edge mid-point gives the centerline now.
    let mut info = edges_io::EdgesInfo {
        z_invalid: cap.z_invalid(),
        z_range_mm: frames
            .iter()
            .filter(|f| f.light.is_some() && f.z_mm.is_finite())
            .map(|f| f.z_mm)
            .fold(None, |r, z| {
                let (a, b) = r.unwrap_or((z, z));
                Some((z.min(a), z.max(b)))
            }),
        ..edges_io::EdgesInfo::new(cap.meta.source)
    };
    if a.get("rezero").is_some() && a.get("ref").is_some() {
        return Err("--rezero and --ref both set the centerline: use one".into());
    }
    let rezero = match a.get("rezero") {
        None => 0.0,
        Some(d) => {
            let c = calib.as_ref().ok_or("--rezero needs --calib")?;
            let (df, source) = aux_edges(a, d, c, noise, &opts, &mut warns)?;
            let (mid, t, nf) = c
                .capture_midpoint(method, &df)
                .ok_or(format!("--rezero {d}: no frame with two clean edges"))?;
            let th = thermal(c, method, t, d)?;
            let centre = a.num::<f64>("rezero-center")?.unwrap_or(0.0);
            let z: f64 = df.iter().map(|f| f.z_mm).sum::<f64>() / df.len() as f64;
            info.datum_z_mm = z.is_finite().then_some(z);
            // The datum pin takes part in every X: a simulated one makes the edges simulated.
            info.source = info.source.with(source);
            let off = mid - th - centre;
            eprintln!(
                "replay: re-zero on {d}: mid-point {mid:.5} mm over {nf} frames, offset {:.2} um",
                off * 1e3
            );
            off
        }
    };
    // Centerline from the spindle flange or the chuck band, angle by angle (issues #143, #150).
    let axis = match a.get("ref") {
        None => None,
        Some(p) => {
            let c = calib.as_ref().ok_or("--ref needs --calib")?;
            let mut r =
                Reference::parse(&std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?)?;
            r.belongs_to(c, method)?;
            let mut read = |d: &str| -> Res<reference::Reading> {
                let (f, s) = aux_edges(a, d, c, noise, &opts, &mut warns)?;
                info.source = info.source.with(s);
                reference::read(&f, c, method).map_err(|e| format!("{d}: {e}"))
            };
            let (on, name) = match (a.get("flange"), a.get("band")) {
                (Some(_), None) => (reference::Surface::Flange, "flange"),
                (None, Some(_)) => (reference::Surface::Band, "band"),
                _ => return Err("--ref needs either --flange or --band".into()),
            };
            let before = read(a.need(name)?)?;
            let after = a.get(&format!("{name}-after")).map(read).transpose()?;
            info.source = info.source.with(r.source);
            let ax = r.axis(on, &before, after.as_ref())?;
            info.datum_z_mm = Some(ax.z_mm);
            info.datum_drift_um = ax.drift_mm.map(|d| d * 1e3);
            if !ax.problems.is_empty() {
                info.datum_invalid = Some(ax.problems.join("; "));
                warns.extend(ax.problems.iter().map(|w| format!("datum not valid: {w}")));
            }
            if frames.iter().any(|f| !f.theta_rad.is_finite()) {
                warns.push("frames without a spindle angle use the mean centerline".into());
            }
            eprintln!(
                "replay: centerline from the {name}: {:+.2} um{}",
                ax.x_c.mean_mm * 1e3,
                info.datum_drift_um
                    .map_or(String::new(), |d| format!(", {d:+.2} um during the scan"))
            );
            if let Some(p) = a.get("ref-out") {
                // A reading that failed a check must not become the new normal.
                if ax.problems.is_empty() {
                    r.last_x_c_mm = Some(ax.last_mm);
                    std::fs::write(p, r.to_json()).map_err(|e| format!("{p}: {e}"))?;
                } else {
                    warns.push(format!(
                        "{p} not written: the {name} reading failed a check"
                    ));
                }
            }
            Some(ax)
        }
    };
    let rows = to_rows_datum(&frames, calib.as_ref(), method, &|th| {
        axis.as_ref().map_or(rezero, |ax| ax.at(th))
    });
    std::fs::write(out, edges_io::encode(&rows, &info)).map_err(|e| format!("{out}: {e}"))?;
    let n_edges: usize = frames.iter().map(|f| f.edges.len()).sum();
    eprintln!(
        "replay: {} frames, {} edges -> {out} (method {})",
        frames.len(),
        n_edges,
        method.as_str()
    );
    for w in warns {
        eprintln!("warning: {w}");
    }
    Ok(())
}

fn warns_print(ctx: &str, w: &[String]) {
    for x in w {
        eprintln!("warning: {ctx}: {x}");
    }
}

fn iso_now() -> String {
    let s = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs() as i64)
        .unwrap_or(0);
    let (days, rem) = (s.div_euclid(86400), s.rem_euclid(86400));
    // Civil-from-days (H. Hinnant, public domain algorithm).
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + i64::from(m <= 2);
    format!(
        "{y:04}-{m:02}-{d:02}T{:02}:{:02}:{:02}Z",
        rem / 3600,
        rem % 3600 / 60,
        rem % 60
    )
}

fn cmd_calibrate(a: &Args) -> Res<()> {
    if a.pos.is_empty() {
        return Err("calibrate: at least one capture directory required".into());
    }
    let ap = a.need("artifacts")?;
    let out = a.need("out")?;
    let max_edges = a.num::<usize>("max-edges")?.unwrap_or(2);
    let set = ArtifactSet::parse(&std::fs::read_to_string(ap).map_err(|e| format!("{ap}: {e}"))?)?;
    let mut warns: Vec<String> = Vec::new();
    struct Item {
        name: String,
        cap: Capture,
        corr: Corrector,
        art: usize,
        sweep: bool,
    }
    let sweeps: Vec<String> = a
        .get("sweep")
        .map(|l| {
            l.split(',')
                .filter(|s| !s.is_empty())
                .map(String::from)
                .collect()
        })
        .unwrap_or_default();
    let mut items = Vec::new();
    let mut noise: Option<NoiseModel> = None;
    for (d, sweep) in (a.pos.iter().map(|d| (d, false))).chain(sweeps.iter().map(|d| (d, true))) {
        let dir = Path::new(d);
        let name = dir
            .file_name()
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_else(|| d.clone());
        let (cap, w) = load(dir)?;
        warns.extend(w.into_iter().map(|x| format!("{name}: {x}")));
        let id = cap
            .meta
            .artifact_id
            .clone()
            .ok_or(format!("{name}: no artifact_id in meta.json"))?;
        let art = set
            .artifacts
            .iter()
            .position(|x| x.id == id)
            .ok_or(format!("{name}: artifact {id:?} not in {ap}"))?;
        let mut cw = Vec::new();
        let (corr, nm) = corrector_for(dir, &cap, a.get("dark"), a.get("flat"), &mut cw)?;
        warns.extend(cw.into_iter().map(|x| format!("{name}: {x}")));
        noise = noise.or(nm);
        items.push(Item {
            name,
            cap,
            corr,
            art,
            sweep,
        });
    }
    // Pass 1: erf fit (collecting ESF samples) and threshold.
    let mut esf = Vec::new();
    let mut per: Vec<BTreeMap<Method, Vec<FrameEdges>>> = Vec::new();
    for it in &mut items {
        it.corr.noise = noise;
        let mut m = BTreeMap::new();
        let o_fit = detect_opts(noise, Method::Fit, max_edges);
        m.insert(
            Method::Fit,
            process_capture(&it.cap, &it.corr, &o_fit, None, Some(&mut esf)),
        );
        let o_thr = detect_opts(noise, Method::Thr, max_edges);
        m.insert(
            Method::Thr,
            process_capture(&it.cap, &it.corr, &o_thr, None, None),
        );
        per.push(m);
    }
    // Template from the pooled ESF samples (if they cover enough phases), rescaled to
    // one width with a per-position width table (issue #42).
    let o = detect_opts(noise, Method::Fit, max_edges);
    let template = Template::build(&esf, o.window(), 0.1);
    if let Some(t) = &template {
        for (it, m) in items.iter().zip(per.iter_mut()) {
            let ot = detect_opts(noise, Method::Tpl, max_edges);
            m.insert(
                Method::Tpl,
                process_capture(&it.cap, &it.corr, &ot, Some(t), None),
            );
        }
    } else {
        warns.push("ESF template not built (samples cover too few subpixel phases); method tpl unavailable".into());
    }
    let caps: Vec<CalCapture> = items
        .iter()
        .zip(per)
        .map(|(it, edges)| CalCapture {
            name: it.name.clone(),
            artifact: &set.artifacts[it.art],
            edges,
            sweep: it.sweep,
        })
        .collect();
    let m0 = &items[0].cap.meta;
    let created = a.get("created").map(String::from).unwrap_or_else(iso_now);
    let mut cal = calibrate(
        &caps,
        &set,
        m0.active_count,
        template,
        noise,
        &m0.params_version,
        items
            .iter()
            .fold(Source::Sensor, |s, it| s.with(it.cap.meta.source)),
        &created,
        warns,
    )?;
    if let Some(list) = a.get("thermal") {
        // Thermal step (issue #7): one datum pin at two or more head temperatures.
        let mut steps = Vec::new();
        for d in list.split(',').filter(|s| !s.is_empty()) {
            let dir = Path::new(d);
            let (cap, w) = load(dir)?;
            warns_print(d, &w);
            cal.source = cal.source.with(cap.meta.source);
            let mut cw = Vec::new();
            let (mut corr, _) = corrector_for(dir, &cap, a.get("dark"), a.get("flat"), &mut cw)?;
            warns_print(d, &cw);
            corr.noise = noise;
            let mut per = BTreeMap::new();
            for m in [Method::Fit, Method::Thr, Method::Tpl] {
                if !cal.maps.contains_key(m.as_str()) {
                    continue;
                }
                let o = detect_opts(noise, m, max_edges);
                let t = if m == Method::Tpl {
                    cal.template.as_ref()
                } else {
                    None
                };
                per.insert(m, process_capture(&cap, &corr, &o, t, None));
            }
            let name = dir
                .file_name()
                .map(|s| s.to_string_lossy().into_owned())
                .unwrap_or_else(|| d.to_string());
            steps.push((name, per));
        }
        cal.fit_thermal(&steps)?;
        if let Some(th) = &cal.thermal {
            for (k, c) in &th.coeffs {
                eprintln!(
                    "  thermal {k}: {:.3} um/K on X ({:.3} um/K on D), T_ref {:.2} C",
                    c.k_mm_per_k * 1e3,
                    2.0 * c.k_mm_per_k * 1e3,
                    th.temp_ref_head_c
                );
            }
        }
    }
    std::fs::write(out, cal.to_json()).map_err(|e| format!("{out}: {e}"))?;
    eprintln!(
        "calibrate: {} captures -> {out} (id {}, methods: {})",
        items.len(),
        cal.id,
        cal.maps.keys().cloned().collect::<Vec<_>>().join(",")
    );
    for (k, m) in &cal.maps {
        eprintln!(
            "  {k}: degree {}, X_c {:.5} mm, fit rms {:.3} um, CV rms {:.3} um",
            m.degree, m.x_c_mm, m.fit_rms_um, m.cv_rms_um
        );
        if let Some(f) = &m.field {
            eprintln!(
                "  {k}: field map from {} swept frames, {} knots, u(X) {:.2} um at most",
                f.n_frames,
                f.u_mm.len(),
                f.u_mm.iter().cloned().fold(0.0, f64::max) * 1e3
            );
        }
    }
    for w in &cal.warnings {
        eprintln!("warning: {w}");
    }
    Ok(())
}

fn cmd_profile(a: &Args) -> Res<()> {
    let f = a.pos.first().ok_or("profile: edges.csv required")?;
    let out = a.need("out")?;
    let text = std::fs::read_to_string(f).map_err(|e| format!("{f}: {e}"))?;
    let rows = edges_io::parse(&text)?;
    let info = edges_io::parse_info(&text)?;
    let calib = match a.get("calib") {
        Some(p) => Some(Calibration::parse(
            &std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?,
        )?),
        None => None,
    };
    let mut o = ProfileOptions::default();
    if let Some(v) = a.num("dz")? {
        o.dz_mm = v;
    }
    if let Some(v) = a.num("min-n")? {
        o.min_n = v;
    }
    if let Some(v) = a.num("shoulder-um")? {
        o.shoulder_um = v;
    }
    let per_length = |key: &str, what: &str| -> Res<Option<(f64, f64)>> {
        let Some(s) = a.get(key) else {
            return Ok(None);
        };
        let v = s.split_once('/').and_then(|(t, l)| {
            Some((t.trim().parse::<f64>().ok()?, l.trim().parse::<f64>().ok()?))
        });
        v.map(Some).ok_or(format!(
            "--{key}: {s:?} is not UM/MM ({what} over length, e.g. 10/300)"
        ))
    };
    o.guideway = per_length("guideway", "straightness")?;
    o.axial.z_scale = per_length("z-scale", "error of the Z axis")?;
    o.axial.part_temp_k = a.num("part-temp")?;
    o.datum_z_mm = a.num("datum-z")?;
    o.surface_ra_um = a.num("surface-ra")?;
    let method = rows.first().ok_or("profile: no edges")?.method;
    let p = profile::build(&rows, &info, &o, calib.as_ref(), method)?;
    std::fs::write(out, p.to_json()).map_err(|e| format!("{out}: {e}"))?;
    eprintln!(
        "profile: {} samples, {} shoulders, {} faces -> {out}",
        p.samples.len(),
        p.shoulders.len(),
        p.faces.len()
    );
    for f in &p.faces {
        eprintln!(
            "face: z {:.3} +- {:.3} mm, r {:.3} -> {:.3}",
            f.z,
            1e-3 * f.u95_z_um,
            f.r_before,
            f.r_after
        );
    }
    for w in &p.warnings {
        eprintln!("warning: {w}");
    }
    Ok(())
}

fn cmd_extend(a: &Args) -> Res<()> {
    let [f1, f2] = a.pos.as_slice() else {
        return Err("extend: two profile.json files required".into());
    };
    let out = a.need("out")?;
    let shift = a.num("shift")?.ok_or("extend: --shift MM required")?;
    let read = |p: &str| {
        let s = std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?;
        Profile::parse(&s).map_err(|e| format!("{p}: {e}"))
    };
    let p = extend(&read(f1)?, &read(f2)?, shift)?;
    std::fs::write(out, p.to_json()).map_err(|e| format!("{out}: {e}"))?;
    let e = p.extend.as_ref().expect("an extended profile says how");
    println!(
        "extended     by {:.3} mm, {:.2} mm seen twice, seam at z {:.2}",
        e.shift_mm,
        e.shared.to - e.shared.from,
        e.seam_z
    );
    println!(
        "centerline   {:+.2} um at the second place, taken off; then the diameters differ by {:+.2} um at most",
        e.centerline_um, e.diameter_difference.max_um
    );
    warns_print("extend", &p.warnings);
    eprintln!("extend: {} samples -> {out}", p.samples.len());
    Ok(())
}

fn cmd_join(a: &Args) -> Res<()> {
    let [f1, f2] = a.pos.as_slice() else {
        return Err("join: two profile.json files required".into());
    };
    let out = a.need("out")?;
    let read = |p: &str| {
        let s = std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?;
        Profile::parse(&s).map_err(|e| format!("{p}: {e}"))
    };
    let o = JoinOptions {
        length_mm: a.num("length")?,
        face_mm: [a.num("face1")?, a.num("face2")?],
        ..Default::default()
    };
    let p = join(&read(f1)?, &read(f2)?, &o)?;
    std::fs::write(out, p.to_json()).map_err(|e| format!("{out}: {e}"))?;
    let j = p.join.as_ref().expect("a joined profile says how");
    println!(
        "joined       {:.2} mm long, {:.2} mm seen twice, seam at z {:.2} (placed by {})",
        j.length_mm,
        j.shared.to - j.shared.from,
        j.seam_z,
        j.found_by
    );
    if let Some(d) = &j.diameter_difference {
        println!(
            "diameters    second scan {:+.2} um on average, {:+.2} um at most, {:+.2} um per 100 mm",
            d.mean_um, d.max_um, d.slope_um_per_100mm
        );
    }
    for (c, which) in j.clamping.iter().zip(["first", "second"]) {
        if let Some(c) = c {
            println!(
                "{which:<12} clamping: runout {:.1} um at the jaws, {:.1} um at the free end, tilt {:.1} um per 100 mm",
                c.runout_jaws_um, c.runout_free_um, c.tilt_um_per_100mm
            );
        }
    }
    warns_print("join", &p.warnings);
    eprintln!("join: {} samples -> {out}", p.samples.len());
    Ok(())
}

fn cmd_ptc(a: &Args) -> Res<()> {
    let out = a.need("out")?;
    let load_all = |dirs: &mut dyn Iterator<Item = &str>, kind: &str| -> Res<Vec<Capture>> {
        dirs.filter(|s| !s.is_empty())
            .map(|d| {
                let (c, w) = load(Path::new(d))?;
                warns_print(d, &w);
                if c.meta.kind != kind {
                    return Err(format!("{d}: kind {:?}, expected {kind:?}", c.meta.kind));
                }
                Ok(c)
            })
            .collect()
    };
    let darks = load_all(&mut a.need("dark")?.split(','), "dark")?;
    let flats = load_all(&mut a.pos.iter().map(String::as_str), "flat")?;
    let p = ptc::analyse(&darks, &flats)?;
    std::fs::write(out, p.to_json()).map_err(|e| format!("{out}: {e}"))?;
    eprintln!(
        "ptc: gain {:.5} ± {:.5} DN/e-, read noise {:.0} e-, full well {}{:.0} ± {:.0} e- -> {out}",
        p.gain_dn_per_e,
        p.u_gain_dn_per_e,
        p.read_noise_e,
        if p.saturated { "" } else { "at least " },
        p.full_well_e,
        p.u_full_well_e
    );
    if let Some(e) = p.plateau_e {
        eprintln!("ptc: signal levels off at {e:.0} e- (full well of the mean pixel)");
    }
    for w in &p.warnings {
        eprintln!("warning: {w}");
    }
    Ok(())
}

fn run() -> Res<()> {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let Some(cmd) = argv.first() else {
        print!("{USAGE}");
        return Err("no command".into());
    };
    if matches!(cmd.as_str(), "-h" | "--help" | "help") {
        print!("{USAGE}");
        return Ok(());
    }
    let a = parse_args(&argv[1..])?;
    a.only_known(cmd)?;
    match cmd.as_str() {
        "info" => cmd_info(&a),
        "record" => cmd_record(&a),
        "linktest" => cmd_linktest(&a),
        "bootloader" => cmd_bootloader(&a),
        "replay" => cmd_replay(&a),
        "calibrate" => cmd_calibrate(&a),
        "profile" => cmd_profile(&a),
        "join" => cmd_join(&a),
        "extend" => cmd_extend(&a),
        "reference" => cmd_reference(&a),
        "ptc" => cmd_ptc(&a),
        "roundness" => cmd_roundness(&a),
        other => Err(format!("unknown command {other:?}\n{USAGE}")),
    }
}

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("intuiscan: {e}");
            ExitCode::FAILURE
        }
    }
}
