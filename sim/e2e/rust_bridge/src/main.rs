//! e2e-bridge: file-level driver of intuiscan-core for the simulation (sim/e2e).
//!
//!   e2e-bridge edges <capture> [--method fit|thr|tpl] [--calib calib.json]   -> edges-v1 CSV
//!   e2e-bridge calibrate --artifacts a.json --out calib.json <capture>...
//!
//! Reads raw-v1 (meta.json, frames.u16, aux.csv) and the dark/flat captures named in
//! meta.json. Never opens truth.json.
use intuiscan_core::calib::{calibrate, ArtifactSet, CalCapture, Calibration};
use intuiscan_core::edge::{DetectOptions, Method, Template};
use intuiscan_core::edges_io;
use intuiscan_core::pipeline::{process_capture, to_rows};
use intuiscan_core::preprocess::{estimate_noise, mean_light, Corrector};
use intuiscan_core::raw::Capture;
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

fn load(dir: &Path) -> Capture {
    let meta = std::fs::read_to_string(dir.join("meta.json")).expect("meta.json");
    let fr = std::fs::read(dir.join("frames.u16")).expect("frames.u16");
    let aux = std::fs::read_to_string(dir.join("aux.csv")).ok();
    Capture::from_parts(&meta, &fr, aux.as_deref()).expect("raw-v1").0
}

fn corrector(dir: &Path, cap: &Capture) -> Corrector {
    let d = cap.meta.dark_capture.as_ref().map(|p| load(&dir.join(p)));
    let f = cap.meta.flat_capture.as_ref().map(|p| load(&dir.join(p)));
    let noise = match (&d, &f) {
        (Some(d), Some(f)) => estimate_noise(&d.meta, &d.frames, &f.frames),
        _ => None,
    };
    Corrector::new(
        d.as_ref().map(|d| mean_light(&d.meta, &d.frames)),
        f.as_ref().map(|f| mean_light(&f.meta, &f.frames)),
        noise,
    )
}

fn opts(m: Method, corr: &Corrector) -> DetectOptions {
    DetectOptions { method: m, noise: corr.noise, max_edges: 4, ..Default::default() }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let get = |k: &str| a.iter().position(|x| x == k).map(|i| a[i + 1].clone());
    match a.get(1).map(|s| s.as_str()) {
        Some("edges") => {
            let dir = PathBuf::from(&a[2]);
            let m = Method::parse(&get("--method").unwrap_or("fit".into())).expect("method");
            let calib = get("--calib").map(|p| Calibration::parse(&std::fs::read_to_string(p).unwrap()).unwrap());
            let cap = load(&dir);
            let corr = corrector(&dir, &cap);
            let tpl: Option<&Template> = calib.as_ref().and_then(|c| c.template.as_ref());
            if m == Method::Tpl && tpl.is_none() {
                eprintln!("tpl needs a calibration with a template");
                std::process::exit(2);
            }
            let fe = process_capture(&cap, &corr, &opts(m, &corr), tpl, None);
            print!("{}", edges_io::encode(&to_rows(&fe, calib.as_ref(), m)));
        }
        Some("calibrate") => {
            let set = ArtifactSet::parse(&std::fs::read_to_string(get("--artifacts").unwrap()).unwrap()).unwrap();
            let out = get("--out").unwrap();
            let skip: Vec<usize> = a.iter().enumerate().filter(|(_, x)| x.starts_with("--")).flat_map(|(i, _)| [i, i + 1]).collect();
            let dirs: Vec<PathBuf> = a.iter().enumerate().skip(2).filter(|(i, _)| !skip.contains(i)).map(|(_, x)| PathBuf::from(x)).collect();
            let mut caps = Vec::new();
            let mut esf = Vec::new();
            let mut active = 3648;
            let mut pv = String::new();
            let mut noise = None;
            let mut per: Vec<(String, String, BTreeMap<Method, Vec<_>>)> = Vec::new();
            for d in &dirs {
                let cap = load(d);
                active = cap.meta.active_count;
                pv = cap.meta.params_version.clone();
                let corr = corrector(d, &cap);
                noise = noise.or(corr.noise);
                let name = d.file_name().unwrap().to_string_lossy().to_string();
                let id = set.captures.get(&name).cloned().or(cap.meta.artifact_id.clone()).expect("artifact id");
                let mut m = BTreeMap::new();
                m.insert(Method::Fit, process_capture(&cap, &corr, &opts(Method::Fit, &corr), None, Some(&mut esf)));
                m.insert(Method::Thr, process_capture(&cap, &corr, &opts(Method::Thr, &corr), None, None));
                per.push((name, id, m));
            }
            let n_e = esf.len() / 21;
            let tpl = Template::from_samples(&esf, 10.0, 0.05, 2.0, n_e.max(1));
            // second pass with the template
            for (i, d) in dirs.iter().enumerate() {
                if let Some(t) = &tpl {
                    let cap = load(d);
                    let corr = corrector(d, &cap);
                    let fe = process_capture(&cap, &corr, &opts(Method::Tpl, &corr), Some(t), None);
                    per[i].2.insert(Method::Tpl, fe);
                }
            }
            for (name, id, m) in per {
                let art = set.get(&id).expect("artifact in set");
                caps.push(CalCapture { name, artifact: art, edges: m });
            }
            let c = calibrate(&caps, &set, active, tpl, noise, &pv, "sim", Vec::new()).expect("calibrate");
            std::fs::write(out, c.to_json()).unwrap();
        }
        _ => {
            eprintln!("usage: e2e-bridge edges <capture> [--method m] [--calib c] | calibrate --artifacts a --out c <caps>...");
            std::process::exit(2);
        }
    }
}
