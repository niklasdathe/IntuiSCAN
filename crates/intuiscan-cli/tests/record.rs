//! `intuiscan record` against two emulated boards on pseudo-terminals.
//!
//! This checks our side of the link only. Neither board nor its firmware exists: the
//! emulators follow docs/electronics/design.md §2 (12-byte Rossel command, 3694 × u16 per
//! frame) and docs/formats/aux-stream-v1.md.
#![cfg(unix)]

use intuiscan_acq::capture_io::read_capture;
use intuiscan_acq::pico::encode_line;
use intuiscan_core::raw::{aux_flags, AuxRow, Source};
use std::fs::File;
use std::io::{Read, Write};
use std::os::fd::FromRawFd;
use std::process::Command;

/// Master side of a new pseudo-terminal and the path of its slave. POSIX.1-2017
/// `posix_openpt`, `grantpt`, `unlockpt`, `ptsname`.
fn pty() -> (File, String) {
    // SAFETY: plain libc calls on a descriptor we own; ptsname's buffer is copied at once,
    // and this file has one test, so no other thread calls it.
    unsafe {
        let fd = libc::posix_openpt(libc::O_RDWR | libc::O_NOCTTY);
        assert!(fd >= 0);
        assert_eq!(libc::grantpt(fd), 0);
        assert_eq!(libc::unlockpt(fd), 0);
        let name = std::ffi::CStr::from_ptr(libc::ptsname(fd));
        let name = name.to_str().unwrap().to_owned();
        (File::from_raw_fd(fd), name)
    }
}

#[test]
fn records_two_streams_and_marks_the_lost_row() {
    // Reference: docs/formats/raw-v1.md and aux-stream-v1.md: pixels and counts must come
    // back unchanged, paired by frame number; frame 3's line is damaged on the way.
    const N: u64 = 6;
    let (mut ccd, ccd_path) = pty();
    let (mut pico, pico_path) = pty();
    let (go, started) = std::sync::mpsc::channel();
    let sensor = std::thread::spawn(move || {
        let mut cmd = [0u8; 12];
        ccd.read_exact(&mut cmd).unwrap();
        go.send(()).unwrap();
        for f in 0..N as u16 {
            // All byte values, so that a port that is not raw would show.
            let b: Vec<u8> = (0..3694u16)
                .flat_map(|i| (i.wrapping_mul(17) ^ f).to_le_bytes())
                .collect();
            ccd.write_all(&b).unwrap();
        }
        (ccd, cmd)
    });
    let sync = std::thread::spawn(move || {
        started.recv().unwrap();
        for f in 0..N {
            let mut l = encode_line(&AuxRow {
                frame: f,
                t_us: f as f64 * 8000.0,
                z_counts: -1000 - f as i64,
                theta_counts: 100 * f as i64,
                exposure_us: 1000.0,
                led_ma: 350.0,
                temp_head_c: 22.0,
                temp_lens_c: 22.0,
                flags: 0,
            });
            if f == 3 {
                l = l.replace("-1003", "-7003");
            }
            pico.write_all(format!("{l}\r\n").as_bytes()).unwrap();
        }
        pico
    });
    let out = std::env::temp_dir().join(format!("intuiscan_record_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&out);
    let args = [
        "record",
        "--ccd",
        &ccd_path,
        "--aux",
        &pico_path,
        "--out",
        out.to_str().unwrap(),
        "--frames",
        "6",
        "--exposure-us",
        "1000",
        "--z-um-per-count",
        "1",
        "--theta-counts-per-rev",
        "2400",
    ];
    let run = || {
        Command::new(env!("CARGO_BIN_EXE_intuiscan"))
            .args(args)
            .output()
            .unwrap()
    };
    let r = run();
    let log = String::from_utf8_lossy(&r.stderr).into_owned();
    assert!(r.status.success(), "{log}");
    let (_ccd, cmd) = sensor.join().unwrap();
    let _pico = sync.join().unwrap();
    // t_int = SH / 2 MHz: 1000 µs = 2000 ticks (design.md §2).
    assert_eq!(&cmd[..6], &[0x45, 0x52, 0xD0, 0x07, 0, 0]);
    let (cap, warn) = read_capture(&out).unwrap();
    assert!(warn.is_empty(), "{warn:?}");
    assert_eq!(cap.meta.source, Source::Sensor);
    assert_eq!(cap.frames.len(), N as usize);
    for f in 0..N as usize {
        let ok = (0..3694u16).all(|i| cap.frames[f][i as usize] == i.wrapping_mul(17) ^ f as u16);
        assert!(ok, "pixels of frame {f}");
        assert_eq!(cap.aux[f].frame, f as u64);
        if f == 3 {
            assert_ne!(cap.aux[f].flags & aux_flags::AUX_MISSING, 0);
            assert!(cap.z_mm(f).is_nan() && cap.theta_rad(f).is_nan());
        } else {
            assert_eq!(cap.aux[f].flags, 0);
            assert!((cap.z_mm(f) + 1.0 + f as f64 * 1e-3).abs() < 1e-12);
            assert_eq!(cap.aux[f].theta_counts, 100 * f as i64);
        }
    }
    assert!(
        log.contains("1 damaged lines") && log.contains("(1 without"),
        "{log}"
    );
    // The test pattern uses all 16 bits, which a 12-bit ADC cannot send.
    assert!(log.contains("pixel values above 4095"), "{log}");
    // A capture is never overwritten.
    assert!(!run().status.success());
    let _ = std::fs::remove_dir_all(&out);
}
