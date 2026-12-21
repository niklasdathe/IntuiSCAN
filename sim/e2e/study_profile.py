"""Tasks 4 + 9 — Z traverses of stepped shaft, narrow grooves and taper (2-D partially
coherent image with the field-mask Z slice), processed end-to-end by the ACTUAL Rust
CLI (replay -> profile-v1).  Speed study: the same groove scanned at several traverse
speeds; Z spacing vs optical axial resolution, min groove width, shoulder error,
speed-vs-accuracy.  Predictions only.
"""
from __future__ import annotations

import argparse
import json
import shutil
import time
from pathlib import Path

import numpy as np

from . import campaign as K
from . import params as P
from . import pipeline as PL
from . import scenes as S
from .figstyle import TAG, C, OUT, TEXT2, plt, save

ROOT = Path("/tmp/e2e/" + (TAG + "_" if TAG else "") + "profile")


def scan(b, m, part, z_range, vz, rpm, root, rng, calp, name, dz=0.1, table=None):
    m.vz = vz
    m.rpm = rpm
    n = int((z_range[1] - z_range[0]) / vz * b.frame_rate)
    if table is None:
        o = b.optics
        Xe = 0.5 * float(part.D_at(np.array([z_range[0]]))[0])
        dfc = float(np.asarray(b.rx.info(np.array([Xe]), 0.0)['defocus_obj_mm']).ravel()[0])
        table = S.table_sep(lambda z: 0.5 * part.D_at(z), (z_range[0] - 0.3, z_range[1] + 0.3), o, defocus_mm=dfc)
    shot = S.Shot(n=n, z0=z_range[0], theta0=rng.uniform(0, 6.28))
    path = root / name
    S.capture(b, m, part, shot, path, rng, table=table)
    prof = K.profile(path, calp, "tpl", dz)
    shutil.rmtree(path)
    zs = np.array([s["z"] for s in prof["samples"]])
    r = np.array([s["r_mean"] for s in prof["samples"]])
    fl = np.array([s["flags"] for s in prof["samples"]])
    rt = 0.5 * part.D_at(zs)
    return dict(z=zs.tolist(), r=r.tolist(), flags=fl.tolist(), r_true=rt.tolist(),
                n=[s["n"] for s in prof["samples"]], shoulders=prof.get("shoulders", [])), table


def stats(d, exclude_mm=0.0, feature_z=()):
    z, r, rt, fl = (np.array(d[k]) for k in ("z", "r", "r_true", "flags"))
    ok = (fl == 0) & np.isfinite(r)
    near = np.zeros(len(z), bool)
    for zf in feature_z:
        near |= np.abs(z - zf) < exclude_mm
    e = (r - rt) * 2e3        # diameter error, µm
    sel = ok & ~near
    return {"D_err_rms_um": float(np.sqrt(np.mean(e[sel] ** 2))) if sel.any() else None,
            "D_err_max_um": float(np.max(np.abs(e[sel]))) if sel.any() else None,
            "unflagged_frac": float(ok.mean()), "flagged_but_wrong_gt3um": int(np.sum(ok & near & (np.abs(e) > 3))),
            "n_samples": int(len(z))}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args(argv)
    t0 = time.time()
    p = P.load()
    rng = np.random.default_rng(77)
    b = K.standard_build(p, 1)
    m = K.cal_machine(seed=1)
    root = ROOT
    calp = root / "cal" / "calib.json"
    if not calp.exists():
        K.write_cal_set(b, m, root / "cal", rng)
        K.calibrate(root / "cal")
    S.write_dark_flat(b, root, rng, n=64)
    res = {"backend": PL._backend()}
    slot = P.v(p, "receiver.field_mask_slot_um") / abs(P.v(p, "receiver.magnification"))
    res["slice_um"] = slot
    vz0, rpm0 = 0.5, 300.0
    parts = {
        "stepped shaft 20 -> 14 at z = -8": (S.Part("stepped", D=20.0, steps=((-8.0, 0.0, 14.0),)), (-11.0, -5.0), [-8.0]),
        "narrow groove 0.3 x 0.3 mm": (S.Part("groove", D=20.0, groove=(-8.0, 0.3, 0.3)), (-10.0, -6.0), [-8.15, -7.85]),
        "groove 1.0 x 0.3 mm": (S.Part("groove", D=20.0, groove=(-8.0, 1.0, 0.3)), (-10.0, -6.0), [-8.5, -7.5]),
        "taper 2° half angle": (S.Part("taper", D=20.0, taper_half_rad=np.radians(2.0)), (-11.0, -5.0), []),
    }
    res["parts"] = {}
    tables = {}
    for name, (part, zr, feat) in parts.items():
        d, tables[name] = scan(b, m, part, zr, vz0, rpm0, root, rng, calp, "s")
        d["stats"] = stats(d, 0.25, feat)
        d["features_z"] = feat
        res["parts"][name] = d
        print(f"  {name}: {d['stats']} ({time.time()-t0:.0f} s)", flush=True)
    # speed: narrow groove and plain cylinder at several speeds
    speeds = (0.25, 1.0, 3.0) if a.quick else (0.1, 0.25, 0.5, 1.0, 2.0, 3.0, 5.0)
    res["speed"] = {}
    name = "groove 1.0 x 0.3 mm"
    part, zr, feat = parts[name]
    for vz in speeds:
        for rpm in (300.0, 600.0):
            dz = max(0.1, round(vz * 60 / rpm / 0.75 + 0.0499, 1))   # >= 3/4 rev per bin
            d, _ = scan(b, m, part, zr, vz, rpm, root, rng, calp, "v", dz=dz, table=tables[name])
            d["stats"] = stats(d, 0.25 + dz, feat)
            d["dz"] = dz
            res["speed"][f"{vz} mm/s, {rpm:g} rpm"] = d
            print(f"  speed {vz} {rpm}: dz {dz} {d['stats']}", flush=True)
    (OUT / "profile.json").write_text(json.dumps(res, indent=1, default=float))
    # figures
    fig, ax = plt.subplots(1, 4, figsize=(14, 3.4))
    for i, (name, d) in enumerate(res["parts"].items()):
        z, r, rt, fl = (np.array(d[k]) for k in ("z", "r", "r_true", "flags"))
        ax[i].plot(z, rt, color=TEXT2, lw=1, label="true radius")
        ok = fl == 0
        ax[i].plot(z[ok], r[ok], "o", ms=2.5, color=C[0], label="profile-v1 r_mean (unflagged)")
        ax[i].plot(z[~ok], r[~ok], "x", ms=3, color=C[1], label="flagged")
        ax[i].set(title=name, xlabel="z (mm)", ylabel="r (mm)")
        st = d["stats"]
        ax[i].text(0.02, 0.04, f"D err rms {st['D_err_rms_um']:.2f} µm (unflagged, ±0.25 mm from features excluded)",
                   transform=ax[i].transAxes, fontsize=6, color=TEXT2)
        if i == 0:
            ax[i].legend(fontsize=6)
    save(fig, "profiles.png")
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.4))
    for j, rpm in enumerate((300.0, 600.0)):
        ks = [f"{v} mm/s, {rpm:g} rpm" for v in speeds]
        ax[0].semilogx(speeds, [res["speed"][k]["stats"]["D_err_rms_um"] or np.nan for k in ks], "o-", color=C[j],
                       label=f"{rpm:g} r/min")
        ax[1].semilogx(speeds, [res["speed"][k]["dz"] for k in ks], "o-", color=C[j], label=f"bin Δz, {rpm:g} r/min")
    ax[0].axhline(3, color=TEXT2, ls="--", lw=0.8)
    ax[0].set(title="speed vs accuracy (groove 1.0 × 0.3 mm on Ø20)", xlabel="traverse v_z (mm/s)",
              ylabel="D error rms, unflagged bins (µm)")
    ax[0].legend(fontsize=7)
    ax[1].axhline(slot * 1e-3, color=TEXT2, ls="--", lw=0.8)
    ax[1].text(speeds[0], slot * 1.05e-3, "object Z slice", fontsize=6, color=TEXT2)
    ax[1].set(title="Z bin needed for ≥ ¾ rev per bin", xlabel="traverse v_z (mm/s)", ylabel="Δz (mm)")
    ax[1].legend(fontsize=7)
    save(fig, "speed.png")
    print(f"[profile] done ({time.time()-t0:.0f} s)")


if __name__ == "__main__":
    main()
