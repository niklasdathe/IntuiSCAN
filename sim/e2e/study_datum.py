"""Task 8 — datum analysis for the one-edge head: D = 2·(X_edge − X_c).

Part A (kinematic, no rendering): how X_c(z, t) moves (headstock warm-up, head
temperature -> optics shift + bracket, carriage straightness, spindle error motion) and
what each datum strategy leaves on D.  Uses the same Machine / Build thermal models as
the rendered scenes.  Part B (rendered, ACTUAL Rust estimator): mapping X_c along Z with
a rotating ground rod whose two edges are both in the field.  Predictions only.
"""
from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path

import numpy as np

from . import campaign as K
from . import params as P
from . import pipeline as PL
from . import scenes as S
from .figstyle import TAG, C, OUT, TEXT2, plt, save

ROOT = Path("/tmp/e2e/" + (TAG + "_" if TAG else "") + "datum")


def optics_shift_um_per_K(p, seed=1):
    """Common-mode image shift (object space) per K of uniform head temperature, from the
    optics workstream's thermal model (receiver.perturb_thermal) at X = 10 mm, plus the
    sensor-mount term of scenes.Build."""
    from .optics_model import Receiver
    r = Receiver.build(p, seed=seed, model="trace")
    X = np.array([0.0, 10.0, 25.0, 50.0])
    fx = P.v(p, "receiver.field_X_mm")
    X = X[(X >= fx[0]) & (X <= fx[1])]          # only points inside the field (TLS-1: all four)
    du = (r.thermal(1.0).u_px(X) - r.u_px(X))
    scale = np.gradient(X, r.u_px(X))
    return (du * scale * 1e3).tolist(), X.tolist()


def kinematic(p, res):
    b = S.Build.__dataclass_fields__
    bracket = b["bracket_um_per_K"].default
    sens = b["sensor_lat_um_per_K"].default / abs(P.v(p, "receiver.magnification"))   # image -> object space
    opt, Xs = optics_shift_um_per_K(p)
    # apparent X_edge shift per K (one edge), signs as rendered in scenes.Build.render /
    # scenes.capture: optics (traced) + sensor mount (+u) - bracket (axis moves -X)
    head_um_per_K = float(np.mean(opt)) + sens - bracket
    res["thermal"] = {"optics_shift_um_per_K_at_X": dict(zip(map(str, Xs), opt)),
                      "bracket_um_per_K": bracket, "sensor_mount_um_per_K_obj": sens,
                      "one_edge_X_shift_um_per_K": head_um_per_K,
                      "two_edge_D_change_um_per_K_at_D4.5": float((opt[1] - opt[0]) / 10.0 * 4.5)}
    # ---- time: machine started cold, calibrated after 'tw' warm-up, measured for 2 h
    drift_K_h = P.v(p, "mechanics.ambient_drift_K_per_h")
    hs = P.v(p, "machine.headstock_thermal_drift_um")
    tau = 1800.0
    t = np.linspace(0, 7200, 241)
    strategies = {}
    for tw in (0.0, 1800.0, 4 * 3600.0):
        m = S.Machine(headstock_drift_um=hs, headstock_tau_s=tau, t_since_start_s=tw)
        xc = m.headstock(t) - m.headstock(0.0)
        dT = drift_K_h * t / 3600.0                       # head follows ambient
        x_edge_err = head_um_per_K * 1e-3 * dT            # apparent shift of the edge
        D_frozen = 2 * (x_edge_err - xc) * 1e3
        strategies[f"frozen X_c, calibrated after {tw/3600:g} h warm-up"] = D_frozen.tolist()
    # re-zero on a datum pin every 15 min (after 4 h warm-up): saw-tooth residual
    m = S.Machine(headstock_drift_um=hs, headstock_tau_s=tau, t_since_start_s=4 * 3600.0)
    per = 900.0
    tz = np.floor(t / per) * per
    xc = m.headstock(t) - m.headstock(tz)
    dT = drift_K_h * (t - tz) / 3600.0
    strategies["re-zero on datum pin every 15 min"] = (2 * (head_um_per_K * 1e-3 * dT - xc) * 1e3).tolist()
    # proposed fixed reference blade on the receiver: removes the optics/sensor part,
    # leaves bracket + headstock
    dT = drift_K_h * t / 3600.0
    xc = m.headstock(t) - m.headstock(0.0)
    strategies["frozen X_c + head reference blade (proposed)"] = (2 * (-bracket * 1e-3 * dT - xc) * 1e3).tolist()
    res["time"] = {"t_s": t.tolist(), "strategies": strategies, "ambient_K_per_h": drift_K_h}
    # ---- Z: carriage straightness
    zs = np.linspace(-300, 0, 301)
    st = P.v(p, "machine.carriage_straightness_um_per_300mm")
    errs = []
    for seed in range(20):
        m = S.Machine(seed=seed, straight_um_per_300=st)
        s = m.straightness(zs)
        s = s - np.interp(-10.0, zs, s)                  # calibrated at z = -10
        errs.append(2 * s * 1e3)
    errs = np.array(errs)
    res["z"] = {"z": zs.tolist(), "D_err_um_p95_abs": np.percentile(np.abs(errs), 95, axis=0).tolist(),
                "example": errs[0].tolist(), "straightness_um_per_300": st}
    # ---- half-revolution pairing in a moving scan
    pair = {}
    for rpm in (60, 120, 300, 600):
        for vz in (0.1, 0.5, 1.0, 2.0):
            pair[f"{rpm} rpm, {vz} mm/s"] = vz * 60.0 / rpm / 2 * 1e3      # µm
    res["pairing_dz_um"] = pair
    # error near a shoulder for a pair straddling it: whole step height appears for
    # |z - z_s| < dz/2 + slice/2 + blur
    slot = P.v(p, "receiver.field_mask_slot_um") / abs(P.v(p, "receiver.magnification"))
    res["slice_um"] = slot
    # ---- eccentricity / lobing: what each method reports (closed form)
    e, a3, R = 0.05, 0.003, 10.0
    th = np.linspace(0, 2 * np.pi, 3601)[:-1]
    h = R + a3 * np.cos(3 * th)                          # support of a 3-lobe (small amplitude)
    top = e * np.sin(th) + h                             # X_top - X_c
    pair2 = (top + np.roll(top, -len(th) // 2)) / 2      # opposite-angle pair (same edge)
    two = h + (R + a3 * np.cos(3 * (th + np.pi)))        # simultaneous opposing edges
    res["shape"] = {"one_edge_theta_mean_D": float(2 * top.mean()), "one_edge_D_range_um": float(2 * np.ptp(top) * 1e3),
                    "pair_D_range_um": float(2 * np.ptp(pair2) * 1e3), "two_edge_D_range_um": float(np.ptp(two) * 1e3),
                    "note": "3-lobe 3 µm: one edge with a stable X_c sees the lobes (radial, like a roundness instrument); "
                            "opposite-angle pairs and two-edge widths see a constant diameter (odd lobes, ISO 12181-1 two-point)"}


def rod_mapping(p, res, quick):
    """X_c(z) mapping: rotating ground rod D 4.5 mm (both edges in view) with 20 µm bow,
    stations along Z, mid-line (X_top + X_bot)/2 averaged over one revolution."""
    rng = np.random.default_rng(42)
    b = K.standard_build(p, 1)
    m = K.cal_machine(seed=3, rpm=300.0)
    root = ROOT / "rod"
    K.write_cal_set(b, m, root / "cal", rng)
    K.calibrate(root / "cal")
    calp = root / "cal" / "calib.json"
    S.write_dark_flat(b, root / "t", rng, n=64)
    zs = np.linspace(-150, -10, 8 if quick else 15)
    est, tru = [], []
    for i, z in enumerate(zs):
        # rod bow rotates with the spindle: centre offset 20 µm*(bow shape) -> eccentricity
        bow = 0.020 * np.sin(np.pi * (z + 150) / 160)
        part = S.Part("pin", D=4.5, ecc_mm=bow)
        path = root / "t" / f"s{i}"
        S.capture(b, m, part, S.Shot(n=25, z0=z, theta0=rng.uniform(0, 6.28)), path, rng)
        e = PL.edges(path, "tpl", calp)
        _, top, bot = PL.per_frame(e)
        est.append(np.nanmean((top + bot) / 2))
        tr = json.loads((path / "truth.json").read_text())
        tru.append(np.mean([f["x_c_mm"] for f in tr["frames"]]))
        shutil.rmtree(path)
    est, tru = np.array(est), np.array(tru)
    # both relative to the calibration station (z = -10)
    res["rod"] = {"z": zs.tolist(), "Xc_est_um": ((est - est[-1]) * 1e3).tolist(),
                  "Xc_true_um": ((tru - tru[-1]) * 1e3).tolist(),
                  "map_error_rms_um": float(np.std((est - est[-1]) - (tru - tru[-1])) * 1e3)}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args(argv)
    p = P.load()
    res = {"backend": PL._backend()}
    kinematic(p, res)
    rod_mapping(p, res, a.quick)
    (OUT / "datum.json").write_text(json.dumps(res, indent=1, default=float))
    fig, ax = plt.subplots(1, 3, figsize=(12.5, 3.6))
    t = np.array(res["time"]["t_s"]) / 60
    for i, (k, v) in enumerate(res["time"]["strategies"].items()):
        ax[0].plot(t, v, color=C[i], label=k)
    ax[0].axhspan(-3, 3, color="#eeeeee", zorder=-1)
    ax[0].set(title=f"D error from datum drift vs time\n(head follows ambient {res['time']['ambient_K_per_h']} K/h)",
              xlabel="time after calibration (min)", ylabel="D error (µm)")
    ax[0].legend(fontsize=6)
    z = np.array(res["z"]["z"])
    ax[1].plot(z, res["z"]["D_err_um_p95_abs"], color=C[0], label="frozen X_c: 95th pct |error| (20 machines)")
    ax[1].plot(z, res["z"]["example"], color=C[1], lw=1, label="one machine")
    rz = res["rod"]
    ax[1].plot(rz["z"], 2 * (np.array(rz["Xc_est_um"]) - np.array(rz["Xc_true_um"])), "o", color=C[2],
               label=f"after rod mapping (rendered, Rust tpl): rms {2*rz['map_error_rms_um']:.2f} µm on D")
    ax[1].axhspan(-3, 3, color="#eeeeee", zorder=-1)
    ax[1].set(title=f"D error from carriage straightness ({res['z']['straightness_um_per_300']} µm/300 mm)",
              xlabel="Z (mm)", ylabel="D error (µm)")
    ax[1].legend(fontsize=6)
    rpms = (60, 120, 300, 600)
    for i, vz in enumerate((0.1, 0.5, 1.0, 2.0)):
        ax[2].loglog(rpms, [res["pairing_dz_um"][f"{r} rpm, {vz} mm/s"] for r in rpms], "o-", color=C[i], label=f"v_z = {vz} mm/s")
    ax[2].axhline(res["slice_um"], color=TEXT2, ls="--", lw=0.8)
    ax[2].text(60, res["slice_um"] * 1.1, f"object Z slice {res['slice_um']:.0f} µm", fontsize=6, color=TEXT2)
    ax[2].set(title="half-revolution pairing: Z mismatch v_z·T_rev/2", xlabel="spindle speed (r/min)", ylabel="Δz (µm)")
    ax[2].legend(fontsize=6)
    save(fig, "datum.png")
    print(json.dumps({k: res[k] for k in ("thermal", "shape", "slice_um")}, indent=1, default=float))
    print("rod map rms", res["rod"]["map_error_rms_um"])


if __name__ == "__main__":
    main()
