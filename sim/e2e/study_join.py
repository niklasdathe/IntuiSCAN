"""Issue #191: a 171 mm shaft with two shoulders, scanned, turned around and scanned again,
joined by the ACTUAL Rust CLI (replay -> profile -> join). The scanner reaches 151 mm from
the jaws, so each scan misses the 20 mm that sit in them. The second clamping is off centre
and tilted. Run once with the slide's straightness mapped and once without.
Predictions only.   python3 -m sim.e2e.study_join
"""
from __future__ import annotations

import dataclasses
import json
import multiprocessing as mp
import shutil
import subprocess
import time
from pathlib import Path

import numpy as np

from . import campaign as K
from . import params as P
from . import pipeline as PL
from . import scenes as S
from .figstyle import C, OUT, TAG, TEXT2, plt, save

ROOT = Path("/tmp/e2e/join")
L, REACH, PAST = 171.0, 151.0, 0.6       # mm; PAST: how far the scan runs beyond the free end
STEPS = ((0.0, 40.0, 14.0), (40.0, 121.0, 20.0), (121.0, L, 16.0))   # from the front face
VZ, RPM = 1.0, 604.0                     # mm/s, r/min: one turn per 0.1 mm, no repeated angles
FACE2 = 0.337                            # Z of the free face in the second clamping (mm)
SCANS = {"first": dict(face=0.0, ecc_mm=0.008, ecc_phase=0.4),
         "second": dict(face=FACE2, ecc_mm=0.025, ecc_phase=2.1, ecc_slope=1e-4)}


@dataclasses.dataclass
class LongTable:
    """Slot image of a long stepped shaft that ends at `face`: the 2-D table of
    scenes.table_sep within 1.5 mm of each shoulder, the 1-D edge elsewhere; at the free end
    the slot sees part shaft, part open beam."""
    part: S.Part
    face: float
    edge: tuple
    near: list          # (z of the shoulder, Table2D)
    lsf: tuple          # Z line spread of the pupil: offsets (mm), weights

    @classmethod
    def build(cls, b, part, face, shoulders):
        X = float(part.D_at(np.array([shoulders[0]]))[0]) / 2
        dfc = float(np.asarray(b.rx.info(np.array([X]), 0.0)["defocus_obj_mm"]).ravel()[0])
        o = b.optics
        near = [(z, S.table_sep(lambda z: 0.5 * part.D_at(z), (z - 1.5, z + 1.5), o, defocus_mm=dfc))
                for z in shoulders]
        zz = np.arange(-0.4, 0.4, 0.004)
        w = np.sinc(2 / (o.lam0 * 1e-6) * o.NA * zz) ** 2
        return cls(part, face, S.knife_table(o, float(np.round(dfc * 2) / 2)), near, (zz, w / w.sum()))

    def slot(self, z, slot_mm):
        for zs, t in self.near:
            if abs(z - zs) < 1.3:
                return t.slot(z, slot_mm)
        s, E = self.edge
        x = np.arange(-1.0, 1.0, 0.001)
        img = np.interp(x, s, E, left=0.0, right=1.0)
        u = z + np.linspace(-0.5, 0.5, 41)[:, None] * slot_mm + self.lsf[0]
        on = float(((u < self.face) * self.lsf[1]).sum(axis=1).mean())
        # left of the table the image is dark: 0 on the shaft, open beam beyond the end
        x = np.concatenate([[-60.0], x + 0.5 * float(self.part.D_at(np.array([min(z, self.face - 1e-6)]))[0])])
        return x, on * np.concatenate([[0.0], img]) + (1 - on)


def make(which):
    c = SCANS[which]
    st = STEPS if which == "first" else tuple((L - b, L - a, D) for a, b, D in STEPS)
    zs = tuple((c["face"] - b, c["face"] - a, D) for a, b, D in st)
    part = S.Part("shaft", D=st[0][2], steps=zs, ecc_mm=c["ecc_mm"], ecc_phase=c["ecc_phase"],
                  ecc_slope=c.get("ecc_slope", 0.0))
    inner = [c["face"] - a for a, _, _ in st if 0 < a < REACH - 2]
    return part, c["face"], inner


def cli(*args):
    r = subprocess.run([str(PL.CLI), *map(str, args)], capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(r.stderr)
    return r.stdout


_SCENE: tuple = ()     # what the forked processes inherit; the traced optics cannot be sent


def _chunk(job):
    shot, seed = job
    b, m, part, table = _SCENE
    fr, aux, _ = S.capture(b, m, part, shot, None, np.random.default_rng(seed), table=table, write=False)
    return fr, aux


def capture(b, m, part, shot, path, seed, table, jobs=4, size=600):
    """scenes.capture of a long traverse in pieces, one process per core."""
    global _SCENE
    _SCENE = (b, m, part, table)
    work = []
    for k in range(0, shot.n, size):
        t = k / b.frame_rate
        work.append((dataclasses.replace(
            shot, n=min(size, shot.n - k), z0=shot.z0 + m.vz * t, t0_s=shot.t0_s + t,
            theta0=shot.theta0 + 2 * np.pi * m.rpm / 60 * t), (int(seed), k)))
    with mp.get_context("fork").Pool(jobs) as pool:
        parts = pool.map(_chunk, work, chunksize=1)
    aux = [dict(a, frame=a["frame"] + i * size, t_us=a["t_us"] + int(i * size / b.frame_rate * 1e6))
           for i, (_, rows) in enumerate(parts) for a in rows]
    meta = S.meta_dict(b, "measure", z_um_per_count=m.z_um_per_count, theta_counts_per_rev=float(m.enc_cpr),
                       dark_capture=shot.dark_ref, flat_capture=shot.flat_ref)
    S.write_capture(path, [f for fr, _ in parts for f in fr], aux, meta, None)


def cache_optics(b):
    """The ray trace asks for the same field point in every frame: trace it once."""
    info, seen = b.rx.info, {}

    def once(X, Y):
        k = (tuple(np.ravel(X)), float(Y))
        if k not in seen:
            seen[k] = info(X, Y)
        return seen[k]
    b.rx.info = once


def true_r(z):
    s = -np.asarray(z)
    return np.select([s < STEPS[0][1], s < STEPS[1][1]], [STEPS[0][2] / 2, STEPS[1][2] / 2], STEPS[2][2] / 2)


def one(b, straight_um, calp, rng, t0):
    out = []
    for i, which in enumerate(SCANS):
        part, face, inner = make(which)
        m = K.cal_machine(seed=1, straight_um_per_300=straight_um, rpm=RPM, vz=VZ)
        shot = S.Shot(n=int((REACH + PAST) / VZ * b.frame_rate), z0=face - REACH, theta0=rng.uniform(0, 6.28),
                      t0_s=600.0 * i)
        path = ROOT / which
        capture(b, m, part, shot, path, rng.integers(1 << 30), LongTable.build(b, part, face, inner))
        (ROOT / f"{which}.json").write_text(json.dumps(K.profile(path, calp, "tpl")))
        shutil.rmtree(path)
        out.append(ROOT / f"{which}.json")
        print(f"  {which} scan ({time.time() - t0:.0f} s)", flush=True)
    text = cli("join", *out, "--out", ROOT / "joined.json")
    print(text)
    p = json.loads((ROOT / "joined.json").read_text())
    g = {k: np.array([s[k] for s in p["samples"]]) for k in ("z", "r_mean", "flags")}
    far = np.all([np.abs(g["z"] + s) > 0.25 for s in (0, STEPS[0][1], STEPS[1][1], L)], axis=0)
    e = 2e3 * (g["r_mean"] - true_r(g["z"]))
    ok = (g["flags"] == 0) & far
    j = p["join"]
    return {"straightness_um_per_300mm": straight_um, "join": j,
            "offset_error_um": 1e3 * (j["offset_mm"] - (FACE2 - L)),
            "D_err_rms_um": float(np.sqrt(np.mean(e[ok] ** 2))), "D_err_max_um": float(np.abs(e[ok]).max()),
            "unflagged_frac": float((g["flags"] == 0).mean()),
            "unflagged_near_edges_max_um": float(np.abs(e[(g["flags"] == 0) & ~far]).max(initial=0)),
            "shoulders": p["shoulders"], "warnings": p["warnings"],
            "z": g["z"].tolist(), "D_err_um": e.tolist(), "flags": g["flags"].tolist(),
            "scans": [json.loads(q.read_text()) for q in out]}


def main(argv=None):
    t0 = time.time()
    rng = np.random.default_rng(191)
    b = K.standard_build(P.load(), 1)
    cache_optics(b)
    cal = ROOT / "cal"
    K.write_cal_set(b, K.cal_machine(seed=1, straight_um_per_300=0.0), cal, rng)
    K.calibrate(cal)
    S.write_dark_flat(b, ROOT, rng, n=64)
    res = {}
    for name, um in (("slide mapped", 0.0), ("slide not mapped, 10 µm/300 mm", 10.0)):
        d = res[name] = one(b, um, cal / "calib.json", rng, t0)
        print(name, {k: v for k, v in d.items() if k not in ("z", "D_err_um", "flags", "scans")}, flush=True)
    figure(res)
    keep = {n: {k: v for k, v in d.items() if k not in ("z", "D_err_um", "flags", "scans")} for n, d in res.items()}
    (OUT / f"join{TAG}.json").write_text(json.dumps(keep, indent=1))


def figure(res):
    d = res["slide mapped"]
    j = d["join"]
    fig, ax = plt.subplots(4, 1, figsize=(9, 9.2), sharex=True, height_ratios=(1, 1, 1.15, 1.3))
    o = j["offset_mm"]
    first, second = ([(s["z"], s["r_mean"]) for s in p["samples"]] for p in d["scans"])
    turned = [(o - z, r) for z, r in reversed(second)]
    joined = [q for q in turned if q[0] < j["seam_z"]] + [q for q in first if q[0] >= j["seam_z"]]

    def bar(a, pts, color):
        z, r = np.array(pts).T
        a.fill_between(z, -r, r, color=color, alpha=0.3, lw=0)
        a.plot(z, r, color=color)
        a.plot(z, -r, color=color)
        a.set(ylim=(-14.5, 14.5), ylabel="r (mm)")

    def jaws(a, z, w, text):
        a.add_patch(plt.Rectangle((z, -13), w, 26, color="#d8d8d8", lw=0))
        a.text(z + w / 2, 0, text, ha="center", va="center", fontsize=8, color=TEXT2)

    bar(ax[0], first, C[0])
    jaws(ax[0], -L, L - REACH, "in the jaws")
    ax[0].set_title("First scan", loc="left")
    bar(ax[1], turned, C[1])
    jaws(ax[1], -(L - REACH), L - REACH, "in the jaws")
    ax[1].set_title("Second scan, part turned around (shown mirrored)", loc="left")
    bar(ax[2], [q for q in joined if q[0] < j["seam_z"]], C[1])
    bar(ax[2], [q for q in joined if q[0] >= j["seam_z"]], C[0])
    ax[2].axvline(j["seam_z"], color=TEXT2, ls="--", lw=1)
    ax[2].text(j["seam_z"] + 1, 11.6, "seam", fontsize=8, color=TEXT2)
    ax[2].set_title(f"Joined: {j['length_mm']:.1f} mm long, {j['shared']['to'] - j['shared']['from']:.0f} mm seen twice",
                    loc="left")
    for (n, q), col in zip(res.items(), (C[2], C[4])):
        z, e, fl = (np.array(q[k]) for k in ("z", "D_err_um", "flags"))
        ax[3].plot(z[fl == 0], e[fl == 0], ".", ms=2.5, color=col, label=f"{n}: {q['D_err_rms_um']:.2f} µm rms")
    ax[3].axhspan(-3, 3, color=C[2], alpha=0.1, lw=0)
    ax[3].text(-L, 3.1, "target ±3 µm", fontsize=7, color=TEXT2, va="bottom")
    ax[3].axvline(j["seam_z"], color=TEXT2, ls="--", lw=1)
    ax[3].legend(fontsize=8, markerscale=4)
    ax[3].set(ylabel="diameter error (µm)", xlabel="z in the first scan (mm)")
    ax[3].set_title("Joined diameter against the true shaft, unflagged samples", loc="left")
    save(fig, f"join{TAG}.png")


if __name__ == "__main__":
    main()
