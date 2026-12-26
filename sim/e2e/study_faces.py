"""Positions along Z of shoulders and of the end of a part (issue #212): simulated scans of
stepped parts through the ACTUAL Rust runtime against the faces that were drawn.  All results
are predictions.

    python3 -m sim.e2e.study_faces [--builds 3]

The slice is lit evenly here, the Z scale is exact and the beam is square to the spindle.  So
this checks how the runtime places a face, not the bounds for those three.

Reference: the true faces of the scene (Part.steps); each is random within a bin of 0.1 mm.
"""
from __future__ import annotations

import argparse
import json
import subprocess
from pathlib import Path

import numpy as np

from . import campaign as K
from . import params as P
from . import pipeline as PL
from . import scenes as S
from .figstyle import C, OUT, TEXT2, plt, save

ROOT = Path("/tmp/e2e/faces")
GONE = -20.0          # "diameter" behind the end face: the edge is out of the field
# (diameter before, after, chamfer 45 deg on the larger one)
CASES = ((20.0, 14.0, 0.0), (20.0, 19.4, 0.0), (20.0, 19.9, 0.0), (60.0, 30.0, 0.0),
         (30.0, 20.0, 0.5), (20.0, GONE, 0.0))
FEED = 0.5            # mm/s
RPM = 300.0


def part(D0, D1, chamfer, zf):
    cut = tuple((zf - chamfer + a, zf - chamfer + a + 0.01, D0 - 2 * a)
                for a in np.arange(0.0, chamfer - 1e-9, 0.01))
    return S.Part("stepped", D=D0, steps=cut + ((zf, 10.0, D1),))


def run_build(seed):
    p = P.load()
    b = K.standard_build(p, seed)
    m = K.cal_machine(seed=seed)
    rng = np.random.default_rng([212, seed])
    root = ROOT / f"b{seed}"
    if not (root / "cal/calib.json").exists():
        K.write_cal_set(b, m, root / "cal", rng, n=63)
        K.calibrate(root / "cal")
    S.write_dark_flat(b, root, rng, n=64)
    out = []
    for D0, D1, chamfer in CASES:
        zf = round(-8.0 + rng.uniform(-0.05, 0.05), 4)
        pt = part(D0, D1, chamfer, zf)
        m.vz, m.rpm = FEED, RPM
        z0, z1 = zf - 1.2, zf + 0.8
        table = S.table_sep(lambda z: 0.5 * pt.D_at(z), (z0 - 0.3, z1 + 0.3), b.optics)
        b.table_edge_X = D0 / 2
        if D1 == GONE:      # nothing there that could bend light
            pt = S.Part("stepped", D=D0, steps=((zf, 10.0, D0),))
        S.capture(b, m, pt, S.Shot(n=int((z1 - z0) / FEED * b.frame_rate), z0=z0), root / "s", rng,
                  table=table)
        prof, csv, cal = root / "profile.json", root / "edges.csv", root / "cal/calib.json"
        subprocess.run([PL.CLI, "replay", root / "s", "--calib", cal, "--out", csv], check=True)
        subprocess.run([PL.CLI, "profile", csv, "--calib", cal, "--out", prof], check=True)
        faces = json.loads(prof.read_text())["faces"]
        out.append(dict(build=seed, D0=D0, D1=max(D1, 0.0), chamfer=chamfer, z=zf,
                        n_faces=len(faces),
                        error_um=[round(1e3 * (f["z"] - zf), 2) for f in faces],
                        u95_um=[round(f["u95_z_um"], 1) for f in faces]))
        print(out[-1], flush=True)
    return out


def label(r):
    if r["D1"] == 0:
        return f"end of Ø{r['D0']:g}"
    s = f"Ø{r['D0']:g} → Ø{r['D1']:g}"
    return s + (f", chamfer {r['chamfer']:g}" if r["chamfer"] else "")


def figure(rows):
    fig, ax = plt.subplots(figsize=(7.2, 3.2))
    names = list(dict.fromkeys(label(r) for r in rows))
    u = max(max(r["u95_um"], default=0) for r in rows)
    ax.axvspan(-u, u, color=C[0], alpha=0.12, lw=0)
    ax.text(-u + 1.5, len(names) - 0.42, "stated uncertainty (k = 2)", color=TEXT2, fontsize=8, va="center")
    for r in rows:
        for e in r["error_um"]:
            ax.plot(e, names.index(label(r)), "o", color=C[0], ms=5)
    ax.axvline(0, color=TEXT2, lw=0.8)
    ax.set_yticks(range(len(names)), names)
    ax.set_ylim(len(names) - 0.15, -0.6)
    ax.set_xlabel("found face minus true face along Z (µm), simulated")
    ax.set_title(f"Shoulders and part end from {len({r['build'] for r in rows})} simulated scanners", loc="left")
    save(fig, "faces_tls2.png")


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("--builds", type=int, default=3)
    n = a.parse_args().builds
    rows = [r for s in range(1, n + 1) for r in run_build(s)]
    (OUT / "faces_tls2.json").write_text(json.dumps(dict(feed_mm_s=FEED, rpm=RPM, cases=rows), indent=1) + "\n")
    figure(rows)
