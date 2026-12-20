"""Renders (docs/figures/cad/*.png) with `solidcraft-cli snapshot`."""
from __future__ import annotations

import os

import numpy as np

import assemblies as asm
import sclib
from parts import V
from sclib import emit, mat

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
FIG = os.path.join(ROOT, "docs", "figures", "cad")
TMP = os.environ.get("INTUICAD_TMP", "/tmp/intuicad")


def cmds_for(A, pred=lambda i: True, explode=0.0, ghost=()):
    out = []
    for i in A.insts:
        if not pred(i):
            continue
        M = np.array(i.M, float)
        if explode:
            M = M.copy()
            M[:, 3] += np.array(i.explode, float) * explode
        out += emit(i.part, i.name, M, opacity=(0.12 if i.name in ghost else None))
    return out


def shoot(A, name, cam, pred=lambda i: True, explode=0.0, w=1700, h=900, ghost=(), view=None):
    os.makedirs(FIG, exist_ok=True)
    os.makedirs(TMP, exist_ok=True)
    sp = os.path.join(TMP, f"r_{name}.json")
    import json
    with open(sp, "w") as f:
        json.dump({"commands": cmds_for(A, pred, explode, ghost)}, f)
    out = os.path.join(FIG, name + ".png")
    sclib.snapshot(sp, out, w, h, camera=cam, view=view)
    if os.path.getsize(out) > 380 * 1024:       # keep committed figures small: 256-colour palette
        from PIL import Image
        Image.open(out).convert("RGB").quantize(colors=256, dither=Image.Dither.NONE).save(out, optimize=True)
    print("  render", out, os.path.getsize(out) // 1024, "kB")
    return out


def p2_with_lathe(c):
    A = asm.p2_head(c)
    mpath = os.path.join(V(c.cad["lathe"]["manifest_dir"]), "modulathe_v2", "manifest.json")
    rows = asm.lathe_envelope(c, mpath, os.path.join(ROOT, "cad", "gen", "lathe_envelope.json"))
    for P, g in asm.lathe_parts(c, rows):
        A.add(P.name, P, group="lathe_" + g)
    return A


def cam(target, yaw, pitch, dist):
    return {"target": list(target), "yaw": yaw, "pitch": pitch, "distance": dist, "fov": 0}


def render_all(c, what):
    sel = set(what)
    allr = "all" in sel
    nocov = lambda i: i.group != "cover"
    if allr or "p1" in sel:
        A = asm.p1_bench(c)
        ctr = [65, 0, 45]
        shoot(A, "p1_iso", cam(ctr, 0.6, 0.45, 640), nocov)
        shoot(A, "p1_iso_rx", cam([300, 0, 50], -0.6, 0.45, 360), nocov, w=1500, h=900)
        shoot(A, "p1_iso_tx", cam([-150, 0, 50], 0.6, 0.45, 360), nocov, w=1500, h=900)
        shoot(A, "p1_covered", cam(ctr, 0.6, 0.45, 640), lambda i: i.group != "beam", w=1700, h=700)
        shoot(A, "p1_side", cam(ctr, 0.0, 0.0, 640), nocov, h=500)
        shoot(A, "p1_top", cam(ctr, 0.0, 1.5707, 640), nocov, h=500)
        shoot(A, "p1_exploded", cam([60, 0, 90], 0.55, 0.35, 880), nocov, explode=1.0, w=1800, h=1000)
    if allr or "p1c" in sel:
        A = asm.p1_bench(c, "centres")
        shoot(A, "p1_centres_iso", cam([0, 0, 50], 0.6, 0.45, 260), nocov, w=1300, h=800)
    if allr or "p2" in sel:
        A = p2_with_lathe(c)
        nolathe = lambda i: i.part.kind != "lathe"
        ghost = tuple(i.name for i in A.insts if i.group == "cover")
        head_c = [0, 52, 120]
        shoot(A, "p2_iso", cam(head_c, 0.7, 0.45, 760), lambda i: True, ghost=ghost, w=1700, h=1000)
        shoot(A, "p2_iso_back", cam(head_c, 2.4, 0.45, 760), lambda i: True, ghost=ghost, w=1700, h=1000)
        shoot(A, "p2_head_only", cam(head_c, 0.7, 0.45, 760), lambda i: i.part.kind != "lathe" and i.group != "cover",
              w=1700, h=1000)
        shoot(A, "p2_end_view", cam(head_c, 0.0, 0.0, 760), lambda i: True, ghost=ghost, w=1500, h=1000, )
        shoot(A, "p2_top", cam(head_c, 0.0, 1.5707, 640), lambda i: True, ghost=ghost, w=1700, h=900)
        shoot(A, "p2_exploded", cam(head_c, 0.7, 0.4, 1000), lambda i: i.part.kind != "lathe" and i.group != "cover",
              explode=1.0, w=1700, h=1100)
    if allr or "mould" in sel:
        A = asm.mould(c)
        shoot(A, "mould_assembled", cam([0, 0, 20], 0.7, 0.5, 260), lambda i: True, w=1300, h=800)
        shoot(A, "mould_exploded", cam([0, 0, 60], 0.7, 0.35, 380), lambda i: True, explode=1.0, w=1200, h=1000)
