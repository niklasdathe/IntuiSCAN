#!/usr/bin/env python3
"""IntuiSCAN CAD build: python3 cad/gen/build.py [p1|p1c|p2|mould|stl|all] [--no-render]

Writes cad/sc/*.sc, cad/step/*.step, cad/stl/*.stl, cad/reports/*.json and (with renders)
docs/figures/cad/*.png.  Needs solidcraft-cli >= 0.68 (SOLIDCRAFT_CLI or PATH).
"""
from __future__ import annotations

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import assemblies as asm  # noqa: E402
import geometry  # noqa: E402
import parts as pt  # noqa: E402
import sclib  # noqa: E402
from sclib import emit  # noqa: E402

ROOT = geometry.ROOT
CAD = os.path.join(ROOT, "cad")
TMP = os.environ.get("INTUICAD_TMP", "/tmp/intuicad")


def ctx():
    L = geometry.layout()
    _, cad = geometry.load()
    return pt.Ctx(cad, L)


def assembly_cmds(A, skip=()):
    cmds = []
    for i in A.insts:
        if i.name in skip:
            continue
        cmds += emit(i.part, i.name, i.M)
    return cmds


def interference_cmd(A, kinds_a, kinds_b, exclude=()):
    a = [i.name for i in A.insts if i.part.kind in kinds_a]
    b = [i.name for i in A.insts if i.part.kind in kinds_b]
    return {"command": "inspect.interference",
            "params": {"bodies": a, "against": b, "exclude_pairs": [list(e) for e in exclude]}}


def build_assembly(A, tag, extra=(), outs=("sc", "step"), results=True):
    """Run the whole assembly, save .sc + STEP (solids only: no beam, no lathe envelope)."""
    cmds = assembly_cmds(A)
    cmds += list(extra)
    os.makedirs(TMP, exist_ok=True)
    sc = os.path.join(CAD, "sc", f"{tag}.sc")
    r = sclib.run_script(cmds, os.path.join(TMP, f"{tag}.json"), save=sc, results=True)
    return r, sc


def step_export(A, tag, exclude_kinds=("beam", "lathe")):
    names = [i.name for i in A.insts if i.part.kind not in exclude_kinds]
    cmd = {"command": "file.export", "params": {"format": "step", "path": os.path.join(CAD, "step", f"{tag}.step"),
                                                "bodies": names}}
    return cmd


def main(argv):
    if any(a.startswith("mini") for a in argv):
        import mini
        g = mini.G(mini.load_params())
        print("TLS-mini lens source:", g.p["src"], {k: g.p[k] for k in ("f", "D", "CT", "n")})
        if "mini-stl" in argv or "mini" in argv:
            mini.export_stl(g)
        if "mini" in argv:
            mini.run_checks(mini.p1_mini(g), "mini_p1_bench")
            mini.run_checks(mini.p2_mini(g), "mini_p2_lathe")
        if "--no-render" not in argv and ("mini" in argv or "mini-render" in argv):
            mini.render_all(g)
        return
    what = [a for a in argv if not a.startswith("-")] or ["all"]
    c = ctx()
    print("layout notes:", *c.lay.notes, sep="\n  ")
    from checks import run_checks
    from render import render_all
    from stl import export_stl
    if "stl" in what or "all" in what:
        export_stl(c)
    reps = {}
    if "p1" in what or "all" in what:
        run_checks(c, "p1")
    if "p1c" in what or "all" in what:
        run_checks(c, "p1c")
    if "p2" in what or "all" in what:
        run_checks(c, "p2")
    if "mould" in what or "all" in what:
        run_checks(c, "mould")
    from checks import write_md
    write_md()
    import drawings
    rp = os.path.join(CAD, "reports", "interference_p2_lathe_head.json")
    if os.path.exists(rp):
        drawings.integration_drawing(c, json.load(open(rp)))
    drawings.alignment_drawing(c)
    if "--no-render" not in argv:
        render_all(c, [w for w in what])


if __name__ == "__main__":
    main(sys.argv[1:])
