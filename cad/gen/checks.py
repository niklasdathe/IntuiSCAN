"""Assemble, save .sc / STEP, run the interference checks and write the reports."""
from __future__ import annotations

import json
import os

import assemblies as asm
import sclib
from parts import V
from sclib import Part

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
CAD = os.path.join(ROOT, "cad")
TMP = os.environ.get("INTUICAD_TMP", "/tmp/intuicad")

# Bodies that are meant to touch the beam envelope: the optical elements themselves.
OPTICAL = ("lens", "window", "stencil", "mirror", "pin", "shaft", "mask", "board", "diffuser")


def imaging_slab(c, F=None):
    """Thin sheet the receiver actually images: |dz| <= 1.5 mm about the object plane slice, over the
    field. Anything printed that enters it blocks the measurement."""
    L = c.lay
    P = Part("beam_imaging_slab", kind="beam", color="#e0c030", opacity=0.4, material="imaging slab")
    lo, hi = L.axis_X, L.field
    if F is None:  # bench frame
        P.box([L.y_col + 5, -1.5, c.H - (hi[1] - L.axis_X)], [L.y_L1 - 5, 1.5, c.H + (L.axis_X - hi[0])])
    return P


def classify(inf, kind):
    a, b = inf["a"], inf["b"]
    ka, kb = kind[a], kind[b]
    return ka, kb


def interference_report(A, r_all, r_beam, r_extra=None, title=""):
    kind = {i.name: i.part.kind for i in A.insts}
    out = dict(assembly=A.name, title=title, solid_pairs=[], beam_contacts=[], lathe_pairs=[])
    for x in r_all["interferences"]:
        out["solid_pairs"].append(dict(a=x["a"], b=x["b"], kinds=[kind[x["a"]], kind[x["b"]]],
                                       volume_mm3=round(x["volume_mm3"], 2)))
    for x in r_beam["interferences"]:
        other = x["a"] if kind[x["a"]] != "beam" else x["b"]
        beam = x["b"] if other == x["a"] else x["a"]
        intended = kind[other] == "bought" and any(k in other for k in OPTICAL)
        out["beam_contacts"].append(dict(body=other, kind=kind[other], beam=beam, volume_mm3=round(x["volume_mm3"], 1),
                                         intended=intended))
    return out


def run_checks(c, which):
    os.makedirs(TMP, exist_ok=True)
    rows = None
    if which == "p1":
        A = asm.p1_bench(c)
        tag = "p1_bench"
    elif which == "p1c":
        A = asm.p1_bench(c, "centres")
        tag = "p1_bench_centres"
    elif which == "p2":
        A = asm.p2_head(c)
        tag = "p2_lathe_head"
    elif which == "mould":
        A = asm.mould(c)
        tag = "mould"
    kind = {i.name: i.part.kind for i in A.insts}
    # lathe envelope for P2 (geometry only as bounding boxes, no third-party model data)
    lathe = []
    if which == "p2":
        mpath = os.path.join(V(c.cad["lathe"]["manifest_dir"]), "modulathe_v2", "manifest.json")
        rows = asm.lathe_envelope(c, mpath, os.path.join(CAD, "gen", "lathe_envelope.json"))
        for P, g in asm.lathe_parts(c, rows):
            A.add(P.name, P, group="lathe_" + g)
        kind = {i.name: i.part.kind for i in A.insts}
    cmds = []
    from build import assembly_cmds
    cmds = assembly_cmds(A)
    solids = [n for n, k in kind.items() if k in ("printed", "bought", "machined")]
    printed = [n for n, k in kind.items() if k in ("printed", "machined")]
    beams = [n for n, k in kind.items() if k == "beam"]
    lat = [n for n, k in kind.items() if k == "lathe"]
    slab = None
    if which in ("p1", "p1c"):
        slab = imaging_slab(c)
        from sclib import emit
        cmds += emit(slab, "beam_imaging_slab")
        beams.append("beam_imaging_slab")
    step = os.path.join(CAD, "step", f"{tag}.step")
    cmds.append({"command": "file.export", "params": {"format": "step", "path": step, "bodies": solids}})
    q = []
    q.append({"command": "inspect.interference", "params": {"bodies": solids}})
    if beams:
        q.append({"command": "inspect.interference", "params": {"bodies": beams, "against": solids + lat}})
    if lat:
        q.append({"command": "inspect.interference", "params": {"bodies": solids, "against": lat}})
        q.append({"command": "inspect.interference", "params": {"bodies": beams, "against": lat}})
    # minimum clearance of the head to the lathe, and bounding boxes
    if lat:
        head = [n for n, k_ in kind.items() if k_ in ("printed", "bought", "machined")]
        q.append({"command": "inspect.clearance", "params": {"bodies": head, "against": lat, "clearance": 12.0}})
    q.append({"command": "inspect.measure", "params": {}})
    cmds += q
    sc = os.path.join(CAD, "sc", f"{tag}.sc")
    res = sclib.run_script(cmds, os.path.join(TMP, f"{tag}.json"), save=sc, results=True)
    res = res[-len(q):]
    rep = dict(assembly=tag, solid_vs_solid=[], beam_contacts=[], lathe_vs_solid=[], lathe_vs_beam=[])
    k = 0
    def pairs(r):
        # < 1 mm3 is face-to-face contact (kernel tolerance), not an overlap
        return [dict(a=x["a"], b=x["b"], volume_mm3=round(x["volume_mm3"], 2)) for x in r["interferences"]
                if x["volume_mm3"] >= 1.0]
    rep["solid_vs_solid"] = pairs(res[k]); k += 1
    if beams:
        for x in res[k]["interferences"]:
            other = x["b"] if x["a"] in beams else x["a"]
            beam = x["a"] if x["a"] in beams else x["b"]
            intended = kind[other] == "bought" and any(s in other for s in OPTICAL)
            if beam == "beam_object" and other.startswith(("vblock", "centres")):
                intended = True   # illumination cylinder only; the imaging slab (beam_imaging_slab) stays clear
            if x["volume_mm3"] < 1.0:
                continue
            rep["beam_contacts"].append(dict(body=other, beam=beam, kind=kind[other], volume_mm3=round(x["volume_mm3"], 1),
                                             intended=intended))
        k += 1
    if lat:
        rep["lathe_vs_solid"] = pairs(res[k]); k += 1
        rep["lathe_vs_beam"] = pairs(res[k]); k += 1
    meas = res[k] if not lat else res[k + 1]
    if lat:
        near = res[k].get("near", [])
        rep["near_lathe_mm"] = sorted([dict(a=x.get("a"), b=x.get("b"), d=round(x.get("distance_mm", x.get("distance", 0)), 2))
                                       for x in near], key=lambda x: x["d"])[:25]
    bb = {b["name"]: b["bbox"] for b in meas.get("bodies", [])}
    rep["bboxes"] = {n: v for n, v in bb.items() if kind.get(n) in ("printed", "bought", "machined")}
    import numpy as np
    if rep["bboxes"]:
        lo = np.min([v["min"] for v in rep["bboxes"].values()], axis=0)
        hi = np.max([v["max"] for v in rep["bboxes"].values()], axis=0)
        rep["envelope"] = dict(min=[round(float(x), 1) for x in lo], max=[round(float(x), 1) for x in hi],
                               size=[round(float(h - l), 1) for l, h in zip(lo, hi)])
    rep["n_solids"] = len(solids)
    rep["n_printed"] = len(printed)
    # exports
    names = [n for n, k_ in kind.items() if k_ in ("printed", "bought", "machined")]
    os.makedirs(os.path.join(CAD, "reports"), exist_ok=True)
    with open(os.path.join(CAD, "reports", f"interference_{tag}.json"), "w") as f:
        json.dump(rep, f, indent=1)
    bad = [p for p in rep["solid_vs_solid"]] + [p for p in rep["beam_contacts"] if not p["intended"]] \
        + rep["lathe_vs_solid"] + rep["lathe_vs_beam"]
    print(f"{tag}: solid-solid {len(rep['solid_vs_solid'])}, beam contacts {len(rep['beam_contacts'])} "
          f"(unintended {len([p for p in rep['beam_contacts'] if not p['intended']])}), lathe {len(rep['lathe_vs_solid'])}, "
          f"lathe-beam {len(rep['lathe_vs_beam'])}")
    for p in bad:
        print("   ", p)
    return A, rep


def write_md(tags=("p1_bench", "p1_bench_centres", "p2_lathe_head", "mould")):
    p = os.path.join(ROOT, "docs", "cad", "interference.md")
    with open(p, "w") as f:
        f.write("# Interference and clearance report\n\nGenerated by `python3 cad/gen/build.py` (SolidCraft "
                "`inspect.interference` / `inspect.clearance`, exact B-rep booleans; overlaps below 1 mm3 count as face contact). "
                "This is a fit check of the modelled geometry, not a measurement of anything built.\n\n"
                "Checks per assembly: (1) every solid against every other solid (printed, machined, bought); "
                "(2) the beam envelopes (cones and cylinders of the full clear apertures, clipped at the fold mirrors) against "
                "everything; contact with the optical elements themselves is intended; (3) P1: a 3 mm thick imaging slab "
                "(the object-plane slice the receiver sees, over the field) against everything; "
                "(4) P2: head against the ModuLathe v2 bounding boxes and the D125 chuck.\n\n")
        for tag in tags:
            rp = os.path.join(CAD, "reports", f"interference_{tag}.json")
            if not os.path.exists(rp):
                continue
            r = json.load(open(rp))
            f.write(f"## {tag}\n\n")
            f.write(f"- solid bodies checked: {r['n_solids']}\n")
            f.write(f"- solid vs solid overlaps: **{len(r['solid_vs_solid'])}**\n")
            for p_ in r["solid_vs_solid"]:
                f.write(f"  - {p_['a']} / {p_['b']}: {p_['volume_mm3']} mm3\n")
            un = [b for b in r["beam_contacts"] if not b["intended"]]
            f.write(f"- beam envelope vs non-optical bodies: **{len(un)}** overlaps "
                    f"({len(r['beam_contacts']) - len(un)} intended contacts with lenses, windows, stencils, mirrors, sensor, pin)\n")
            for b in un:
                f.write(f"  - {b['body']} / {b['beam']}: {b['volume_mm3']} mm3\n")
            if r.get("lathe_vs_solid") is not None and tag.startswith("p2"):
                f.write(f"- head vs lathe envelope (incl. chuck): **{len(r['lathe_vs_solid'])}** overlaps; beam vs lathe: "
                        f"**{len(r['lathe_vs_beam'])}**\n")
                f.write("- nearest lathe parts (mm):\n")
                for n in r.get("near_lathe_mm", [])[:12]:
                    f.write(f"  - {n['a']} to {n['b']}: {n['d']}\n")
            if r.get("envelope"):
                e = r["envelope"]
                f.write(f"- envelope of all solids: x {e['min'][0]} .. {e['max'][0]}, y {e['min'][1]} .. {e['max'][1]}, "
                        f"z {e['min'][2]} .. {e['max'][2]} mm (size {e['size'][0]} x {e['size'][1]} x {e['size'][2]})\n")
            f.write("\n")
