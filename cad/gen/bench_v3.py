#!/usr/bin/env python3
"""Bench alignment of the TLS-2 v3 optics before they go into the tubes (issue #123).

python3 cad/gen/bench_v3.py [--no-render]      # after cad/gen/tls2v3.py (reads its STL export)

Each module's optics sit on one 7 mm plate. The plate is aligned as an open assembly on a bench
fixture that copies the tube floor: the same hole pattern at the same height (ZF), the two plates
at their places in the head, and two DIN 2269 Ø10 gauge pins whose edges lie at X -3 and X 45 (issue #242). After alignment
every adjustment is locked; the plate is unscrewed and slid into its tube, where the same four
M3 screws and two M5 bracket bolts hold it on the same pattern, so the optics see no change.

Writes cad/sc/bench_v3.sc, cad/step/bench_v3.step, cad/reports/bench_v3.json,
docs/cad/tls2v3_alignment.md and docs/figures/cad/bench_v3_*.png.

Checks (reported):
- fit of fixture, plates, optics, pin and fasteners (SolidCraft exact booleans), and the beam is
  clear of the fixture (the pin holder has a beam relief);
- slide-in: every body that rides on a plate (the tessellated STL of tls2v3) lies inside the tube's
  inner section with clearance, and out of the four tie-rod corridors, so the locked plate goes in
  from the rear end with the caps off and the rods follow.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))

import sclib                        # noqa: E402
from sclib import Part, emit, mat   # noqa: E402
import tls2 as t1                   # noqa: E402
import tls2v2 as T                  # noqa: E402
import tls2v3 as V3                 # noqa: E402
import dfm                          # noqa: E402
import meshpour                     # noqa: E402

from sim.optics.receiver import load_params     # noqa: E402

CAD, FIG, TMP, ROOT = t1.CAD, t1.FIG, t1.TMP, t1.ROOT

BASE_T = 12.0                 # cast tooling plate (EN AW-5083 cast, milled both faces)
FOOT_H = 15.0                 # feet: screw heads clear the bench
PIN_D, PIN_L = 10.0, 60.0     # DIN 2269 class-1 pin of calibration set B (params/tls2.yaml); length assumed
PIN_Z = (2.0, 40.0)           # pin axes (z = X on the sensor's side): edges at X -3 and 45, as sim/optics/studies/bench_align.py wants them.
                              # On the spindle axis the lower edge (X -5) falls beside the sensor when the lenses enlarge too much (issue #242)
HOLDER = (24.0, 50.0)         # pin holder: size along the beam, top (z)
SHIFT = 5.0                   # the holder slides this far to each side along the beam, from slot end to slot end (telecentricity check)
RELIEF = 16.0                 # beam relief in the pin holder along y (object-space beam uses +-0.4 mm)
SLIDE_CLEAR = 0.3             # least gap to the tube's inner section and to a rod corridor (mm)
GLASS_N = 1.5168              # N-BK7 / float glass n_d (Schott), window 2 mm


def plate_holes(L):
    """Plate fixing points from the kits: M3 screws seated on the tube underside and the M5
    bracket bolts (local x, y), per module."""
    out = {}
    for mod, kit in L.kits.items():
        m3, m5 = [], []
        for it in kit.items:
            if it["family"] != "socket_head_cap_screw" or "point" not in it:
                continue
            p, d = it["point"], it["direction"]
            if d[2] < -0.5 and abs(p[2] - V3.ZB) < 1e-6 and it["size"] == "M3":
                m3.append((float(p[0]), float(p[1])))
            if d[2] < -0.5 and it["size"] == "M5":
                m5.append((float(p[0]), float(p[1])))
        out[mod] = dict(m3=m3, m5=m5)
    return out


def fixture(L, holes, kit):
    """Base, feet, gauge-pin holder and its pins, in local coordinates (z up, spindle axis z = 0)."""
    zt = V3.ZF                                # base top = tube floor top: plates sit as in the tubes
    zb = zt - BASE_T
    ys = [V3.ext(L, s)[2:] for s in (1, -1)]
    y0, y1 = min(min(a for a, b in ys), -(PIN_L - 16.0) / 2) - 6.0, max(b for a, b in ys) + 4.0
    x1 = V3.XW + V3.TUBE[0] - 4.0
    B = Part("bench_base", kind="machined", color="#5b6470", material="cast tooling plate EN AW-5083, 12 mm, both faces milled",
             notes=f"{2 * x1:.0f} x {y1 - y0:.0f}: the two plate seats are the tube floors' hole patterns "
                   "(M3 and M5 clearance, screws from below); pin holder on 2 x M4 from below in slots that let it slide "
                   f"{SHIFT:g} mm to each side along the beam")
    B.box([-x1, y0, zb], [x1, y1, zt])
    for mod, h in holes.items():
        for x, y in h["m3"]:
            B.thru([x, y, zb - 1], [0, 0, 1], 3.4, BASE_T + 2)
            kit.screw([x, y, zb], [0, 0, 1], "M3", 16)
        for x, y in h["m5"]:
            B.thru([x, y, zb - 1], [0, 0, 1], 5.5, BASE_T + 2)
            kit.screw([x, y, zb], [0, 0, 1], "M5", 20)
    feet = []
    for i, (x, y) in enumerate(((-x1 + 15, y0 + 15), (x1 - 15, y0 + 15), (-x1 + 15, y1 - 15), (x1 - 15, y1 - 15))):
        F = Part(f"bench_foot_{i}", kind="bought", color="#1b1b1b", material="rubber foot Ø20 x 15, M5 stud")
        F.cyl([x, y, zb - FOOT_H], [0, 0, 1], 20.0, FOOT_H)
        feet.append(F)
    # pin holder: block beside the pins with one 90 deg V per pin, open to -x and along y; both are milled in one setup,
    # so their distance is the machine's. The middle is cut away (|y| < RELIEF / 2) so the beam passes the pins freely.
    apex = PIN_D / 2 * np.sqrt(2.0)            # V apex behind the pin axis (x = 0, the face of the block)
    (w, top), hl = HOLDER, PIN_L - 16.0
    H = Part("bench_pin_holder", kind="machined", color="#4f7fb8", material="aluminium EN AW-6082 block, two V milled with a 90 deg cutter",
             notes=f"block {w:g} x {hl:g} x {top - zt:g}, V at z {PIN_Z[0]:g} and {PIN_Z[1]:g}, beam relief {RELIEF:g} mm in the middle "
                   "down to z -7.5; 2 x M4 from below; each pin held by an O-ring band (assumed)")
    H.box([0.0, -hl / 2, zt], [w, hl / 2, top])
    for z in PIN_Z:
        H.prism([0, hl / 2 + 1, 0], [1, 0, 0], [0, 0, 1], [(apex, z), (-1.0, z + apex + 1.0), (-1.0, z - apex - 1.0)], hl + 2, op="cut")
    H.box([-1, -RELIEF / 2, -7.5], [w + 1, RELIEF / 2, top + 1], op="cut")           # under the beam's -6.75: one body
    for y in (-(hl / 2 - 6.0), hl / 2 - 6.0):                                       # 2 x M4 from below
        H.std_hole([w / 2, y, zt - 0.01], [0, 0, 1], thread="M4", depth=6.0)
        dx = SHIFT + 2.0                                                            # the M4 shank stops at the slot ends
        dfm.rprism_z(B, V3.rect(w / 2 - dx, w / 2 + dx, y - 2.25, y + 2.25), zb - 1, zt + 1, [2.2] * 4, op="cut")
        kit.screw([w / 2, y, zb], [0, 0, 1], "M4", 16)
    pins = []
    for i, z in enumerate(PIN_Z):
        pin = Part(f"bench_gauge_pin_{i}", kind="bought", color="#c0c4c8", material=f"DIN 2269 class 1 gauge pin Ø{PIN_D:g} x {PIN_L:g}")
        pin.cyl([0, -PIN_L / 2, z], [0, 1, 0], PIN_D, PIN_L)
        pins.append(pin)
    return B, feet, H, pins


def slide_in(L):
    """Bodies riding on each plate against the tube's inner section and the rod corridors, from
    the tessellated STL that tls2v3.py exports (TMP/v3_stl/<mod>)."""
    skip = ("_tube", "_cap_", "_gasket_", "_rod_", "_nut_", "window_", "_gland", "_plug", "cable_stub")
    out = {}
    for s, mod in ((1, "rx"), (-1, "tx")):
        a, b, y0, y1 = V3.ext(L, s)
        xi0, xi1, zi0, zi1 = a + V3.TW, b - V3.TW, V3.ZF, V3.ZT
        d = os.path.join(TMP, "v3_stl", mod)
        worst = (99.0, None)
        rod = (99.0, None)
        for f in sorted(os.listdir(d)):
            if any(k in f for k in skip):
                continue
            tri = meshpour.read_stl(os.path.join(d, f)).reshape(-1, 3)
            x, y, z = tri[:, 0], tri[:, 1] - L.zb_world, tri[:, 2]
            g = min(x.min() - xi0, xi1 - x.max(), z.min() - zi0 + (0.0 if "plate" not in f else 0.0), zi1 - z.max())
            if "plate" in f:          # the plate rests on the floor: only its sides and top count
                g = min(x.min() - xi0, xi1 - x.max(), zi1 - z.max())
            if g < worst[0]:
                worst = (round(float(g), 2), f[:-4])
            for rx, rz in V3.rod_xz(s):
                dd = float(np.min(np.hypot(x - rx, z - rz))) - V3.ROD_D / 2
                if dd < rod[0]:
                    rod = (round(dd, 2), f[:-4])
        if worst[1] is None or rod[1] is None:
            raise SystemExit(f"slide-in check: no body found in {d}; run tls2v3.py first (not at the same time)")
        out[mod] = dict(least_gap_to_tube_mm=worst[0], at=worst[1], least_gap_to_rod_mm=rod[0], rod_at=rod[1],
                        ok=bool(worst[0] >= SLIDE_CLEAR and rod[0] >= SLIDE_CLEAR))
    return out


def run(render=True):
    L = V3.layout()
    zb = V3.V(L.p["beam_plane_rest_z_mm"])
    L.zb_world = zb
    parts = V3.head(L)
    opt = V3.optics(L)
    beams = T.beams(L, V3.K.TX_SHIFT)
    holes = plate_holes(L)
    kit = T.Kit("bench")
    B, feet, H, pins = fixture(L, holes, kit)
    on_plate = [(P, g) for P, g in parts if not any(k in P.name for k in ("_tube", "_cap_", "_gasket_", "_rod_", "_nut_", "window_", "_gland"))]
    W = lambda M: t1.world(M, zb)
    cmds, solids = [], []
    for P, g in on_plate:
        cmds += emit(P, P.name, W(mat()))
        solids.append(P.name)
    for n, P, M in opt:
        cmds += emit(P, n, W(M))
        solids.append(n)
    for P in [B, H] + pins + feet:
        cmds += emit(P, P.name, W(mat()))
        solids.append(P.name)
    beam_names = []
    for P in beams:
        cmds += emit(P, P.name, W(mat()))
        beam_names.append(P.name)
    # plate fasteners: those of the modules, minus the ones through the tube floor (here the
    # base takes them, longer); bench kit adds its own
    for mod in ("rx", "tx"):
        k = L.kits[mod]
        k.items = [it for it in k.items if not ("point" in it and it["direction"][2] < -0.5 and it["point"][2] < V3.ZF - 1e-6)]
    cmds += T.fastener_cmds(list(L.kits.values()) + [kit], zb)
    q = [("fit", {"command": "inspect.interference", "params": {"bodies": solids}}),
         ("beam_vs_bench", {"command": "inspect.interference", "params": {"bodies": beam_names,
                                                                          "against": ["bench_base", "bench_pin_holder"] + [f.name for f in feet]}}),
         ("measure", {"command": "inspect.measure", "params": {"bodies": ["bench_base", "bench_pin_holder"]}}),
         ("mach_holder", {"command": "inspect.machinability", "params": {"bodies": ["bench_pin_holder"], "machine": "3plus2",
                                                                         "tool_diameters_mm": T.TOOLS}})]
    cmds += [c for _, c in q]
    cmds.append({"command": "file.export", "params": {"format": "step", "path": os.path.join(CAD, "step", "bench_v3.step")}})
    sc = os.path.join(CAD, "sc", "bench_v3.sc")
    res = sclib.run_script(cmds, os.path.join(TMP, "bench_v3.json"), save=sc, results=True)
    if not isinstance(res, list):
        raise SystemExit(json.dumps(res)[:3000])
    if os.path.exists(sc + ".bak"):
        os.remove(sc + ".bak")
    R = {k: r for (k, _), r in zip(q, res[-len(q) - 1:-1])}
    ss = R["fit"]

    def lab(x, k):
        part = x.get(k + "_part") or {}
        return part.get("component") or x[k]
    rep = dict(note="SolidCraft exact booleans; overlaps < 1 mm3 = face contact; numbers are model predictions")
    rep["fit_overlaps"] = [dict(a=lab(x, "a"), b=lab(x, "b"), volume_mm3=round(x["volume_mm3"], 2))
                           for x in ss.get("interferences", []) if x["volume_mm3"] >= 1.0
                           and not str(x.get("intent", "")).startswith("intended")]
    rep["beam_vs_bench"] = [dict(a=x["a"], b=x["b"], volume_mm3=round(x["volume_mm3"], 2))
                            for x in R["beam_vs_bench"].get("interferences", []) if x["volume_mm3"] >= 0.5]
    rep["slide_in"] = slide_in(L)
    vols = {b["name"]: b.get("volume_mm3") for b in R["measure"].get("bodies", [])}
    rep["fixture_aluminium_g"] = round(sum(v for v in vols.values() if v) * 2.70e-3, 0)
    rep["holder_machinability"] = R["mach_holder"].get("summary", {})
    rep["plate_holes"] = holes
    rep["window_object_shift_mm"] = round(2.0 * (GLASS_N - 1) / GLASS_N, 3)
    rep["adjust_ranges"] = dict(L.tr)
    with open(os.path.join(CAD, "reports", "bench_v3.json"), "w") as f:
        json.dump(rep, f, indent=1)
    if render:
        renders(L, on_plate, opt, beams, B, feet, H, pins, zb, kit)
    write_md(rep)
    return rep


def renders(L, on_plate, opt, beams, B, feet, H, pins, zb, kit):
    W = lambda M: t1.world(M, zb)
    items = [(P.name, P, W(mat()), None, None) for P, g in on_plate] + [(n, P, W(M), None, None) for n, P, M in opt]
    items += [(P.name, P, W(mat()), None, None) for P in [B, H] + pins + feet]
    chief = [(P.name, P, W(mat()), None, None) for P in beams if P.name == "beam_chief"]
    fx = T.fastener_cmds(list(L.kits.values()), zb)

    def shoot(name, its, cam, w=1600, h=1000, extra=()):
        cm = []
        for n, P, M, op, col in its:
            cm += emit(P, n, M, color=col, opacity=op)
        cm += list(extra)
        sp = os.path.join(TMP, f"rb_{name}.json")
        with open(sp, "w") as f:
            json.dump({"commands": cm}, f)
        out = os.path.join(FIG, name + ".png")
        sclib.snapshot(sp, out, w, h, camera=cam)
        print("  render", out, os.path.getsize(out) // 1024, "kB")
    shoot("bench_v3_iso", items + chief, {"target": [0, zb + 70, 0], "yaw": 0.75, "pitch": 0.6, "distance": 620, "fov": 0}, extra=fx)
    shoot("bench_v3_pin", items + chief, {"target": [0, zb, 0], "yaw": 0.4, "pitch": 0.35, "distance": 170, "fov": 0},
          w=1400, h=1000)


def write_md(rep):
    si = rep["slide_in"]
    tr = rep["adjust_ranges"]
    # movement of an edge on the sensor when the pin goes from -SHIFT to +SHIFT, per mm the stop is off: the light crosses the
    # part at 1 / f1 (across) and h / f1^2 at the height h (along the beam)
    p = load_params()
    f1, m, pitch = V3.V(p["receiver"]["L1_efl_mm"]), abs(V3.V(p["receiver"]["magnification"])), V3.V(p["sensor"]["pitch_um"]) / 1e3
    across = 2 * SHIFT * m / f1 / pitch
    along = across * (PIN_Z[1] - PIN_Z[0] + PIN_D) / f1
    lines = [
        "# TLS-2 v3: aligning the optics on the bench before they go into the tubes", "",
        "Generated by `python3 cad/gen/bench_v3.py` (after `cad/gen/tls2v3.py`; do not edit). The fixture and the "
        "procedure are a design: nothing has been built or aligned yet, and every number is a model prediction or an "
        "assumption where it says so.", "",
        "![bench](../figures/cad/bench_v3_iso.png)", "![pin](../figures/cad/bench_v3_pin.png)", "",
        "## Idea", "",
        "All optics of a module sit on its 7 mm optics plate; the tube, caps and window carry none. So a plate is aligned "
        "as an open assembly on a fixture that copies the tube floor (same hole pattern, plate top at the same height, "
        "both plates at their places in the head, two gauge pins with their edges at X -3 and X 45), locked, and then slid into its tube "
        "from the rear with the caps off. In the tube the plate is held by the same four M3 screws and two M5 bracket "
        "bolts on the same pattern; nothing that was adjusted is touched again.", "",
        "## Checks", "",
        f"- fixture, plates, optics, pins and fasteners: **{len(rep['fit_overlaps'])}** overlaps; beam against the "
        f"fixture: **{len(rep['beam_vs_bench'])}** contacts (the pin holder has a {RELIEF:g} mm beam relief)",
        f"- slide-in (tessellated bodies against the tube's inner 76 x 76 section and the four tie-rod corridors, "
        f"clearance {SLIDE_CLEAR:g} mm): receiver **{'passes' if si['rx']['ok'] else 'fails'}** (least gap "
        f"{si['rx']['least_gap_to_tube_mm']} mm at {si['rx']['at']}, {si['rx']['least_gap_to_rod_mm']} mm to a rod at "
        f"{si['rx']['rod_at']}), illuminator **{'passes' if si['tx']['ok'] else 'fails'}** (least gap "
        f"{si['tx']['least_gap_to_tube_mm']} mm at {si['tx']['at']}, {si['tx']['least_gap_to_rod_mm']} mm to a rod at "
        f"{si['tx']['rod_at']}); the sensor cable is plugged in after the plate is in",
        f"- the windows are left off the fixture: a 2 mm plate of n {GLASS_N} in the telecentric object space moves the "
        f"object plane by t(n-1)/n = {rep['window_object_shift_mm']} mm along the beam and leaves the magnification "
        "unchanged (closed form, paraxial), well inside the depth of field; the illuminator's beam is collimated, so "
        "the plate only shifts it sideways",
        f"- fixture aluminium {rep['fixture_aluminium_g']:.0f} g (base and pin holder)", "",
        "## Procedure (one module at a time; a production line uses a reference partner module)", "",
        "1. Bond the L1 (or collimator) and L2 strips into their slots; let the adhesive cure in the fixture.",
        "2. Screw the plate to the fixture from below (M3 x 16, M5 x 20). The partner position holds a reference "
        "module plate that was aligned before (on the line: one kept reference illuminator and one reference receiver).",
        f"3. Put a Ø10 pin in the lower V of the holder (its lower edge is then at X {PIN_Z[0] - PIN_D / 2:g}). Run the acquisition live (intuiscan runtime) with the LED on.",
        f"4. Receiver: centre the field on the pixel line with the mirror (rotation in the Ø4.5 pull-screw holes, "
        f"tip with the push set screw) and the sensor board slots (±{tr['sensor_x']:g} mm). Then set the stop: slide the pin holder "
        f"between the ends of its slots, ±{SHIFT:g} mm along the beam, and watch both edges. If they move alike, move the stop carrier "
        f"across the beam (foot slots ±{tr['stop_foot_x']:g} mm, foil ±{tr['stop_xz']:g} mm); 1 mm changes their movement by "
        f"{across:.1f} pixels. If they move by different amounts, move the carrier along the beam (foot slots ±{tr['stop_beam']:g} mm). "
        f"When both hardly move, put the second pin in the upper V (upper edge at X {PIN_Z[1] + PIN_D / 2:g}) and repeat with the two outermost edges: "
        f"now 1 mm along the beam changes the difference between them by {along:.1f} pixels (closed form, thin lenses). "
        f"Bring the foil to the height (±{tr['stop_xz']:g} mm) at which the light is constant to both sides. Focus the sensor (slots ±{tr['sensor_focus']:g} mm) for the steepest edge. "
        "Accept the module when it sees at least -3.5 … 50.5 mm; all 240 simulated builds do once centred (docs/optics/cheap-lenses.md).",
        f"5. Illuminator: focus the slit (slots ±{tr['source_focus']:g} mm) for the flattest open beam and the "
        "steepest edge on the reference receiver; centre it with the mirror.",
        "6. Lock: tighten every adjustment screw (threadlocker, medium strength), then a dot of UV-curing adhesive "
        "across each slot end and on the mirror foot edge (lock and witness mark). Record pin diameter and the 50 mm "
        "block with the module's serial number. A gripper holds the mirror mount by its two sawn ends and the "
        "carriers by the notches in the long edges of their feet.",
        "7. Unscrew the plate, slide it into the tube from the rear (caps off), fix it from below with the same screws, "
        "fit rods, gaskets, caps; pass both cables through the glands in the side walls, plug in the sensor cable and join the LED cable to the star's leads with a small in-line plug (type not chosen), both from the open rear end.",
        "8. On the lathe the master ring and the running datum (ring on the spindle flange) calibrate what the tube, bracket and "
        "machine add.", "",
        "## Gaps", "",
        "- torque values and adhesive not chosen (assumed: M3 in aluminium, medium threadlocker, UV acrylic)",
        "- the plate's position in the tube is set by Ø3.4 clearance holes (±0.2 mm): harmless for the optics (all on "
        "the plate), but the field margin in the window slot is 0.75 mm in z",
        "- the bench steps have not been tried; the reference partner modules need their own acceptance test", ""]
    with open(os.path.join(ROOT, "docs", "cad", "tls2v3_alignment.md"), "w") as f:
        f.write("\n".join(lines))


if __name__ == "__main__":
    rep = run(render="--no-render" not in sys.argv)
    print(json.dumps({k: v for k, v in rep.items() if k != "plate_holes"}, indent=1)[:3000])
