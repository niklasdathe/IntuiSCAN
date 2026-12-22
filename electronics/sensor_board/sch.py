"""Write the schematic, symbol library, footprint library and project files from design.py.

python3 sch.py <kicad symbols dir>
"""
import json
import math
import os
import re
import sys
import uuid

import design as D
import sx
from sx import Q, find

HERE = os.path.dirname(os.path.abspath(__file__))
NAME = "sensor_board"
NS = uuid.UUID("5a8f0a3e-6f0c-4c55-9b52-1d1304dd0105")


def uid(*k):
    return Q(uuid.uuid5(NS, "/".join(map(str, k))))


def font(size=1.27, *just, hide=False):
    e = ["effects", ["font", ["size", str(size), str(size)]]]
    if just:
        e.append(["justify", *just])
    return e


# ------------------------------------------------------------------ own symbol and footprint
def ccd_symbol():
    names = {1: "VDD", 2: "VAD", 3: "ICG", 4: "φM", 5: "SH", 21: "OS", 22: "SS"}
    typ = {1: "power_in", 2: "power_in", 3: "input", 4: "input", 5: "input", 21: "output", 22: "power_in"}
    pins = []
    for n in range(1, 23):
        left = n <= 11
        i = n - 1 if left else 22 - n
        pins.append(["pin", typ.get(n, "passive"), "line",
                     ["at", "-12.7" if left else "12.7", f"{12.7 - 2.54 * i:g}", "0" if left else "180"], ["length", "2.54"],
                     ["name", Q(names.get(n, "NC")), font()], ["number", Q(n), font()]])
    prop = lambda k, v, y, hide=False: ["property", Q(k), Q(v), ["at", "0", str(y), "0"], *([["hide", "yes"]] if hide else []), font()]
    return ["symbol", Q("TCD1304DG"), ["pin_names", ["offset", "1.016"]], ["exclude_from_sim", "no"], ["in_bom", "yes"],
            ["on_board", "yes"], prop("Reference", "U", 16.51), prop("Value", "TCD1304DG", -16.51),
            prop("Footprint", "sensor_board:TCD1304DG_sockets", 0, True),
            prop("Datasheet", "https://toshiba.semicon-storage.com/info/TCD1304DG_Web_Datasheet_en_20260520.pdf", 0, True),
            prop("Description", "3648-pixel line CCD, WDIP22 (400 mil)", 0, True),
            ["symbol", Q("TCD1304DG_0_1"), ["rectangle", ["start", "-10.16", "15.24"], ["end", "10.16", "-15.24"],
                                            ["stroke", ["width", "0.254"], ["type", "default"]], ["fill", ["type", "background"]]]],
            ["symbol", Q("TCD1304DG_1_1"), *pins]]


def ccd_footprint():
    w, h, _ = D.CCD_PKG
    line = lambda x0, y0, x1, y1, lay, wd: ["fp_line", ["start", f"{x0:g}", f"{y0:g}"], ["end", f"{x1:g}", f"{y1:g}"],
                                            ["stroke", ["width", str(wd)], ["type", "solid"]], ["layer", Q(lay)],
                                            ["uuid", uid("fp", x0, y0, x1, y1, lay)]]

    def box(x0, y0, x1, y1, lay, wd):
        return [line(x0, y0, x1, y0, lay, wd), line(x1, y0, x1, y1, lay, wd), line(x1, y1, x0, y1, lay, wd), line(x0, y1, x0, y0, lay, wd)]
    f = ["footprint", Q("TCD1304DG_sockets"), ["version", "20241229"], ["generator", Q("intuiscan")], ["layer", Q("F.Cu")],
         ["descr", Q("Toshiba TCD1304DG in two 11-way 2.54 mm turned-pin socket strips, rows 10.16 mm apart")],
         ["property", Q("Reference"), Q("REF**"), ["at", "0", "18.6", "0"], ["layer", Q("F.Fab")], ["uuid", uid("fpr")], font(1)],
         ["property", Q("Value"), Q("TCD1304DG"), ["at", "0", "-18.6", "0"], ["layer", Q("F.Fab")], ["uuid", uid("fpv")], font(1)],
         ["attr", "through_hole"]]
    f += box(-w / 2, -h / 2, w / 2, h / 2, "F.Fab", 0.1)
    s = D.SOCKET_W / 2
    # package outline on the silk only where it does not cross the parts and pads beside it
    f += [line(-w / 2, -h / 2, w / 2, -h / 2, "F.SilkS", 0.12), line(-w / 2, h / 2, w / 2, h / 2, "F.SilkS", 0.12)]
    f.append(["fp_circle", ["center", "-6.75", "-12.7"], ["end", "-6.55", "-12.7"], ["stroke", ["width", "0.3"], ["type", "solid"]],
              ["fill", "yes"], ["layer", Q("F.SilkS")], ["uuid", uid("dot")]])
    for sg in (-1, 1):          # courtyard: only the two socket strips; low parts go between them
        x = sg * D.CCD_ROW / 2
        y = 5 * D.CCD_PITCH + s
        f += box(x - s + 0.3, -y, x + s - 0.3, y, "F.CrtYd", 0.05)
    for n in range(1, 23):
        x, z = D.ccd_pin(n)
        f.append(["pad", Q(n), "thru_hole", "rect" if n == 1 else "circle", ["at", f"{x:g}", f"{-z:g}"], ["size", "1.6", "1.6"],
                  ["drill", "0.9"], ["layers", Q("*.Cu"), Q("*.Mask")], ["uuid", uid("pad", n)]])
    f.append(model("TCD1304DG_sockets"))
    return f


def hole_footprint():
    d, dz, r = f"{D.HOLE_D:g}", f"{D.HOLE_D + D.HOLE_SLOT:g}", 2.35
    c = D.HOLE_SLOT / 2 + r
    return ["footprint", Q("MountingHole_M2.5"), ["version", "20241229"], ["generator", Q("intuiscan")], ["layer", Q("F.Cu")],
            ["descr", Q("M2.5 clearance slot 2.9 mm wide (ISO 273 medium), copper clear of the 4.5 mm screw head")],
            ["property", Q("Reference"), Q("REF**"), ["at", "0", "0", "0"], ["layer", Q("F.Fab")], ["hide", "yes"], ["uuid", uid("hr")], font(1)],
            ["property", Q("Value"), Q("M2.5"), ["at", "0", "0", "0"], ["layer", Q("F.Fab")], ["hide", "yes"], ["uuid", uid("hv")], font(1)],
            ["attr", "board_only", "exclude_from_pos_files", "exclude_from_bom"],
            ["fp_rect", ["start", f"{-r:g}", f"{-c:g}"], ["end", f"{r:g}", f"{c:g}"], ["stroke", ["width", "0.05"], ["type", "solid"]], ["fill", "no"],
             ["layer", Q("F.CrtYd")], ["uuid", uid("hc")]],
            ["pad", Q(""), "np_thru_hole", "oval", ["at", "0", "0"], ["size", d, dz], ["drill", "oval", d, dz],
             ["layers", Q("*.Cu"), Q("*.Mask")], ["clearance", "0.85"], ["uuid", uid("hp")]]]


# ------------------------------------------------------------------ 3-D models for the renders (boxes, VRML)
def model(name):
    v = lambda k, x: [k, ["xyz", x, x, x]]
    return ["model", Q("${KIPRJMOD}/sensor_board.3dshapes/" + name + ".wrl"), v("offset", "0"), v("scale", "1"), v("rotate", "0")]


def wrl(boxes):
    """boxes: (x0, x1, y0, y1, z0, z1, (r, g, b), transparency) in mm, x right, y up the board, z off it."""
    s = "#VRML V2.0 utf8\n"
    for x0, x1, y0, y1, z0, z1, c, tr in boxes:
        k = 1 / 2.54                       # KiCad reads VRML in units of 0.1 inch
        m, e = [(a + b) / 2 * k for a, b in ((x0, x1), (y0, y1), (z0, z1))], [(b - a) * k for a, b in ((x0, x1), (y0, y1), (z0, z1))]
        s += (f"Transform {{ translation {m[0]:.4f} {m[1]:.4f} {m[2]:.4f} children Shape {{ appearance Appearance {{ material Material "
              f"{{ diffuseColor {c[0]} {c[1]} {c[2]} specularColor 0.2 0.2 0.2 shininess 0.3 transparency {tr} }} }} "
              f"geometry Box {{ size {e[0]:.4f} {e[1]:.4f} {e[2]:.4f} }} }} }}\n")
    return s


def models():
    w, h, t = D.CCD_PKG
    s, z = D.SOCKET_W / 2, D.SOCKET_H
    ccd = []
    for sg in (-1, 1):
        x = sg * D.CCD_ROW / 2
        ccd.append((x - s, x + s, -13.97, 13.97, 0.0, z, (0.05, 0.05, 0.05), 0))
        for n in range(11):
            y = (5 - n) * D.CCD_PITCH
            ccd.append((x - 0.25, x + 0.25, y - 0.25, y + 0.25, -D.BOARD_T - D.TAIL, 0.0, (0.8, 0.7, 0.3), 0))
    ccd += [(-w / 2, w / 2, -h / 2, h / 2, z, z + t - D.CCD_GLASS, (0.28, 0.25, 0.24), 0),
            (-w / 2 + 0.4, w / 2 - 0.4, -h / 2 + 2, h / 2 - 2, z + t - D.CCD_GLASS, z + t, (0.55, 0.65, 0.7), 0.35),
            (-0.6, 0.6, -14.6, 14.6, z + t - 0.72, z + t - 0.69, (0.75, 0.6, 0.85), 0)]
    trim = [(-2.4, 2.4, -1.75, 1.75, 0.0, 3.7, (0.1, 0.25, 0.6), 0), (0.7, 1.9, 0.3, 1.5, 3.7, 3.95, (0.8, 0.7, 0.3), 0)]
    return {"TCD1304DG_sockets": ccd, "Trimmer_3224W": trim}


# ------------------------------------------------------------------ library symbols
def lib_symbol(symdir, lib_id):
    lib, name = lib_id.split(":")
    if lib == NAME:
        s = ccd_symbol()
        s[1] = Q(lib_id)
        return s
    L = sx.load(open(os.path.join(symdir, lib + ".kicad_sym"), encoding="utf8").read())
    by = {str(s[1]): s for s in find(L, "symbol")}
    s = by[name]
    ext = find(s, "extends")
    if ext:
        base = by[str(ext[0][1])]
        props = {str(p[1]): p for p in find(base, "property")}
        props.update({str(p[1]): p for p in find(s, "property")})
        body = [x for x in base[2:] if not (isinstance(x, list) and x[0] in ("property", "symbol", "extends"))]
        units = []
        for u in find(base, "symbol"):
            u = list(u)
            u[1] = Q(re.sub(r"^.*?(_\d+_\d+)$", name + r"\1", str(u[1])))
            units.append(u)
        s = ["symbol", Q(name), *body, *props.values(), *units]
    s = list(s)
    s[1] = Q(lib_id)
    return s


def units(sym):
    """{unit: [(number, x, y, angle)]}; unit 0 pins belong to every unit."""
    out = {}
    for u in find(sym, "symbol"):
        k = int(re.search(r"_(\d+)_(\d+)$", str(u[1])).group(1))
        for p in find(u, "pin"):
            at = find(p, "at")[0]
            out.setdefault(k, []).append((str(find(p, "number")[0][1]), float(at[1]), float(at[2]), int(float(at[3]))))
    return out


# ------------------------------------------------------------------ sheet placement: ref -> [(unit, x, y, rot)]
G = 2.54
SHEET = {
    "J1": [(1, 14, 20, 0)],
    "FB1": [(1, 14, 41, 90)], "C1": [(1, 24, 45, 0)], "C2": [(1, 30, 45, 0)], "U3": [(1, 44, 43, 0)],
    "R1": [(1, 60, 44, 0)], "R2": [(1, 60, 51, 0)], "C3": [(1, 67, 44, 0)],
    "U2": [(1, 52, 14, 0), (2, 52, 20, 0), (3, 52, 26, 0), (4, 52, 32, 0), (5, 76, 27, 0)],
    "R3": [(1, 66, 14, 90)], "R4": [(1, 66, 20, 90)], "R5": [(1, 66, 26, 90)], "C7": [(1, 84, 27, 0)],
    "JP1": [(1, 78, 14, 0)], "R6": [(1, 28, 27, 0)], "R7": [(1, 34, 27, 0)], "R8": [(1, 39, 27, 0)],
    "U1": [(1, 104, 20, 0)], "C4": [(1, 120, 18, 0)], "C5": [(1, 126, 18, 0)], "C6": [(1, 132, 18, 0)],
    "U4": [(1, 22, 68, 0), (2, 50, 72, 0), (3, 77, 72, 0)],
    "R9": [(1, 39, 68, 90)], "R10": [(1, 50, 66, 90)], "R11": [(1, 66, 68, 90)], "R12": [(1, 66, 74, 90)],
    "D2": [(1, 66, 80, 0)], "C8": [(1, 85, 72, 0)],
    "R13": [(1, 100, 67, 0)], "D1": [(1, 107, 72, 90)], "C10": [(1, 114, 72, 0)], "RV1": [(1, 124, 67, 0)],
    "R14": [(1, 124, 77, 0)], "C9": [(1, 135, 72, 0)],
}
BLOCKS = [(4, 8, 42, 34, "Cable to the STM32F401 board (J1), input pull-downs"),
          (44, 8, 90, 36, "Clock drivers at 4.03 V: XOR gates, polarity on JP1"),
          (92, 8, 140, 36, "Line CCD"),
          (4, 37, 90, 56, "Supply: 5 V from the cable, 4.03 V for the CCD and its drivers"),
          (4, 59, 90, 86, "OS follower (unity) and gain stage (-4.02, dark level set by RV1); both outputs clamped at 3.3 V"),
          (92, 59, 140, 86, "3.0 V reference, dark level trimmer")]


def build(symdir):
    libs = {}
    for r, p in D.PARTS.items():
        libs.setdefault(p["sym"], None)
    for s in ("power:GND", "power:PWR_FLAG"):
        libs[s] = None
    for k in libs:
        libs[k] = lib_symbol(symdir, k)
    root = uid("root")
    doc = ["kicad_sch", ["version", "20250114"], ["generator", Q("intuiscan")], ["generator_version", Q("9.0")], ["uuid", root],
           ["paper", Q("A3")],
           ["title_block", ["title", Q("IntuiSCAN TCD1304 sensor board, 26 x 50 mm")], ["date", Q("2026-12-22")], ["rev", Q("0.1")],
            ["company", Q("Design only: not built or measured")],
            ["comment", "1", Q("Generated by electronics/sensor_board (design.py); IntuiSCAN issue 105")]],
           ["lib_symbols", *libs.values()]]
    npwr = [0]

    def place(lib_id, ref, val, unit, X, Y, rot, fp="", part="", power=False, hide=False):
        allp = [n for u in units(libs[lib_id]).values() for n, *_ in u]
        here = {r: (float(find(p, "at")[0][1]), float(find(p, "at")[0][2])) for r, p in
                ((str(p[1]), p) for p in find(libs[lib_id], "property"))}

        def prop(k, v, hide, dy):
            passive = lib_id in ("Device:R", "Device:C", "Device:FerriteBead")
            if passive and rot == 0:
                pos, j = (X + 2.54, Y + dy), ["left"]
            elif passive:
                pos, j = (X, Y - 3.0 if dy < 0 else Y + 3.0), []
            elif ref in ("D1", "RV1"):
                pos, j = (X + 3.2 if ref == "D1" else X - 2.8, Y + (dy if ref == "D1" else 1.6 * dy)), ["left" if ref == "D1" else "right"]
            else:
                a = here.get(k, (0, 0))
                pos, j = (X + a[0], Y - a[1]), []
                if k == "Value" and ref == "U2" and unit < 5:
                    hide = True
            return ["property", Q(k), Q(v), ["at", f"{pos[0]:.4g}", f"{pos[1]:.4g}", "90" if rot == 90 else "0"],
                    *([["hide", "yes"]] if hide else []), font(1.27, *j)]
        s = ["symbol", ["lib_id", Q(lib_id)], ["at", f"{X:.6g}", f"{Y:.6g}", str(rot)], ["unit", str(unit)],
             ["exclude_from_sim", "no"], ["in_bom", "no" if power or ref.startswith("JP") else "yes"], ["on_board", "yes"], ["dnp", "no"],
             ["uuid", uid("sym", ref, unit)],
             prop("Reference", ref, power, -1.27), prop("Value", val, hide or lib_id.endswith("PWR_FLAG"), 1.27), prop("Footprint", fp, True, 0)]
        if part:
            s.append(prop("Part", part, True, 0))
        s += [["pin", Q(n), ["uuid", uid("pin", ref, unit, n)]] for n in allp]
        s.append(["instances", ["project", Q(NAME), ["path", Q("/" + root), ["reference", Q(ref)], ["unit", str(unit)]]]])
        doc.append(s)

    def power(lib, X, Y, rot=0, hide=False):
        npwr[0] += 1
        ref = ("#FLG" if "FLAG" in lib else "#PWR") + f"{npwr[0]:03d}"
        place(lib, ref, lib.split(":")[1], 1, X, Y, rot, power=True, hide=hide)

    def wire(a, b):
        doc.append(["wire", ["pts", ["xy", f"{a[0]:.6g}", f"{a[1]:.6g}"], ["xy", f"{b[0]:.6g}", f"{b[1]:.6g}"]],
                    ["stroke", ["width", "0"], ["type", "default"]], ["uuid", uid("w", *a, *b)]])

    def label(net, x, y, ang):
        doc.append(["label", Q(net), ["at", f"{x:.6g}", f"{y:.6g}", str(ang)], font(1.27, "right" if ang == 180 else "left", "bottom"),
                    ["uuid", uid("l", net, x, y)]])
    for ref, p in D.PARTS.items():
        U = units(libs[p["sym"]])
        for unit, gx, gy, rot in SHEET[ref]:
            X, Y = gx * G, gy * G
            place(p["sym"], ref, p["value"], unit, X, Y, rot, p["fp"], p["part"])
            for n, px, py, pa in U.get(unit, []) + U.get(0, []):
                c, s = round(math.cos(math.radians(rot))), round(math.sin(math.radians(rot)))
                x, y = X + px * c - py * s, Y - (px * s + py * c)
                out = (pa + rot + 180) % 360
                dx, dy = round(math.cos(math.radians(out))), -round(math.sin(math.radians(out)))
                net = p["nets"].get(n)
                if net is None:
                    assert n in D.NC.get(ref, []), (ref, n)
                    doc.append(["no_connect", ["at", f"{x:.6g}", f"{y:.6g}"], ["uuid", uid("nc", ref, n)]])
                    continue
                e = (x + dx * G, y + dy * G)
                wire((x, y), e)
                if net == "GND":
                    power("power:GND", *e, {270: 0, 90: 180, 0: 90, 180: 270}[out], hide=out in (0, 180))
                else:
                    label(net, *e, out)
    for i, net in enumerate(("+5V", "GND", "+5VA")):
        x, y = (74 + 5 * i) * G, 46 * G
        power("power:PWR_FLAG", x, y)
        wire((x, y), (x, y + G))
        if net == "GND":
            power("power:GND", x, y + G)
        else:
            label(net, x, y + G, 270)
    for x0, y0, x1, y1, t in BLOCKS:
        doc.append(["rectangle", ["start", f"{x0 * G:g}", f"{y0 * G:g}"], ["end", f"{x1 * G:g}", f"{y1 * G:g}"],
                    ["stroke", ["width", "0.2"], ["type", "dash"]], ["fill", ["type", "none"]], ["uuid", uid("b", x0, y0)]])
        doc.append(["text", Q(t), ["exclude_from_sim", "no"], ["at", f"{(x0 + 0.6) * G:g}", f"{(y0 + 1.6) * G:g}", "0"],
                    font(1.8, "left", "bottom"), ["uuid", uid("t", x0, y0)]])
    doc.append(["sheet_instances", ["path", Q("/"), ["page", Q("1")]]])
    w = lambda f, x: open(os.path.join(HERE, f), "w", encoding="utf8").write(sx.dump(x) + "\n")
    w(NAME + ".kicad_sch", doc)
    w(NAME + ".kicad_sym", ["kicad_symbol_lib", ["version", "20241209"], ["generator", Q("intuiscan")], ccd_symbol()])
    os.makedirs(os.path.join(HERE, NAME + ".pretty"), exist_ok=True)
    w(NAME + ".pretty/TCD1304DG_sockets.kicad_mod", ccd_footprint())
    w(NAME + ".pretty/MountingHole_M2.5.kicad_mod", hole_footprint())
    os.makedirs(os.path.join(HERE, NAME + ".3dshapes"), exist_ok=True)
    for k, bx in models().items():
        with open(os.path.join(HERE, NAME + ".3dshapes", k + ".wrl"), "w") as fh:
            fh.write(wrl(bx))
    w("sym-lib-table", ["sym_lib_table", ["version", "7"], ["lib", ["name", Q(NAME)], ["type", Q("KiCad")],
      ["uri", Q("${KIPRJMOD}/sensor_board.kicad_sym")], ["options", Q("")], ["descr", Q("")]]])
    w("fp-lib-table", ["fp_lib_table", ["version", "7"], ["lib", ["name", Q(NAME)], ["type", Q("KiCad")],
      ["uri", Q("${KIPRJMOD}/sensor_board.pretty")], ["options", Q("")], ["descr", Q("")]]])
    cls = lambda n, w_, pr: dict(name=n, clearance=0.15, track_width=w_, via_diameter=0.6, via_drill=0.3, microvia_diameter=0.3,
                                 microvia_drill=0.1, diff_pair_gap=0.25, diff_pair_width=0.2, diff_pair_via_gap=0.25, priority=pr)
    pro = dict(board=dict(design_settings=dict(rules=dict(
        min_clearance=0.15, min_track_width=0.15, min_via_diameter=0.6, min_through_hole_diameter=0.3, min_copper_edge_clearance=0.3,
        min_hole_to_hole=0.25, min_via_annular_width=0.13))),
        net_settings=dict(meta=dict(version=4), classes=[cls("Default", 0.2, 2147483647)],
                          netclass_patterns=[]),
        meta=dict(filename=NAME + ".kicad_pro", version=3), schematic=dict(), sheets=[[str(root), "Root"]])
    json.dump(pro, open(os.path.join(HERE, NAME + ".kicad_pro"), "w"), indent=1)


if __name__ == "__main__":
    build(sys.argv[1])
