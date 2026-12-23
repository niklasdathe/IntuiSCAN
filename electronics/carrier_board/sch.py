"""Schematic, symbol, footprint and project files of the carrier board from design.py.

python3 sch.py <kicad symbols dir>        (reader, writer and box models are shared with ../sensor_board)
"""
import json
import math
import os
import sys
import uuid

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(1, os.path.join(HERE, "..", "sensor_board"))
import design as D                         # noqa: E402  this folder's
import sx                                  # noqa: E402
from sx import Q                           # noqa: E402

NAME = "carrier_board"
NS = uuid.UUID("5a8f0a3e-6f0c-4c55-9b52-0160ca1717e2")
G = 2.54


def shared():
    """../sensor_board/sch.py for its symbol reader and box models; that folder has its own `design`."""
    import importlib.util
    d, mine = os.path.join(HERE, "..", "sensor_board"), sys.modules.pop("design")
    sys.path.insert(0, d)
    try:
        spec = importlib.util.spec_from_file_location("sensor_board_sch", os.path.join(d, "sch.py"))
        m = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(m)
    finally:
        sys.path.remove(d)
        sys.modules["design"] = mine
    return m


def uid(*k):
    return Q(uuid.uuid5(NS, "/".join(map(str, k))))


def font(size=1.27, *just):
    return ["effects", ["font", ["size", str(size), str(size)]], *([["justify", *just]] if just else [])]


# ------------------------------------------------------------------ the module's symbol, footprint and 3-D model
def module_symbol():
    pins = []
    for k, n in D.MODULE_PADS.items():
        i, left = int(k[1:]) - 1, k[0] == "A"
        typ = "power_in" if n in ("5V", "G") else "power_out" if k == "A3" else "passive" if n == "3V3" else "bidirectional"
        pins.append(["pin", typ, "line", ["at", "-17.78" if left else "17.78", f"{25.4 - 2.54 * i:g}", "0" if left else "180"], ["length", "2.54"],
                     ["name", Q(n), font()], ["number", Q(k), font()]])
    prop = lambda k, v, y, hide=False: ["property", Q(k), Q(v), ["at", "0", str(y), "0"], *([["hide", "yes"]] if hide else []), font()]
    return ["symbol", Q("BLACKPILL"), ["pin_names", ["offset", "1.016"]], ["exclude_from_sim", "no"], ["in_bom", "yes"], ["on_board", "yes"],
            prop("Reference", "U", 29.21), prop("Value", "BLACKPILL", -26.67), prop("Footprint", "carrier_board:BlackPill", 0, True),
            prop("Datasheet", "https://github.com/WeActStudio/WeActStudio.MiniSTM32F4x1", 0, True), prop("Description", "STM32F401CCU6 module, 2 x 20 pins", 0, True),
            ["symbol", Q("BLACKPILL_0_1"), ["rectangle", ["start", "-15.24", "27.94"], ["end", "15.24", "-25.4"], ["stroke", ["width", "0.254"], ["type", "default"]],
                                           ["fill", ["type", "background"]]]],
            ["symbol", Q("BLACKPILL_1_1"), *pins]]


def module_footprint():
    m = D.MODULE
    x0, x1, h = -m["first"], m["l"] - m["first"], m["w"] / 2
    rect = lambda lay, o, w: ["fp_rect", ["start", f"{x0 - o:g}", f"{-h - o:g}"], ["end", f"{x1 + o:g}", f"{h + o:g}"], ["stroke", ["width", str(w)], ["type", "solid"]],
                              ["fill", "no"], ["layer", Q(lay)], ["uuid", uid("m", lay)]]
    t = lambda k, v: ["property", Q(k), Q(v), ["at", "24", "0", "0"], ["layer", Q("F.Fab")], ["uuid", uid("m", k)], font(1.5)]
    f = ["footprint", Q("BlackPill"), ["version", "20241229"], ["generator", Q("intuiscan")], ["layer", Q("F.Cu")],
         ["descr", Q("WeAct MiniSTM32F4x1 V3.1 on its pin headers, rows 15.24 mm apart; origin on the axis at the first pins")],
         t("Reference", "REF**"), t("Value", "BlackPill"), ["attr", "through_hole"], rect("F.Fab", 0, 0.1), rect("F.SilkS", 0.11, 0.12), rect("F.CrtYd", 0.25, 0.05)]
    for k in D.MODULE_PADS:
        u, v = D.module_pad(k)
        x, y = u - D.MODULE_AT[0], D.MODULE_AT[1] - v
        f.append(["pad", Q(k), "thru_hole", "rect" if k == "A1" else "circle", ["at", f"{x:g}", f"{y:g}"], ["size", "1.7", "1.7"], ["drill", "1"],
                  ["layers", Q("*.Cu"), Q("*.Mask")], ["uuid", uid("pad", k)]])
    v3 = lambda k, x: [k, ["xyz", x, x, x]]
    f.append(["model", Q("${KIPRJMOD}/carrier_board.3dshapes/BlackPill.wrl"), v3("offset", "0"), v3("scale", "1"), v3("rotate", "0")])
    return f


def module_model():
    m = D.MODULE
    x0, x1, h, z, t = -m["first"], m["l"] - m["first"], m["w"] / 2, D.MODULE_LIFT, D.MODULE_LIFT + D.MODULE_T
    blk, gold, tin = (0.07, 0.08, 0.09), (0.85, 0.7, 0.3), (0.75, 0.75, 0.77)
    b = [(x0, x1, -h, h, z, t, blk, 0), (x0 - 1.2, x0 + 6.2, -4.5, 4.5, t, t + 3.3, tin, 0),            # board, USB-C
         (21.0, 28.0, -3.5, 3.5, t, t + 0.6, (0.15, 0.15, 0.16), 0), (12.0, 16.0, 1.4, 4.4, t, t + 2.0, tin, 0), (12.0, 16.0, -4.4, -1.4, t, t + 2.0, tin, 0)]
    for s in (-1, 1):
        y = s * m["rows"] / 2
        b.append((-1.27, 49.53, y - 1.27, y + 1.27, 0, z, (0.05, 0.05, 0.05), 0))
        for i in range(20):
            b += [(2.54 * i - 0.32, 2.54 * i + 0.32, y - 0.32, y + 0.32, -3.2, t + 1.4, gold, 0), (2.54 * i - 0.85, 2.54 * i + 0.85, y - 0.85, y + 0.85, t, t + 0.05, gold, 0)]
    return b


# ------------------------------------------------------------------ sheet: reference -> [(unit, x, y)] in grid steps
SHEET = {"U1": [(1, 84, 24)], "J1": [(1, 14, 22)], "J3": [(1, 14, 78)], "J4": [(1, 14, 48)], "J2": [(1, 14, 105)],
         "U3": [(1, 26, 47)], "U4": [(1, 108, 67), (2, 142, 67), (3, 153, 67)], "Q1": [(1, 124, 67)], "Q2": [(1, 87, 67)], "D1": [(1, 74, 67)], "D2": [(1, 26, 105)],
         "U2": [(1, 48, 64), (2, 48, 70), (3, 48, 76), (4, 48, 82), (5, 48, 88), (6, 48, 94), (7, 58, 70)], "C7": [(1, 58, 82)]}
ROWS = [(("R3", "R4", "R5", "C6", "R6", "R7"), 25, 17, 7), (("R8", "R9"), 40, 47, 7), (("R1", "R2", "C5"), 34, 106, 7), (("C1", "C2"), 55, 106, 5),
        (tuple(f"R{10 + i}" for i in range(6)), 22, 66, 3.5), (tuple(f"R{16 + i}" for i in range(6)), 22, 78, 3.5), (tuple(f"C{8 + i}" for i in range(6)), 22, 90, 3.5),
        (("FB1", "C3", "C4"), 99, 79, 7), (("R30", "C15", "R27", "R28", "R29", "R26", "R25"), 72, 90, 7),
        (("C14", "R23", "R24", "R22"), 121, 90, 7), (("R31", "R32", "R33", "C16"), 128, 79, 7)]
for names, x, y, step in ROWS:
    for i, n in enumerate(names):
        SHEET[n] = [(1, x + step * i, y)]
BLOCKS = [(4, 6, 64, 36, "Plug to the sensor head: line sensor and thermometer"), (4, 38, 64, 56, "Plug to the PC: USB with surge protection, host sensing"),
          (4, 58, 64, 97, "Plug to the cable chain: spindle and Z signals, open collector or 5 V logic, inverted by U2"),
          (4, 99, 64, 113, "LED plug, 5 V input and its monitor"), (66, 6, 104, 42, "Controller: one module for everything"),
          (66, 58, 160, 97, "LED current source 350 mA: reference, strobe switch, regulator, current monitor")]
PWR = (108, 10)


def build(symdir):
    S = shared()
    libs = {}
    for k in [p["sym"] for p in D.PARTS.values()] + ["power:GND", "power:PWR_FLAG"]:
        if k not in libs:
            libs[k] = module_symbol() if k.startswith(NAME) else S.lib_symbol(symdir, k)
            libs[k][1] = Q(k)
    root, n_pwr = uid("root"), [0]
    doc = ["kicad_sch", ["version", "20250114"], ["generator", Q("intuiscan")], ["generator_version", Q("9.0")], ["uuid", root], ["paper", Q("A3")],
           ["title_block", ["title", Q("IntuiSCAN carrier board, 90 x 44 mm")], ["date", Q("2026-12-23")], ["rev", Q("0.1")],
            ["company", Q("Design only: not built or measured")], ["comment", "1", Q("Generated by electronics/carrier_board (design.py); IntuiSCAN issue 160")]],
           ["lib_symbols", *libs.values()]]

    def place(lib, ref, val, unit, x, y, rot=0, fp="", part="", power=False):
        small = lib.startswith("Device:")
        where = {str(p[1]): [float(q) for q in sx.find(p, "at")[0][1:3]] for p in sx.find(libs[lib], "property")}
        tight = small and any(ref in names and step < 5 for names, _, _, step in ROWS)

        def prop(k, v, hide=False):
            if small:
                px, py = x + (0.9 if tight else 2.2), y + (-1.0 if k == "Reference" else 1.0)
            elif lib.startswith("Connector"):
                px, py = x + 2.5, y - (0.6 if k == "Reference" else -1.6)
            elif "IRLZ" in lib or "BSS138" in lib or (ref == "U4" and unit == 3):
                px, py = x + 5.0, y + (-1.2 if k == "Reference" else 1.2)
            elif lib.startswith("74xx") and unit < 7:
                px, py = x, y - 6.0
            else:
                a = where.get(k, (0, 0))
                px, py = x + a[0], y - a[1]
            return ["property", Q(k), Q(v), ["at", f"{px:g}", f"{py:g}", "0"], *([["hide", "yes"]] if hide else []),
                    font(0.9 if tight else 1.27, *(["left"] if small or lib.startswith("Connector") or "IRLZ" in lib or "BSS138" in lib or (ref == "U4" and unit == 3) else []))]
        pins = [n for u in S.units(libs[lib]).values() for n, *_ in u]
        s = ["symbol", ["lib_id", Q(lib)], ["at", f"{x:g}", f"{y:g}", str(rot)], ["unit", str(unit)], ["exclude_from_sim", "no"], ["in_bom", "no" if power else "yes"],
             ["on_board", "yes"], ["dnp", "no"], ["uuid", uid("sym", ref, unit)], prop("Reference", ref, power),
             prop("Value", val, power or (ref == "U2" and unit < 7)), prop("Footprint", fp, True)]
        if part:
            s.append(prop("Part", part, True))
        s += [["pin", Q(n), ["uuid", uid("pin", ref, unit, n)]] for n in pins]
        s.append(["instances", ["project", Q(NAME), ["path", Q("/" + root), ["reference", Q(ref)], ["unit", str(unit)]]]])
        doc.append(s)

    def power(lib, x, y, rot=0):
        n_pwr[0] += 1
        place(lib, ("#FLG" if "FLAG" in lib else "#PWR") + f"{n_pwr[0]:03d}", lib.split(":")[1], 1, x, y, rot, power=True)

    def wire(a, b):
        doc.append(["wire", ["pts", ["xy", f"{a[0]:.6g}", f"{a[1]:.6g}"], ["xy", f"{b[0]:.6g}", f"{b[1]:.6g}"]], ["stroke", ["width", "0"], ["type", "default"]],
                    ["uuid", uid("w", *a, *b)]])

    def label(net, x, y, ang):
        doc.append(["label", Q(net), ["at", f"{x:.6g}", f"{y:.6g}", str(ang)], font(1.27, "right" if ang == 180 else "left", "bottom"), ["uuid", uid("l", net, x, y)]])
    for ref, p in D.PARTS.items():
        U = S.units(libs[p["sym"]])
        for unit, gx, gy in SHEET[ref]:
            X, Y = round(gx * G, 4), round(gy * G, 4)
            place(p["sym"], ref, p["value"], unit, X, Y, 0, p["fp"], p["part"])
            for n, px, py, pa in U.get(unit, []) + U.get(0, []):
                x, y, out = round(X + px, 4), round(Y - py, 4), (pa + 180) % 360
                if n not in p["nets"]:
                    assert n in D.NC.get(ref, []), (ref, n)
                    doc.append(["no_connect", ["at", f"{x:.6g}", f"{y:.6g}"], ["uuid", uid("nc", ref, n)]])
                    continue
                net = p["nets"][n]
                e = (round(x + round(math.cos(math.radians(out))) * G, 4), round(y - round(math.sin(math.radians(out))) * G, 4))
                wire((x, y), e)
                if net == "GND":
                    power("power:GND", *e, {270: 0, 90: 180, 0: 90, 180: 270}[out])
                else:
                    label(net, *e, out)
    for i, net in enumerate(D.POWER_NETS + ("VBUS", "VREF3")):
        x, y = round((PWR[0] + 5 * i) * G, 4), round(PWR[1] * G, 4)
        power("power:PWR_FLAG", x, y)
        wire((x, y), (x, round(y + G, 4)))
        power("power:GND", x, round(y + G, 4)) if net == "GND" else label(net, x, round(y + G, 4), 270)
    txt = lambda s, x, y, size, *k: doc.append(["text", Q(s), ["exclude_from_sim", "no"], ["at", f"{x * G:g}", f"{y * G:g}", "0"], font(size, "left", "bottom"), ["uuid", uid("t", *k)]])
    for x0, y0, x1, y1, t in BLOCKS:
        doc.append(["rectangle", ["start", f"{x0 * G:g}", f"{y0 * G:g}"], ["end", f"{x1 * G:g}", f"{y1 * G:g}"], ["stroke", ["width", "0.2"], ["type", "dash"]],
                    ["fill", ["type", "none"]], ["uuid", uid("b", x0, y0)]])
        txt(t, x0 + 0.6, y0 + 1.6, 1.8, x0, y0)
    for i, (pin, (net, sig, _, what)) in enumerate(D.PINS.items()):
        txt(f"{pin}  {net}  {sig or 'input'}: {what}", 108, 18 + 1.25 * i, 1.4, "pin", pin)
    doc.append(["sheet_instances", ["path", Q("/"), ["page", Q("1")]]])

    def w(f, x):
        os.makedirs(os.path.dirname(os.path.join(HERE, f)) or ".", exist_ok=True)
        with open(os.path.join(HERE, f), "w", encoding="utf8") as h:
            h.write((x if isinstance(x, str) else sx.dump(x)) + "\n")
    w(NAME + ".kicad_sch", doc)
    w(NAME + ".kicad_sym", ["kicad_symbol_lib", ["version", "20241209"], ["generator", Q("intuiscan")], module_symbol()])
    w(NAME + ".pretty/BlackPill.kicad_mod", module_footprint())
    w(NAME + ".3dshapes/BlackPill.wrl", S.wrl(module_model()).rstrip("\n"))
    for kind, uri in (("sym", ".kicad_sym"), ("fp", ".pretty")):
        w(kind + "-lib-table", [kind + "_lib_table", ["version", "7"], ["lib", ["name", Q(NAME)], ["type", Q("KiCad")], ["uri", Q("${KIPRJMOD}/" + NAME + uri)],
                                                                        ["options", Q("")], ["descr", Q("")]]])
    cls = lambda n, width, pr: dict(name=n, clearance=0.2, track_width=width, via_diameter=0.7, via_drill=0.3, microvia_diameter=0.3, microvia_drill=0.1,
                                    diff_pair_gap=0.25, diff_pair_width=0.2, diff_pair_via_gap=0.25, priority=pr)
    widths = sorted(set(D.WIDE.values()))
    pro = dict(board=dict(design_settings=dict(rules=dict(min_resolved_spokes=1, min_clearance=0.15, min_track_width=0.2, min_via_diameter=0.6, min_through_hole_diameter=0.3,
                                                          min_copper_edge_clearance=0.3, min_hole_to_hole=0.25, min_via_annular_width=0.13))),
               net_settings=dict(meta=dict(version=4), classes=[cls("Default", 0.25, 2147483647), *(cls(f"W{int(x * 1000)}", x, i) for i, x in enumerate(widths))],
                                 netclass_patterns=[dict(netclass=f"W{int(x * 1000)}", pattern="/" + n) for n, x in D.WIDE.items()]),
               meta=dict(filename=NAME + ".kicad_pro", version=3), schematic=dict(), sheets=[[str(root), "Root"]])
    w(NAME + ".kicad_pro", json.dumps(pro, indent=1))


if __name__ == "__main__":
    build(sys.argv[1])
