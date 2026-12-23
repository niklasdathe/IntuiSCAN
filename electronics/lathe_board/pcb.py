"""Place, route and pour the lathe board. Run with KiCad's python: see build.sh.

pcb.py place <netlist.xml> <footprint dir> <out.dsn>   -> lathe_board.kicad_pcb, unrouted
pcb.py finish <routed.ses>                             -> tracks imported, ground poured on both sides
"""
import os
import re
import sys
import xml.etree.ElementTree as ET

import pcbnew as P

import design as D

HERE = os.path.dirname(os.path.abspath(__file__))
PCB = os.path.join(HERE, D.NAME + ".kicad_pcb")
mm = P.FromMM
BOTH = (P.F_Cu, P.B_Cu)
LABELS = {"J1": ["5V", "G", "A", "B", "Z"], "J2": ["G", "A", "B", "Z"], "J3": ["A+", "A-", "B+", "B-", "Z+", "Z-", "G"],
          "J4": ["5V", "5V", "G", "G", "SA", "SB", "SZ", "ZA", "ZB", "ZZ"], "J5": ["5V", "G"]}
TITLES = {"J1": "SPINDLE ENCODER", "J2": "CONTROLLER", "J3": "Z DRIVE", "J4": "SCANNER", "J5": "5.2 V IN"}


def at(u, v):
    return P.VECTOR2I(mm(120 + u), mm(100 - v))


def text(b, s, u, v, layer, size=1.0):
    t = P.PCB_TEXT(b)
    t.SetText(s), t.SetPosition(at(u, v)), t.SetLayer(layer)
    t.SetTextSize(P.VECTOR2I(mm(size), mm(size))), t.SetTextThickness(mm(max(0.12, size * 0.15)))
    if layer == P.B_SilkS:
        t.SetMirrored(True)
    b.Add(t)


def area(b, name, layer, corners, net=None):
    """Ground pour, or without a net an area that keeps tracks and copper out."""
    z = P.ZONE(b)
    (u0, v0), (u1, v1) = corners
    o = z.Outline()
    o.NewOutline()
    for u, v in ((u0, v0), (u1, v0), (u1, v1), (u0, v1)):
        q = at(u, v)
        o.Append(q.x, q.y)
    z.SetLayer(layer), z.SetZoneName(name)
    if net is None:
        z.SetIsRuleArea(True), z.SetDoNotAllowTracks(True), z.SetDoNotAllowVias(True), z.SetDoNotAllowZoneFills(True)
        z.SetDoNotAllowPads(False), z.SetDoNotAllowFootprints(False)
    else:
        z.SetNet(b.FindNet(net)), z.SetLocalClearance(mm(0.25)), z.SetMinThickness(mm(0.25))
        z.SetThermalReliefGap(mm(0.3)), z.SetThermalReliefSpokeWidth(mm(0.5)), z.SetIslandRemovalMode(P.ISLAND_REMOVAL_MODE_ALWAYS)
    b.Add(z)


def ground(b, lay):
    w, h = D.BOARD_W / 2 - 0.35, D.BOARD_H / 2 - 0.35
    area(b, "GND", lay, ((-w, h), (w, -h)), "GND")


def place(net_xml, fpdir, dsn):
    root = ET.parse(net_xml).getroot()
    if os.path.exists(PCB):
        os.remove(PCB)
    b = P.BOARD()
    s = b.GetDesignSettings()
    s.SetBoardThickness(mm(D.BOARD_T))
    s.m_CopperEdgeClearance = mm(0.3)
    of = {}
    for n in root.iter("net"):
        ni = P.NETINFO_ITEM(b, n.get("name"))
        b.Add(ni)
        for k in n.iter("node"):
            of[(k.get("ref"), k.get("pin"))] = ni
    comp = {c.get("ref"): c for c in root.iter("comp")}
    for ref, p in D.PARTS.items():
        lib, name = p["fp"].split(":")
        f = P.FootprintLoad(os.path.join(fpdir, lib + ".pretty"), name)
        f.SetFPID(P.LIB_ID(lib, name)), b.Add(f), f.SetReference(ref), f.SetValue(p["value"])
        u, v, rot = p["at"]
        f.SetPosition(at(u, v)), f.SetOrientationDegrees(rot)
        f.SetPath(P.KIID_PATH("/" + comp[ref].find("tstamps").text.split()[0]))
        f.SetField("Part", p["part"]), f.GetField("Part").SetVisible(False)
        r = f.Reference()
        r.SetLayer(P.F_Fab), r.SetTextSize(P.VECTOR2I(mm(0.7), mm(0.7))), r.SetTextThickness(mm(0.1)), r.SetPosition(f.GetPosition())
        f.Value().SetVisible(False)
        for g in f.GraphicalItems():       # drop the libraries' second reference text on the Fab layer
            if isinstance(g, P.PCB_TEXT) and "REFERENCE" in g.GetText():
                g.SetText("")
        for pad in f.Pads():
            if (ref, pad.GetNumber()) in of:
                pad.SetNet(of[(ref, pad.GetNumber())])
    for i, (u, v) in enumerate(D.HOLES):
        f = P.FootprintLoad(os.path.join(fpdir, "MountingHole.pretty"), "MountingHole_3.2mm_M3")
        f.SetFPID(P.LIB_ID("MountingHole", "MountingHole_3.2mm_M3")), f.SetReference(f"H{i + 1}"), f.SetPosition(at(u, v))
        f.SetAttributes(P.FP_BOARD_ONLY | P.FP_EXCLUDE_FROM_POS_FILES | P.FP_EXCLUDE_FROM_BOM)
        f.Reference().SetVisible(False), f.Value().SetVisible(False), b.Add(f)
        for lay in BOTH:
            area(b, f"screw H{i + 1}", lay, ((u - 3.3, v + 3.3), (u + 3.3, v - 3.3)))
    e = P.PCB_SHAPE(b, P.SHAPE_T_RECT)
    w, h = D.BOARD_W / 2, D.BOARD_H / 2
    e.SetLayer(P.Edge_Cuts), e.SetStart(at(-w, h)), e.SetEnd(at(w, -h)), e.SetWidth(mm(0.1)), b.Add(e)
    for ref, names in LABELS.items():
        u, v = D.PLUGS[ref]
        up = v > 0
        for i, s_ in enumerate(names):
            text(b, s_, u + 2.5 * i, v - 4.5 if up else v + 3.5, P.F_SilkS, 0.8)
        text(b, TITLES[ref], u + 1.25 * (len(names) - 1), v + 3.6 if up else v - 4.3, P.F_SilkS, 0.9)
    for i, s_ in enumerate(("IntuiSCAN lathe board v0.1", "Z drive: C00.1A = 0, C00.28 = 1250", "Set the supply to 5.2 V")):
        text(b, s_, 8, 2 - 2.2 * i, P.B_SilkS, 1.2)
    ground(b, P.B_Cu)          # the router sees one ground plane and gives every SMD ground pad a via
    P.SaveBoard(PCB, b)
    b = P.LoadBoard(PCB)
    assert P.ExportSpecctraDSN(b, dsn)
    wide_tracks(dsn)


def wide_tracks(dsn):
    """Give the router the widths of design.WIDE: the export puts every net into one class."""
    with open(dsn, encoding="utf8") as f:
        s = f.read()
    i = s.index("(class kicad_default")
    j = s.index("(circuit", i)
    k = s.index("(rule", j)
    nets, more = s[i + len("(class kicad_default"):j], ""
    for n, x in D.WIDE.items():
        nets, hits = re.subn(rf"(?<=\s)/{re.escape(n)}(?=\s)", "", nets, count=1)
        assert hits == 1, n
        more += f"    (class {n.strip('+')}_wide /{n}\n      {s[j:k]}(rule (width {x * 1000:g}) (clearance 200))\n    )\n"
    end = s.index("\n    )", k) + len("\n    )\n")
    rule = re.sub(r"\(width [\d.]+\)", "(width 250)", s[k:end])
    with open(dsn, "w", encoding="utf8") as f:
        f.write(s[:i] + "(class kicad_default" + nets + s[j:k] + rule + more + s[end:])


def stitch(b, step=6.0, gap=0.55):
    """Ground vias on a grid wherever both sides are free: they join the two pours across the tracks."""
    box = [t.GetBoundingBox() for t in b.GetTracks()] + [p.GetBoundingBox() for f in b.GetFootprints() for p in f.Pads()]
    r = mm(0.3 + gap)
    for i in range(int(D.BOARD_W // step) + 1):
        for j in range(int(D.BOARD_H // step) + 1):
            u, v = -D.BOARD_W / 2 + 2.0 + step * i, -D.BOARD_H / 2 + 1.5 + step * j
            q = at(u, v)
            if abs(u) > D.BOARD_W / 2 - 1 or abs(v) > D.BOARD_H / 2 - 1 or any((u - x) ** 2 + (v - y) ** 2 < 25 for x, y in D.HOLES):
                continue
            if any(k.GetLeft() - r < q.x < k.GetRight() + r and k.GetTop() - r < q.y < k.GetBottom() + r for k in box):
                continue
            k = P.PCB_VIA(b)
            k.SetPosition(q), k.SetWidth(mm(0.6)), k.SetDrill(mm(0.3)), k.SetNet(b.FindNet("GND")), k.SetLocked(True), b.Add(k)


def finish(ses):
    b = P.LoadBoard(PCB)
    assert P.ImportSpecctraSES(b, ses)
    stitch(b)
    ground(b, P.F_Cu)
    P.ZONE_FILLER(b).Fill(b.Zones())
    P.SaveBoard(PCB, b)


if __name__ == "__main__":
    {"place": place, "finish": finish}[sys.argv[1]](*sys.argv[2:])
