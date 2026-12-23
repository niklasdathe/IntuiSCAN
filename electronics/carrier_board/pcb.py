"""Place the parts, route and pour the carrier board. Run with KiCad's python: see build.sh.

pcb.py place <netlist.xml> <footprint dir> <out.dsn>   -> carrier_board.kicad_pcb, unrouted
pcb.py finish <routed.ses>                             -> tracks imported, ground and heat spreader poured
"""
import os
import re
import sys
import xml.etree.ElementTree as ET

import pcbnew as P

import design as D

HERE = os.path.dirname(os.path.abspath(__file__))
PCB = os.path.join(HERE, "carrier_board.kicad_pcb")
mm = P.FromMM
BOTH = (P.F_Cu, P.B_Cu)


def at(u, v):
    return P.VECTOR2I(mm(120 + u), mm(100 - v))


def text(b, s, u, v, layer, size=1.0, just=None):
    t = P.PCB_TEXT(b)
    t.SetText(s), t.SetPosition(at(u, v)), t.SetLayer(layer)
    t.SetTextSize(P.VECTOR2I(mm(size), mm(size))), t.SetTextThickness(mm(max(0.1, size * 0.15)))
    if layer == P.B_SilkS:
        t.SetMirrored(True)
    if just is not None:
        t.SetHorizJustify(just)
    b.Add(t)


def area(b, name, layer, corners, net=None, prio=0, solid=False):
    """Copper pour of `net`, or without one a rule area that keeps the router out."""
    z = P.ZONE(b)
    (u0, v0), (u1, v1) = corners
    o = z.Outline()
    o.NewOutline()
    for u, v in ((u0, v0), (u1, v0), (u1, v1), (u0, v1)):
        q = at(u, v)
        o.Append(q.x, q.y)
    z.SetLayer(layer), z.SetZoneName(name)
    if net is None:
        z.SetIsRuleArea(True), z.SetDoNotAllowTracks(True), z.SetDoNotAllowVias(True), z.SetDoNotAllowZoneFills(False)
        z.SetDoNotAllowPads(False), z.SetDoNotAllowFootprints(False)
    else:
        z.SetNet(b.FindNet(net)), z.SetAssignedPriority(prio)
        z.SetLocalClearance(mm(0.25)), z.SetMinThickness(mm(0.25)), z.SetThermalReliefGap(mm(0.3)), z.SetThermalReliefSpokeWidth(mm(0.5))
        z.SetIslandRemovalMode(P.ISLAND_REMOVAL_MODE_ALWAYS)
        if solid:
            z.SetPadConnection(P.ZONE_CONNECTION_FULL)
    b.Add(z)


def ground(b, lay):
    w, h = D.BOARD_W / 2 - 0.35, D.BOARD_H / 2 - 0.35
    area(b, "GND", lay, ((-w, h), (w, -h)), "GND")


def track(b, net, pts, width, layer=P.F_Cu):
    for p, q in zip(pts, pts[1:]):
        t = P.PCB_TRACK(b)
        t.SetStart(at(*p)), t.SetEnd(at(*q)), t.SetWidth(mm(width)), t.SetLayer(layer), t.SetNet(b.FindNet(net)), t.SetLocked(True), b.Add(t)


def cool_vias():
    """Vias of the heat spreader, clear of Q1's pads and the cable plug."""
    (u0, v0), (u1, v1) = D.COOL
    return [(u, v) for u in (u0 + 1.2, u0 + 3.0, u0 + 4.8, u1 - 4.4, u1 - 2.8, u1 - 1.2) for v in (v0 - 1.4, v0 - 3.4, v0 - 5.4, v0 - 7.4)]


def via(b, net, u, v, size=0.6):
    k = P.PCB_VIA(b)
    k.SetPosition(at(u, v)), k.SetWidth(mm(size)), k.SetDrill(mm(0.3)), k.SetNet(b.FindNet(net)), k.SetLocked(True), b.Add(k)


def filters(b):
    """Six inputs side by side: resistor to capacitor on the front, across to the gates of U2 on the back."""
    pad = {p.GetNumber(): p.GetPosition() for p in b.FindFootprintByReference("U2").Pads()}
    row = {"9": 0, "5": 1, "11": 2, "3": 3, "13": 4, "1": 5}
    for (pin, _), n, u in zip(D.GATES, D.IN, D.COL):
        net, v = f"/{n}_F", 12.45 + 0.63 * row[pin]
        pu, pv = P.ToMM(pad[pin].x) - 120, 100 - P.ToMM(pad[pin].y)
        end = 26.3 if pu > D.PARTS["U2"]["at"][0] else 20.6
        track(b, net, [(u, 11.675), (u, 16.225)], 0.25)
        via(b, net, u, v), track(b, net, [(u, v), (end, v)], 0.25, P.B_Cu), via(b, net, end, v)
        track(b, net, [(end, v), (25.5 if end > 23 else 19.8, pv), (pu, pv)], 0.25)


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
        f = P.FootprintLoad(os.path.join(HERE if lib == "carrier_board" else fpdir, lib + ".pretty"), name)
        f.SetFPID(P.LIB_ID(lib, name)), b.Add(f), f.SetReference(ref), f.SetValue(p["value"])
        u, v, rot = p["at"]
        f.SetPosition(at(u, v)), f.SetOrientationDegrees(rot)
        f.SetPath(P.KIID_PATH("/" + comp[ref].find("tstamps").text.split()[0]))
        if p["part"]:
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
    # the LED's return is laid by hand: plug to the MOSFET's tab; the router stays out of the heat spreader
    j = (D.PLUGS["J2"][0], D.PLUG_V)
    track(b, "/LED_K", [j, (j[0], 13.5), (-32.0, 15.5), (-28.5, 15.5)], 1.5)
    filters(b)
    g = (D.PLUGS["J1"][0] + 18, D.PLUG_V)              # J1 pin 10, ground of the thermometer: tracks on all sides would cut it off
    track(b, "GND", [g, (g[0], 9.6)], 0.4, P.B_Cu), via(b, "GND", g[0], 9.6)
    for lay in BOTH:
        (u0, v0), (u1, v1) = D.COOL
        area(b, "heat spreader", lay, ((u0, v0), (u1, v1)))
    left = P.GR_TEXT_H_ALIGN_LEFT
    for ref, n in (("J2", ["LED-", "LED+"]), ("J4", ["VB", "D-", "D+", "G"]), ("J1", ["5", "G", "IC", "fM", "SH", "G", "O1", "O4", "3V", "G", "DA", "CL", "G", "G"]),
                   ("J3", ["5V", "5V", "G", "G", "SA", "SB", "SZ", "ZA", "ZB", "ZZ"])):
        for i, s_ in enumerate(n):
            text(b, s_, D.PLUGS[ref][0] + 2 * i + ((-1.6 + 1.2 * i * 1.0) if ref == "J2" else 0), 8.75, P.F_SilkS, 0.8)
    text(b, "SENSOR", 1.0, 10.3, P.F_SilkS, 1.0)
    text(b, "IntuiSCAN carrier v0.1", -27.0, -20.2, P.F_SilkS, 1.0)
    for i, s_ in enumerate(("IntuiSCAN carrier board v0.1", "J1 sensor  J2 LED  J3 cable chain  J4 USB", "5 V only, at J3. LED 350 mA")):
        text(b, s_, 14, 14.5 - 2.0 * i, P.B_SilkS, 1.1)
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
    nets = s[i + len("(class kicad_default"):j]
    more = ""
    for n, x in D.WIDE.items():
        assert re.search(rf"(?<=\s)/{re.escape(n)}(?=\s)", nets), n
        nets = re.sub(rf"(?<=\s)/{re.escape(n)}(?=\s)", "", nets, count=1)
        more += f"    (class {n.strip('+')}_wide /{n}\n      {s[j:k]}(rule (width {x * 1000:g}) (clearance 200))\n    )\n"
    end = s.index("\n    )", k) + len("\n    )\n")
    rule = re.sub(r"\(width [\d.]+\)", "(width 250)", s[k:end])
    with open(dsn, "w", encoding="utf8") as f:
        f.write(s[:i] + "(class kicad_default" + nets + s[j:k] + rule + more + s[end:])


def stitch(b, step=6.0, gap=0.55):
    """Ground vias on a grid wherever both sides are free: they join the two pours across the tracks."""
    box = [t.GetBoundingBox() for t in b.GetTracks()] + [p.GetBoundingBox() for f in b.GetFootprints() for p in f.Pads()]
    (u0, v0), (u1, v1) = D.COOL
    r = mm(0.3 + gap)
    for i in range(int(D.BOARD_W // step)):
        for j in range(int(D.BOARD_H // step) + 1):
            u, v = -D.BOARD_W / 2 + 2.0 + step * i, -D.BOARD_H / 2 + 1.5 + step * j * 41 / 42
            q = at(u, v)
            if any(k.GetLeft() - r < q.x < k.GetRight() + r and k.GetTop() - r < q.y < k.GetBottom() + r for k in box):
                continue
            if (u0 - 1 < u < u1 + 1 and v1 - 1 < v < v0 + 1) or any((u - x) ** 2 + (v - y) ** 2 < 16 for x, y in D.HOLES):
                continue
            via(b, "GND", u, v)


def finish(ses):
    b = P.LoadBoard(PCB)
    assert P.ImportSpecctraSES(b, ses)
    for z in list(b.Zones()):
        if z.GetZoneName() == "heat spreader":
            b.Delete(z)
    for lay in BOTH:
        area(b, "heat spreader LED_K", lay, D.COOL, "/LED_K", 1, True)
    for u, v in cool_vias():
        via(b, "/LED_K", u, v, 0.7)
    stitch(b)
    ground(b, P.F_Cu)
    P.ZONE_FILLER(b).Fill(b.Zones())
    P.SaveBoard(PCB, b)


if __name__ == "__main__":
    {"place": place, "finish": finish}[sys.argv[1]](*sys.argv[2:])
