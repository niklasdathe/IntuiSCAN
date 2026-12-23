"""Place, route and pour the temperature board. Run with KiCad's python: pcb.py <netlist.xml> <footprint dir>

All tracks are on the part side; ground is on both sides. The back carries nothing but the ground plane, so it lies flat
on the metal.
"""
import os
import sys
import xml.etree.ElementTree as ET

import pcbnew as P

import design as D

HERE = os.path.dirname(os.path.abspath(__file__))
PCB = os.path.join(HERE, "temp_board.kicad_pcb")
mm = P.FromMM
at = lambda x, y: P.VECTOR2I(mm(100 + x), mm(100 - y))

U = lambda n: (D.CHIP[0] + D.CHIP_PADS[n][0], D.CHIP[1] + D.CHIP_PADS[n][1])
J = lambda n: (D.WIRES_X, D.WIRE_PADS[n][1])
CX, CY = D.CAP[0], D.CAP[1] + 0.775                  # capacitor pad 1
TRACKS = {
    "SDA": [J("1"), (U("6")[0], J("1")[1]), U("6")],
    "SCL": [J("2"), (U("1")[0] - 0.35, J("2")[1]), U("1")],
    "+3V3": [J("4"), (5.6, J("4")[1]), (6.4, -2.2), (6.4, 0.2), (CX, CY + 0.0), (4.5, 0.55), (3.95, 0.0), U("5")],
}
VIAS = [(-3.4, 0.0), (-0.9, -0.2), (0.2, -0.2), (0.2, -1.9), (2.2, -1.9), (3.4, -1.9), (5.0, -2.1), (-1.6, 2.0), (1.0, 2.0), (5.0, 2.6), (6.3, 3.6)]


def text(b, s, x, y, layer, size, just=None):
    t = P.PCB_TEXT(b)
    t.SetText(s), t.SetPosition(at(x, y)), t.SetLayer(layer)
    t.SetTextSize(P.VECTOR2I(mm(size), mm(size))), t.SetTextThickness(mm(max(0.1, size * 0.15)))
    if layer == P.B_SilkS:
        t.SetMirrored(True)
    if just is not None:
        t.SetHorizJustify(just)
    b.Add(t)


def main(net_xml, fpdir):
    root = ET.parse(net_xml).getroot()
    if os.path.exists(PCB):
        os.remove(PCB)
    b = P.BOARD()
    b.GetDesignSettings().SetBoardThickness(mm(D.T))
    b.GetDesignSettings().m_CopperEdgeClearance = mm(0.3)
    net, of = {}, {}
    for n in root.iter("net"):
        i = P.NETINFO_ITEM(b, n.get("name"))
        b.Add(i)
        net[n.get("name").lstrip("/")] = i
        for k in n.iter("node"):
            of[(k.get("ref"), k.get("pin"))] = i
    comp = {c.get("ref"): c for c in root.iter("comp")}
    for ref, (x, y, rot) in {"J1": (D.WIRES_X, 0.0, 0), "U1": (*D.CHIP, 0), "C1": D.CAP}.items():
        _, val, fp, part = D.PARTS[ref]
        lib, name = fp.split(":")
        f = P.FootprintLoad(os.path.join(HERE if lib == "temp_board" else fpdir, lib + ".pretty"), name)
        f.SetFPID(P.LIB_ID(lib, name)), b.Add(f), f.SetReference(ref), f.SetValue(val)
        f.SetPosition(at(x, y)), f.SetOrientationDegrees(rot)
        f.SetPath(P.KIID_PATH("/" + comp[ref].find("tstamps").text.split()[0]))
        if part:
            f.SetField("Part", part), f.GetField("Part").SetVisible(False)
        f.Reference().SetLayer(P.F_Fab), f.Reference().SetVisible(False), f.Value().SetVisible(False)
        if ref == "C1":
            f.Models().clear()
            m = P.FP_3DMODEL()
            m.m_Filename = "${KIPRJMOD}/temp_board.3dshapes/C0603.wrl"
            f.Models().append(m)
            for g in f.GraphicalItems():
                if isinstance(g, P.PCB_TEXT):
                    g.SetText("")
        for pad in f.Pads():
            if (ref, pad.GetNumber()) in of:
                pad.SetNet(of[(ref, pad.GetNumber())])
    e = P.PCB_SHAPE(b, P.SHAPE_T_RECT)
    e.SetLayer(P.Edge_Cuts), e.SetStart(at(-D.W / 2, D.H / 2)), e.SetEnd(at(D.W / 2, -D.H / 2)), e.SetWidth(mm(0.1)), b.Add(e)
    for n, pts in TRACKS.items():
        for p, q in zip(pts, pts[1:]):
            t = P.PCB_TRACK(b)
            t.SetStart(at(*p)), t.SetEnd(at(*q)), t.SetWidth(mm(D.WIDTH)), t.SetLayer(P.F_Cu), t.SetNet(net[n]), b.Add(t)
    for x, y in VIAS:
        v = P.PCB_VIA(b)
        v.SetPosition(at(x, y)), v.SetWidth(mm(0.6)), v.SetDrill(mm(0.3)), v.SetNet(net["GND"]), b.Add(v)
    for lay in (P.F_Cu, P.B_Cu):
        z = P.ZONE(b)
        z.SetLayer(lay), z.SetNet(net["GND"])
        o = z.Outline()
        o.NewOutline()
        for sx, sy in ((-1, -1), (1, -1), (1, 1), (-1, 1)):
            v = at(sx * (D.W / 2 - 0.35), sy * (D.H / 2 - 0.35))
            o.Append(v.x, v.y)
        z.SetLocalClearance(mm(0.2)), z.SetMinThickness(mm(0.2)), z.SetThermalReliefGap(mm(0.25)), z.SetThermalReliefSpokeWidth(mm(0.3))
        z.SetIslandRemovalMode(P.ISLAND_REMOVAL_MODE_ALWAYS), b.Add(z)
    left = P.GR_TEXT_H_ALIGN_LEFT
    for n, s in (("1", "SDA"), ("2", "SCL"), ("3", "GND"), ("4", "3V3")):
        text(b, s, -3.6, J(n)[1] + (0.0 if n in "3" else 0.0), P.F_SilkS, 0.8, left)
    text(b, "0x48", 1.0, -3.9, P.F_SilkS, 0.8, left)
    text(b, "this side to the metal", 0, 1.0, P.B_SilkS, 0.8)
    text(b, "IntuiSCAN temp v0.1", 0, -1.0, P.B_SilkS, 0.8)
    P.SaveBoard(PCB, b)
    b = P.LoadBoard(PCB)                             # the filler needs the connections of a loaded board
    P.ZONE_FILLER(b).Fill(b.Zones())
    P.SaveBoard(PCB, b)


if __name__ == "__main__":
    main(*sys.argv[1:])
