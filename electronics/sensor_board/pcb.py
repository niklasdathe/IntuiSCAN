"""Place the parts, route and pour the board. Run with KiCad's python: see build.sh.

pcb.py place <netlist.xml> <footprint dir> <out.dsn>   -> sensor_board.kicad_pcb, unrouted
pcb.py finish <routed.ses>                             -> tracks imported, ground poured on both sides
"""
import os
import sys
import xml.etree.ElementTree as ET

import pcbnew as P

import design as D

HERE = os.path.dirname(os.path.abspath(__file__))
PCB = os.path.join(HERE, "sensor_board.kicad_pcb")
CX, CY = 100.0, 100.0                 # board centre on the KiCad page
mm = P.FromMM


def at(x, z):
    return P.VECTOR2I(mm(CX + x), mm(CY - z))


def text(b, s, x, z, layer, size=0.8, just=None):
    t = P.PCB_TEXT(b)
    t.SetText(s)
    t.SetPosition(at(x, z))
    t.SetLayer(layer)
    t.SetTextSize(P.VECTOR2I(mm(size), mm(size)))
    t.SetTextThickness(mm(max(0.1, size * 0.15)))
    if layer == P.B_SilkS:
        t.SetMirrored(True)
    if just is not None:
        t.SetHorizJustify(just)
    b.Add(t)


def no_copper(b, name, x, z, hx, hz, layers, tracks):
    """Rule area centred on x, z: no ground pour, and no tracks or vias either unless `tracks`."""
    k = P.ZONE(b)
    k.SetIsRuleArea(True)
    k.SetDoNotAllowTracks(not tracks)
    k.SetDoNotAllowVias(not tracks)
    k.SetDoNotAllowZoneFills(True)
    k.SetDoNotAllowPads(False)
    k.SetDoNotAllowFootprints(False)
    k.SetLayerSet(layers)
    k.SetZoneName(name)
    o = k.Outline()
    o.NewOutline()
    for dx, dz in ((-1, -1), (1, -1), (1, 1), (-1, 1)):
        v = at(x + dx * hx, z + dz * hz)
        o.Append(v.x, v.y)
    b.Add(k)


def ground(b, lay):
    w, h = D.BOARD_W / 2, D.BOARD_H / 2
    zn = P.ZONE(b)
    zn.SetLayer(lay)
    zn.SetNet(b.FindNet("GND"))
    zn.SetAssignedPriority(0)
    o = zn.Outline()
    o.NewOutline()
    for x, z in ((-w, -h), (w, -h), (w, h), (-w, h)):
        v = at(x * (1 - 0.35 / w), z * (1 - 0.35 / h))
        o.Append(v.x, v.y)
    zn.SetLocalClearance(mm(0.2))
    zn.SetMinThickness(mm(0.2))
    zn.SetThermalReliefGap(mm(0.25))
    zn.SetThermalReliefSpokeWidth(mm(0.3))
    zn.SetIslandRemovalMode(P.ISLAND_REMOVAL_MODE_ALWAYS)
    b.Add(zn)


def place(net_xml, fpdir, dsn):
    root = ET.parse(net_xml).getroot()
    if os.path.exists(PCB):
        os.remove(PCB)
    b = P.BOARD()
    s = b.GetDesignSettings()
    s.SetBoardThickness(mm(D.BOARD_T))
    s.m_CopperEdgeClearance = mm(0.3)
    nets, of = {}, {}
    for n in root.iter("net"):
        ni = P.NETINFO_ITEM(b, n.get("name"))
        b.Add(ni)
        nets[n.get("name")] = ni
        for k in n.iter("node"):
            of[(k.get("ref"), k.get("pin"))] = ni
    comp = {c.get("ref"): c for c in root.iter("comp")}
    for ref, p in D.PARTS.items():
        lib, name = p["fp"].split(":")
        d = os.path.join(HERE if lib == "sensor_board" else fpdir, lib + ".pretty")
        f = P.FootprintLoad(d, name)
        f.SetFPID(P.LIB_ID(lib, name))
        b.Add(f)
        f.SetReference(ref)
        f.SetValue(p["value"])
        x, z, rot = p["at"]
        f.SetPosition(at(x, z))
        f.SetOrientationDegrees(rot)
        f.SetPath(P.KIID_PATH("/" + comp[ref].find("tstamps").text.split()[0]))
        for k, v in (("Part", p["part"]),):
            if v:
                f.SetField(k, v)
                f.GetField(k).SetVisible(False)
        if ref == "RV1":                  # the library names a model it does not ship
            f.Models().clear()
            m = P.FP_3DMODEL()
            m.m_Filename = "${KIPRJMOD}/sensor_board.3dshapes/Trimmer_3224W.wrl"
            f.Models().append(m)
        r = f.Reference()
        r.SetLayer(P.F_Fab)
        r.SetTextSize(P.VECTOR2I(mm(0.7), mm(0.7)))
        r.SetTextThickness(mm(0.1))
        r.SetPosition(f.GetPosition() if ref != "U1" else at(0, -17.5))
        f.Value().SetVisible(False)
        for g in f.GraphicalItems():       # drop the libraries' second reference text on the Fab layer
            if isinstance(g, P.PCB_TEXT) and "REFERENCE" in g.GetText():
                g.SetVisible(False) if hasattr(g, "SetVisible") else None
                g.SetText("")
        for pad in f.Pads():
            if (ref, pad.GetNumber()) in of:
                pad.SetNet(of[(ref, pad.GetNumber())])
    for i, (x, z) in enumerate(D.HOLES):
        f = P.FootprintLoad(os.path.join(HERE, "sensor_board.pretty"), "MountingHole_M2.5")
        f.SetFPID(P.LIB_ID("sensor_board", "MountingHole_M2.5"))
        f.SetReference(f"H{i + 1}")
        f.SetPosition(at(x, z))
        b.Add(f)
        # the router does not see the clearance of slotted holes
        no_copper(b, f"screw head H{i + 1}", x, z, 2.35, 2.35 + D.HOLE_SLOT / 2, P.LSET.AllCuMask(), tracks=False)
    w, h = D.BOARD_W / 2, D.BOARD_H / 2
    e = P.PCB_SHAPE(b, P.SHAPE_T_RECT)
    e.SetLayer(P.Edge_Cuts)
    e.SetStart(at(-w, h))
    e.SetEnd(at(w, -h))
    e.SetWidth(mm(0.1))
    b.Add(e)
    text(b, "INV", -11.3, 9.0, P.F_SilkS, 0.8)
    text(b, "NON", -8.3, 9.0, P.F_SilkS, 0.8)
    text(b, "DARK", 9.8, -18.3, P.F_SilkS, 0.8)
    text(b, "IntuiSCAN sensor board", 0, 23.0, P.B_SilkS, 0.8)
    text(b, "TCD1304  v0.1", 0, 21.6, P.B_SilkS, 0.8)
    text(b, "J1, top to bottom:", 0, -15.6, P.B_SilkS, 0.8)
    text(b, "1 +5V  2 GND  3 ICG  4 fM", 0, -17.2, P.B_SilkS, 0.8)
    text(b, "5 SH  6 GND  7 OS  8 OSx4", 0, -18.6, P.B_SilkS, 0.8)
    ground(b, P.B_Cu)          # the router sees one ground plane and gives every SMD ground pad a via
    P.SaveBoard(PCB, b)
    black_mask()
    b = P.LoadBoard(PCB)
    assert P.ExportSpecctraDSN(b, dsn)


def black_mask():
    """Matt black solder mask on both sides: the board faces the light path."""
    s = open(PCB, encoding="utf8").read()
    stack = """(setup
		(stackup
			(layer "F.SilkS" (type "Top Silk Screen") (color "White"))
			(layer "F.Mask" (type "Top Solder Mask") (color "Black") (thickness 0.01))
			(layer "F.Cu" (type "copper") (thickness 0.035))
			(layer "dielectric 1" (type "core") (thickness 1.51) (material "FR4") (epsilon_r 4.5) (loss_tangent 0.02))
			(layer "B.Cu" (type "copper") (thickness 0.035))
			(layer "B.Mask" (type "Bottom Solder Mask") (color "Black") (thickness 0.01))
			(layer "B.SilkS" (type "Bottom Silk Screen") (color "White"))
			(copper_finish "None")
			(dielectric_constraints no)
		)"""
    assert s.count("(setup") == 1 and "(stackup" not in s
    open(PCB, "w", encoding="utf8").write(s.replace("(setup", stack, 1))


def finish(ses):
    b = P.LoadBoard(PCB)
    assert P.ImportSpecctraSES(b, ses)
    # the CCD's unused pins take their ground from the back plane only: no slivers between the front
    # tracks, and less copper to heat when the sockets are soldered
    front = P.LSET()
    front.AddLayer(P.F_Cu)
    for name, first, last in (("pins 6-11", 6, 11), ("pins 12-20", 12, 20)):
        (x, z0), (_, z1) = D.ccd_pin(first), D.ccd_pin(last)
        no_copper(b, name, x, (z0 + z1) / 2, 1.1, abs(z1 - z0) / 2 + 1.1, front, tracks=True)
    ground(b, P.F_Cu)
    P.ZONE_FILLER(b).Fill(b.Zones())
    P.SaveBoard(PCB, b)


if __name__ == "__main__":
    {"place": place, "finish": finish}[sys.argv[1]](*sys.argv[2:])
