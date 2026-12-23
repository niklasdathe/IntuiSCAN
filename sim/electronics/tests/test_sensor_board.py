"""TCD1304 sensor board (issue #105): circuit against the datasheets, board file against the design,
and the fit in the v3 receiver. Reads the KiCad files as text, so KiCad is not needed.

The schematic (ERC) and layout (DRC with schematic parity) are checked by KiCad itself in
electronics/sensor_board/build.sh; the reports are in electronics/sensor_board/fab/.
"""
import math
import os
import sys

import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
SB = os.path.join(ROOT, "electronics", "sensor_board")
sys.path[:0] = [SB, os.path.join(ROOT, "cad", "gen"), ROOT]

import design as D   # noqa: E402
import sx            # noqa: E402


@pytest.fixture(scope="module")
def pcb():
    with open(os.path.join(SB, "sensor_board.kicad_pcb"), encoding="utf8") as f:
        return sx.load(f.read())


def pads(pcb):
    """{(ref, pad): (x, z, net, drill)} in the board frame, plus the holes without copper."""
    out, holes = {}, []
    for f in sx.find(pcb, "footprint"):
        ref = next(str(p[2]) for p in sx.find(f, "property") if p[1] == "Reference")
        at = [float(v) for v in sx.find(f, "at")[0][1:]]
        a = math.radians(at[2] if len(at) > 2 else 0.0)
        for p in sx.find(f, "pad"):
            q = [float(v) for v in sx.find(p, "at")[0][1:3]]
            # KiCad: y down, angles counter-clockwise on the screen
            x = at[0] + q[0] * math.cos(a) + q[1] * math.sin(a) - 100.0
            y = at[1] - q[0] * math.sin(a) + q[1] * math.cos(a) - 100.0
            dr = sx.find(p, "drill")
            net = sx.find(p, "net")
            if p[2] == "np_thru_hole":
                holes.append((x, -y, [float(v) for v in dr[0][2:]]))
            else:
                out[(ref, str(p[1]))] = (x, -y, str(net[0][-1]).lstrip("/") if net else "", float(dr[0][1]) if dr else 0.0)
    return out, holes


# ------------------------------------------------------------------ circuit
def test_ccd_supply_and_drive_levels():
    # Reference: Toshiba TCD1304DG datasheet, operating conditions: VAD = VDD 3.0..5.5 V, pulse high level at
    # least VDD - 0.5 V, master clock above 2.4 MHz only with VAD >= 4.0 V. TI SN74AHC86 (SCLS249):
    # V_IH 2.1 V at 3 V and 3.85 V at 5.5 V. TI TPS736: V_FB 1.204 V, R1 || R2 near 19 kohm.
    v = D.v_ccd()
    assert 4.0 <= v <= 5.5
    assert D.R_FB1 * D.R_FB2 / (D.R_FB1 + D.R_FB2) == pytest.approx(19e3, rel=0.03)
    assert 3.3 < v - 0.5, "3.3 V logic alone would miss the CCD's high level, so the drivers are needed"
    v_ih = 2.1 + (v - 3.0) * (3.85 - 2.1) / 2.5
    assert v_ih < 3.3 - 0.4


def test_driver_edges_against_the_ccd_input_capacitance():
    # Reference: TCD1304DG datasheet, input capacitance phi-M 10 pF, SH 600 pF, ICG 250 pF (typical) and
    # SH pulse width at least 1000 ns; closed form RC. A phi-M half period at 4 MHz is 125 ns.
    # 10-90 % rise = 2.2 RC, with 50 ohm assumed for the gate itself.
    assert 2.2 * (D.R_SH + 50) * 600e-12 < 0.25 * 1000e-9
    assert 2.2 * (D.R_ICG + 50) * 250e-12 < 0.25 * 1000e-9
    assert 2.2 * (D.R_FM + 50) * 30e-12 < 0.25 * 125e-9


def test_gain_stage_covers_the_ccd_output_spread():
    # Reference: TCD1304DG datasheet: OS level in the dark 1.5..3.5 V, saturation 600 mV typical, falling with
    # light. Closed form: ideal inverting amplifier. The ADC range is 0..3.3 V.
    lo, hi = D.trim_range()
    for v_os in (1.5, 2.5, 3.5):
        vt = D.trim_for(v_os)
        assert lo <= vt <= hi
        dark, full = D.os_gain(v_os, vt), D.os_gain(v_os - 0.6, vt)
        assert dark == pytest.approx(0.3)
        assert dark < full < 3.0
    # inverting amplifier by nodal analysis: the currents into the summing node cancel
    v_out = D.os_gain(2.1, 2.0)
    assert (2.1 - 2.0) / D.R_IN + (v_out - 2.0) / D.R_F == pytest.approx(0.0, abs=1e-9)


def test_output_settles_inside_a_pixel():
    # Reference: Microchip MCP6022 (DS20001685): 10 MHz, 7 V/us; Rossel firmware: pixel clock = fM / 4, so 2 us
    # per pixel at fM = 2 MHz. At 4 MHz (1 us) the upper estimate does not fit: a stated limit.
    assert D.settle_us() < 2.0
    assert D.settle_us() > 1.0


def test_clamp_current_stays_inside_the_reference():
    # Reference: TI LM4040 datasheet SLOS456, recommended operating conditions: 15 mA maximum cathode current.
    assert D.clamp_current() < 15e-3


def test_reference_pins_are_the_makers():
    # Reference: TI LM4040 datasheet SLOS456, pin functions, DBZ package: 1 cathode, 2 anode, 3 must float or go to the anode.
    # Editions of the Diodes Inc. sheet name another pin to leave open, so the part number belongs to the check (issue #179).
    import importlib.util
    spec = importlib.util.spec_from_file_location("carrier_design", os.path.join(ROOT, "electronics", "carrier_board", "design.py"))
    c = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(c)
    for b in (D, c):
        d = b.PARTS["D1"]
        assert "LM4040C30IDBZR" in d["part"] and d["nets"] == {"1": "VREF3", "2": "GND"} and b.NC["D1"] == ["3"]


# ------------------------------------------------------------------ board file
def test_board_file_matches_the_design(pcb):
    # Reference: consistency of the routed file with design.py (regression; KiCad's DRC checks parity with
    # the schematic): every pad carries the net of the design table.
    P, _ = pads(pcb)
    for ref, p in D.PARTS.items():
        for pin, net in p["nets"].items():
            assert P[(ref, pin)][2] == net, (ref, pin)


def test_ccd_footprint_is_the_package_code(pcb):
    # Reference: package code WDIP22-G-400-2.54H of the TCD1304DG datasheet: 22 pins, rows 400 mil apart,
    # 2.54 mm pitch; pin names of its pin table (1 VDD, 2 VAD, 3 ICG, 4 phi-M, 5 SH, 21 OS, 22 SS).
    P, _ = pads(pcb)
    c = {int(k[1]): v for k, v in P.items() if k[0] == "U1"}
    assert sorted(c) == list(range(1, 23))
    assert c[22][0] - c[1][0] == pytest.approx(400 * 0.0254)
    assert c[1][1] == pytest.approx(c[22][1])            # DIP numbering: down one side, up the other
    assert c[1][1] - c[2][1] == pytest.approx(2.54)
    assert c[1][1] - c[11][1] == pytest.approx(25.4)
    assert c[1][0] < c[22][0]                            # pin 1 at the top left seen from the glass
    assert [c[n][2] for n in (1, 2, 3, 4, 5, 21, 22)] == ["+4V0", "+4V0", "ICG", "FM", "SH", "OS", "GND"]
    # Reference: typical drive circuit, TCD1304DG datasheet page 11: the NC pins 6..20 go to ground
    assert {c[n][2] for n in range(6, 21)} == {"GND"}


def test_outline_and_holes(pcb):
    # Reference: issue #105 and cad/gen/tls2v3.py: at most 26 x 50 mm, M2.5 holes at +-10 / +-21 mm;
    # M2.5 clearance hole 2.9 mm, ISO 273 medium series.
    r = next(x for x in sx.find(pcb, "gr_rect") if sx.find(x, "layer")[0][1] == "Edge.Cuts")
    a, b = ([float(v) for v in sx.find(r, k)[0][1:3]] for k in ("start", "end"))
    assert (abs(b[0] - a[0]), abs(b[1] - a[1])) == pytest.approx((26.0, 50.0))
    _, holes = pads(pcb)
    assert sorted((round(x, 3), round(z, 3), *d) for x, z, d in holes) == \
        sorted((x, z, 2.9, 4.1) for x in (-10.0, 10.0) for z in (-21.0, 21.0))


def test_ccd_geometry_from_the_drawing():
    # Reference: TCD1304DG datasheet page 13 (package drawing) and page 1 (3648 pixels of 8 um): the pixel line is
    # centred on the package within 0.05 mm both ways, so a board centred on the pins needs no offset. The slots
    # take up the +-0.8 mm tolerance of the first pixel, which is 1.6 mm at the object.
    line = 3648 * 0.008
    assert D.CCD_FIRST_PIXEL + line / 2 == pytest.approx(D.CCD_PKG[1] / 2, abs=0.05)
    assert D.CCD_PIXEL_X == pytest.approx(D.CCD_PKG[0] / 2)
    assert D.HOLE_SLOT / 2 + (D.HOLE_D - 2.5) / 2 >= D.CCD_FIRST_PIXEL_TOL - 1e-9
    # Reference: closed form, plane plate in a converging beam: focus shift t (1 - 1/n)
    deep, seen = D.glass_to_pixel()
    assert deep == pytest.approx(3.22 - 1.7)
    assert deep - seen == pytest.approx(0.7 / 3)


# ------------------------------------------------------------------ fit in the receiver
def test_fit_in_the_receiver():
    # Reference: closed form on the CAD layout: the board, its tails and its plug stay inside the 76 x 76 mm
    # tube at both ends of the X travel, the tails clear the carrier, the pixel plane stays where the ray
    # trace puts it (params/tls2.yaml sensor_y_mm) and the carrier keeps its focus travel to the L2 bar.
    import tls2v2 as T
    import tls2v3 as V3
    from sim.optics.receiver import load_params
    P = load_params()
    L = V3.layout()
    names = {x.name for x, g in V3.head(L)}
    a, b, y0, y1 = V3.ext(L, 1)
    tx = L.tr["sensor_x"]
    assert L.sf_rx + D.BOARD_W / 2 + tx < b - V3.TW
    assert L.sf_rx - D.BOARD_W / 2 - 6.0 - tx > a + V3.TW
    assert V3.ZP < V3.ZA - D.BOARD_H / 2 and V3.ZA + D.BOARD_H / 2 < V3.ZT
    assert D.TAIL < V3.STANDOFF
    assert L.sf_rx + L.y_pix == pytest.approx(P["receiver"]["sensor_y_mm"]["value"], abs=0.02)
    board_front = L.y_pix - V3.PIX_DEPTH + V3.CCD_FRONT
    carrier_front = board_front + D.BOARD_T + V3.STANDOFF + V3.ANG60[1] - V3.SC_FOOT
    l2_bar_end = max(T.box_x((e[0] - L.sf_rx, e[1], e[2] - L.sf_rx, e[3]), L.pc)[1] for e in L.L2) + 8.0
    assert carrier_front - l2_bar_end > L.tr["sensor_focus"]
    assert board_front + D.BOARD_T + V3.STANDOFF + V3.ANG60[1] + L.tr["sensor_focus"] < y1
    assert "tls2v3_sensor_board_ccd" in names
