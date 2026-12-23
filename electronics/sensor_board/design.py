"""TCD1304 sensor board for the 80 x 80 receiver (issue #105): the one source of the design.

Circuit, values, placement and the analogue calculations. No KiCad import here, so the tests
(sim/electronics/tests/test_sensor_board.py) run anywhere; build.py turns this into the KiCad
schematic, layout and fabrication files. The circuit is our own, designed from the datasheets below.

Board frame: x to the right and z up, seen from the lens (CCD side); origin at the board centre,
which is also the centre of the CCD pins. z is the pixel line (machine X). KiCad's y is -z.

Sources (2026-12-22):
  [CCD]  Toshiba TCD1304DG datasheet (2026-05-20): pins, drive levels, input capacitance, OS level
  [AHC]  TI SN74AHC86 datasheet SCLS249: thresholds, output current, pinout
  [LDO]  TI TPS736 datasheet SBVS038: V_FB 1.204 V, R1 || R2 near 19 kohm, C_FB
  [OPA]  Microchip MCP6021/2/3/4 datasheet DS20001685: 10 MHz, 7 V/us, rail-to-rail
  [REF]  TI LM4040 datasheet SLOS456: 3.0 V shunt reference, 82 uA to 15 mA; DBZ package: 1 cathode, 2 anode, 3 open
  [ROS]  E. Rossel, tcd1304.wordpress.com: firmware pins and its default (inverting) pulse polarity
"""
from __future__ import annotations

import math

# ------------------------------------------------------------------ mechanics (mm)
BOARD_W, BOARD_H, BOARD_T = 26.0, 50.0, 1.6      # x, z, thickness (limit from cad/gen/tls2v3.py)
HOLES = [(sx * 10.0, sz * 21.0) for sx in (-1, 1) for sz in (-1, 1)]
HOLE_D = 2.9                                     # M2.5 clearance, ISO 273 medium
HOLE_SLOT = 1.2                                  # holes lengthened along z: the pixel line moves +-0.8 mm on the
                                                 # carrier (0.6 slot + 0.2 clearance), the CCD's own tolerance
CCD_ROW, CCD_PITCH, CCD_PINS = 10.16, 2.54, 22   # package code WDIP22-G-400-2.54H [CCD]
# Package drawing, [CCD] page 13 (checked on the owner's copy, issue #114):
CCD_PKG = (9.65, 41.6, 3.22)                     # x +-0.3, z +-0.5, height +-0.5 without the leads
CCD_FIRST_PIXEL, CCD_FIRST_PIXEL_TOL = 6.25, 0.8 # package edge at the pin 1/22 end to pixel S1
CCD_PIXEL_X = 4.825                              # pixel line to the long package edge, +-0.5
CCD_CHIP_H = 1.7                                 # package bottom to chip surface, +-0.3
CCD_GLASS, CCD_GLASS_N = 0.7, 1.5                # window
CCD_LEAD = (0.47, 0.25, 4.0)                     # width +-0.15, thickness, length below the package +-0.5
SOCKET_H = 2.8                                   # turned-pin strip body above the board: assumed, see doc
SOCKET_W = 2.54
TAIL = 1.6                                       # socket tails behind the board: 3.2 mm tail - board, assumed

# ------------------------------------------------------------------ circuit values
V_FB = 1.204
R_FB1, R_FB2 = 63.4e3, 27.0e3
V_REF = 3.0
R_TRIM, R_TRIM_LOW = 10e3, 6.8e3
R_IN, R_F = 1.0e3, 4.02e3
R_OUT = 330.0
R_BIAS = 1.0e3
R_ICG = R_SH = 100.0
R_FM = 47.0

SMD = {"R": "Resistor_SMD:R_0603_1608Metric", "C": "Capacitor_SMD:C_0603_1608Metric",
       "C8": "Capacitor_SMD:C_0805_2012Metric", "L": "Inductor_SMD:L_0603_1608Metric",
       "S3": "Package_TO_SOT_SMD:SOT-23", "S5": "Package_TO_SOT_SMD:SOT-23-5"}


def _p(sym, val, fp, part, at, nets, block, note=""):
    return dict(sym=sym, value=val, fp=fp, part=part, at=at, nets=nets, block=block, note=note)


def _r(val, at, a, b, block, note=""):
    return _p("Device:R", val, SMD["R"], f"{val} 1 % 0603", at, {"1": a, "2": b}, block, note)


def _c(val, at, a, block, big=False, note=""):
    return _p("Device:C", val, SMD["C8" if big else "C"],
              f"{val} " + ("X7R 10 V 0805" if big else "X7R 25 V 0603"), at, {"1": a, "2": "GND"}, block, note)


# at = (x, z, rotation in degrees counter-clockwise as seen from the front)
PARTS = {
    "J1": _p("Connector_Generic_MountingPin:Conn_01x08_MountingPin", "to STM32F401",
             "Connector_JST:JST_GH_SM08B-GHS-TB_1x08-1MP_P1.25mm_Horizontal", "JST SM08B-GHS-TB",
             (-9.85, -2.0, 270),
             {"1": "+5V", "2": "GND", "3": "ICG_IN", "4": "FM_IN", "5": "SH_IN", "6": "GND", "7": "OS_BUF",
              "8": "OS_GAIN", "MP": "GND"}, "conn", "plug GHR-08V-S"),
    "U1": _p("sensor_board:TCD1304DG", "TCD1304DG", "sensor_board:TCD1304DG_sockets",
             "Toshiba TCD1304DG(8Z,K) in 2 x 11-way 2.54 mm turned-pin strips", (0.0, 0.0, 0),
             {"1": "+4V0", "2": "+4V0", "3": "ICG", "4": "FM", "5": "SH", "21": "OS", "22": "GND",
              **{str(i): "GND" for i in range(6, 21)}}, "ccd", "NC pins 6-20 to ground as in the datasheet's drive circuit"),
    "U2": _p("74xx:74HC86", "74AHC86", "Package_SO:TSSOP-14_4.4x5mm_P0.65mm", "TI SN74AHC86PW", (0.0, 4.5, 0),
             {"1": "ICG_IN", "2": "POL", "3": "ICG_DRV", "4": "FM_IN", "5": "POL", "6": "FM_DRV", "7": "GND",
              "8": "SH_DRV", "9": "SH_IN", "10": "POL", "12": "GND", "13": "GND", "14": "+4V0"}, "clk"),
    "U3": _p("Regulator_Linear:TPS73601DBV", "TPS73601", SMD["S5"], "TI TPS73601DBV", (-2.0, 15.2, 0),
             {"1": "+5VA", "2": "GND", "3": "+5VA", "4": "FB", "5": "+4V0"}, "pwr"),
    "U4": _p("Amplifier_Operational:MCP6022", "MCP6022", "Package_SO:SOIC-8_3.9x4.9mm_P1.27mm",
             "Microchip MCP6022-I/SN", (9.8, 12.5, 90),
             {"1": "OS_FOL", "2": "OS_FOL", "3": "OS", "4": "GND", "5": "V_TRIM", "6": "INV", "7": "GAIN_OUT",
              "8": "+5VA"}, "amp"),
    "D1": _p("Reference_Voltage:LM4040DBZ-3", "LM4040-3.0", SMD["S3"], "TI LM4040C30IDBZR (SOT-23)", (9.8, -12.5, 0),
             {"1": "VREF3", "2": "GND"}, "ref"),
    "D2": _p("Diode:BAT54C", "BAT54C", SMD["S3"], "BAT54C (SOT-23)", (9.8, 0.0, 0),
             {"1": "OS_BUF", "2": "OS_GAIN", "3": "VREF3"}, "amp", "output clamp for the 3.3 V ADC"),
    "FB1": _p("Device:FerriteBead", "600R@100MHz", SMD["L"], "ferrite bead 600 ohm at 100 MHz, 0603", (-9.8, 10.5, 0),
              {"1": "+5V", "2": "+5VA"}, "pwr"),
    "RV1": _p("Device:R_Potentiometer_Trim", "10k", "Potentiometer_SMD:Potentiometer_Bourns_3224W_Vertical",
              "Bourns 3224W-1-103E", (9.8, -4.7, 0), {"1": "VREF3", "2": "V_TRIM", "3": "TRIM_LO"}, "ref",
              "dark level of OS_GAIN"),
    "JP1": _p("Jumper:SolderJumper_3_Bridged12", "INV | NON-INV",
              "Jumper:SolderJumper-3_P1.3mm_Bridged12_Pad1.0x1.5mm", "", (-9.8, 7.0, 0),
              {"1": "+4V0", "2": "POL", "3": "GND"}, "clk", "bridged 1-2: inverting, as the Rossel firmware expects"),
    "R1": _r("63.4k", (2.4, 16.8, 0), "+4V0", "FB", "pwr"),
    "R2": _r("27k", (2.4, 15.2, 0), "FB", "GND", "pwr"),
    "R3": _r("100R", (-1.9, 8.2, 0), "ICG_DRV", "ICG", "clk"),
    "R4": _r("47R", (-1.9, 0.8, 0), "FM_DRV", "FM", "clk"),
    "R5": _r("100R", (1.9, 0.8, 0), "SH_DRV", "SH", "clk"),
    "R6": _r("100k", (-9.8, -10.4, 0), "ICG_IN", "GND", "clk"),
    "R7": _r("100k", (-9.8, -12.1, 0), "FM_IN", "GND", "clk"),
    "R8": _r("100k", (-9.8, -13.8, 0), "SH_IN", "GND", "clk"),
    "R9": _r("1k", (9.8, 7.8, 0), "OS_FOL", "INV", "amp"),
    "R10": _r("4.02k", (9.8, 6.1, 0), "GAIN_OUT", "INV", "amp"),
    "R11": _r("330R", (9.8, 4.4, 0), "OS_FOL", "OS_BUF", "amp"),
    "R12": _r("330R", (9.8, 2.7, 0), "GAIN_OUT", "OS_GAIN", "amp"),
    "R13": _r("1k", (9.8, -15.1, 0), "+5VA", "VREF3", "ref"),
    "R14": _r("6.8k", (9.8, -8.2, 0), "TRIM_LO", "GND", "ref"),
    "C1": _c("10u", (-9.8, 12.4, 0), "+5VA", "pwr", big=True),
    "C2": _c("100n", (-9.8, 14.3, 0), "+5VA", "pwr"),
    "C3": _p("Device:C", "10n", SMD["C"], "10n C0G or X7R 0603", (2.4, 13.6, 0), {"1": "+4V0", "2": "FB"}, "pwr"),
    "C4": _c("10u", (2.0, 11.4, 0), "+4V0", "ccd", big=True),
    "C5": _c("100n", (-1.9, 11.6, 0), "+4V0", "ccd"),
    "C6": _c("100n", (-1.9, 9.9, 0), "+4V0", "ccd"),
    "C7": _c("100n", (1.9, 8.2, 0), "+4V0", "clk"),
    "C8": _c("100n", (9.8, 17.1, 0), "+5VA", "amp"),
    "C9": _c("100n", (9.8, -9.9, 0), "V_TRIM", "ref"),
    "C10": _c("1u", (9.8, -16.8, 0), "VREF3", "ref"),
}
NC = {"U2": ["11"], "D1": ["3"]}
POWER_NETS = ("+5V", "+5VA", "+4V0", "GND", "VREF3")

# cable: J1 pin -> name, Black Pill (STM32F401CCU6) pin of the Rossel firmware [ROS]
CABLE = [("1", "+5V", "5V"), ("2", "GND", "GND"), ("3", "ICG", "PA2"), ("4", "fM", "PA6"), ("5", "SH", "PA3"),
         ("6", "GND", "GND"), ("7", "OS unity", "(PA0)"), ("8", "OS x4", "PA0")]


def ccd_pin(n):
    """(x, z) of CCD pin n seen from the glass side: 1..11 down the left row, 12..22 up the right row."""
    i = n - 1 if n <= 11 else 22 - n
    return (-CCD_ROW / 2 if n <= 11 else CCD_ROW / 2), (5 - i) * CCD_PITCH


def glass_to_pixel():
    """Glass front to the pixel plane in mm: (geometric depth, depth seen by the ray trace). The window moves the
    focus back by t (1 - 1/n), so a trace without the window reaches the pixels that much earlier."""
    d = CCD_PKG[2] - CCD_CHIP_H
    return d, d - CCD_GLASS * (1 - 1 / CCD_GLASS_N)


# ------------------------------------------------------------------ analogue calculations
def v_ccd():
    return V_FB * (R_FB1 + R_FB2) / R_FB2


def gain():
    return R_F / R_IN


def trim_range():
    """Lowest and highest voltage the trimmer gives (its load is an op-amp input)."""
    return V_REF * R_TRIM_LOW / (R_TRIM + R_TRIM_LOW), V_REF


def trim_for(v_dark_os, v_dark_out=0.3):
    """Trimmer voltage that puts the dark level of OS_GAIN at v_dark_out."""
    g = gain()
    return (v_dark_out + g * v_dark_os) / (1 + g)


def os_gain(v_os, v_trim):
    g = gain()
    return v_trim * (1 + g) - g * v_os


def settle_us(step_os=0.6, gbw=10e6, slew=7e6, bits=12, c_load=300e-12):
    """Upper estimate (us) for OS_GAIN to settle to half a 12-bit LSB after a full-scale pixel step:
    slewing the whole step, then the closed-loop and output RC time constants added."""
    tau = (1 + gain()) / (2 * math.pi * gbw) + R_OUT * c_load
    return (gain() * step_os / slew + tau * math.log(2 ** (bits + 1))) * 1e6


def clamp_current(v_rail=5.25, v_f=0.3):
    """Current of both outputs into the 3.0 V shunt reference with the op-amp stuck at its rail (A)."""
    return 2 * (v_rail - V_REF - v_f) / R_OUT + (v_rail - V_REF) / R_BIAS
