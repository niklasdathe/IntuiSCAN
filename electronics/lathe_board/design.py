"""Scanner plug board in the lathe's cabinet (issue #183): the one source of the design.

It gives the scanner what its carrier board expects at the end of the cable chain (../carrier_board, plug J3): 5 V, the spindle
encoder and the Z signal as single 5 V lines. The Z drive has differential outputs, so a line receiver turns them into single
lines. The spindle encoder also goes to the lathe's controller: that branch is the bare encoder line, the scanner gets a buffered
copy, so a fault in the moving cable does not reach the controller. No KiCad import here, so the tests run anywhere.

Board frame: u to the right and v up, seen from the part side; origin at the board centre.

Sources (2026-12-23):
  [A6]   StepperOnline A6-RS manual, sections 3.7 and 4.1.6: PAO, PBO, PZO differential, 4 Mpps; C00.28 pulses per turn
  [LS]   TI AM26LS32A datasheet SLLS115: 4.75 to 5.25 V, output low 0.4 V at 4 mA, high 2.7 V, open inputs read high
  [HC]   TI SN74HC14 datasheet: thresholds at 4.5 V 0.9 to 3.13 V, 31 ns
  [LVC]  TI SN74LVC14A datasheet SCAS285, the scanner's input: 0.6 V and 2.0 V are the outermost thresholds
  [ENC]  Omron E6B2-CWZ6C datasheet: NPN open collector, 35 mA, 5 to 24 V
  [PTC]  Littelfuse 1812L110: holds 1.1 A; 0.21 ohm at most after a trip (from memory, unverified)
"""
from __future__ import annotations

import math

NAME = "lathe_board"
TITLE = "IntuiSCAN lathe board, 70 x 44 mm"
BOARD_W, BOARD_H, BOARD_T = 70.0, 44.0, 1.6
HOLES = [(-31.0, 18.0), (31.0, 18.0), (-31.0, -18.0), (31.0, -18.0)]       # M3, 3.2 mm (ISO 273 fine series)

R_PULL, R_SER, C_FILT, R_OUT, R_TERM = 2.2e3, 1.0e3, 100e-12, 47.0, 120.0
R6, C6 = "Resistor_SMD:R_0603_1608Metric", "Capacitor_SMD:C_0603_1608Metric"
XH = "Connector_JST:JST_XH_B{0}B-XH-A_1x{0:02d}_P2.50mm_Vertical"


def _p(sym, val, fp, part, at, nets):
    return dict(sym=sym, value=val, fp=fp, part=part, at=at, nets=nets)


def _r(val, at, a, b):
    return _p("Device:R", val, R6, f"{val} 1 % 0603", at, {"1": a, "2": b})


def _c(val, at, a, kind="X7R 25 V"):
    return _p("Device:C", val, C6, f"{val} {kind} 0603", at, {"1": a, "2": "GND"})


def _j(n, what, u, v, nets):
    return _p(f"Connector_Generic:Conn_01x{n:02d}", what, XH.format(n), f"JST B{n}B-XH-A", (u, v, 0), {str(i + 1): x for i, x in enumerate(nets)})


ABZ = "ABZ"
TOP, BOT = 17.0, -17.0
PLUGS = {"J3": (-24.0, TOP), "J1": (-3.0, TOP), "J2": (13.0, TOP), "J4": (-16.0, BOT), "J5": (16.0, BOT)}
GATES = [("1", "2", "3", "4"), ("5", "6", "9", "8"), ("11", "10", "13", "12")]       # 74HC14: in, out, in, out for A, B, Z: twice inverted
RECV = [("2", "1", "3"), ("6", "7", "5"), ("10", "9", "11")]                         # AM26LS32: A (+), B (-), Y

PARTS = {
    "J1": _j(5, "spindle encoder", *PLUGS["J1"], ["+5V", "GND", "ENC_A", "ENC_B", "ENC_Z"]),
    "J2": _j(4, "lathe controller", *PLUGS["J2"], ["GND", "ENC_A", "ENC_B", "ENC_Z"]),
    "J3": _j(7, "Z drive", *PLUGS["J3"], ["ZA_P", "ZA_N", "ZB_P", "ZB_N", "ZZ_P", "ZZ_N", "GND"]),
    "J4": _j(10, "scanner", *PLUGS["J4"], ["+5V_S", "+5V_S", "GND", "GND", "SP_A", "SP_B", "SP_Z", "Z_A", "Z_B", "Z_Z"]),
    "J5": _j(2, "5.2 V supply", *PLUGS["J5"], ["+5V", "GND"]),
    "U1": _p("Interface:AM26LV32xD", "AM26LS32A", "Package_SO:SOIC-16_3.9x9.9mm_P1.27mm", "TI AM26LS32ACDR", (-16.5, 1.0, 90),
             {**{a: f"Z{x}_P" for (a, _, _), x in zip(RECV, ABZ)}, **{b: f"Z{x}_N" for (_, b, _), x in zip(RECV, ABZ)},
              **{y: f"RX_{x}" for (_, _, y), x in zip(RECV, ABZ)}, "4": "+5V", "12": "GND", "14": "+5V", "15": "GND", "8": "GND", "16": "+5V"}),
    "U2": _p("74xx:74HC14", "74HC14", "Package_SO:SOIC-14_3.9x8.7mm_P1.27mm", "TI SN74HC14DR", (4.0, 1.0, 90),
             {**{g[0]: f"ENC_{x}F" for g, x in zip(GATES, ABZ)}, **{p: f"INV_{x}" for g, x in zip(GATES, ABZ) for p in g[1:3]},
              **{g[3]: f"BUF_{x}" for g, x in zip(GATES, ABZ)}, "7": "GND", "14": "+5V"}),
    "F1": _p("Device:Polyfuse", "1.1 A", "Fuse:Fuse_1812_4532Metric", "Littelfuse 1812L110/33MR", (-24.0, -10.5, 180), {"1": "+5V_S", "2": "+5V"}),
    "D1": _p("Diode:SMAJ5.0A", "SMAJ5.0A", "Diode_SMD:D_SMA", "SMAJ5.0A", (17.0, -9.0, 0), {"1": "+5V", "2": "GND"}),
    "C1": _p("Device:C_Polarized", "100u", "Capacitor_SMD:CP_Elec_6.3x5.8", "100u 10 V, Panasonic EEEHA1A101AP", (25.5, -5.5, 0), {"1": "+5V", "2": "GND"}),
    "C5": _c("100n", (-26.5, 1.0, 90), "+5V"),
    "C6": _c("100n", (-6.0, 1.0, 90), "+5V"),
}
for i, x in enumerate(ABZ):
    PARTS |= {
        f"R{1 + i}": _r("2.2k", (15.5 + 2.5 * i, 9.0, 270), f"ENC_{x}", "+5V"),
        f"R{4 + i}": _r("1k", (2.0 + 2.5 * i, 9.0, 270), f"ENC_{x}", f"ENC_{x}F"),
        f"C{2 + i}": _c("100p", (12.0 + 2.5 * i, 3.0, 90), f"ENC_{x}F", "C0G 50 V"),
        f"R{7 + i}": _r("47R", (-6.0 + 2.5 * i, -9.5, 270), f"BUF_{x}", f"SP_{x}"),
        f"R{10 + i}": _r("120R", (-22.75 + 5.0 * i, 9.0, 0), f"Z{x}_P", f"Z{x}_N"),
        f"R{13 + i}": _r("47R", (1.5 + 2.5 * i, -9.5, 270), f"RX_{x}", f"Z_{x}"),
    }
NC = {"U1": ["13"]}
FED = ("+5V", "+5V_S", "GND")                 # nets that come through a plug or the fuse: a power flag in the schematic
WIDE = {"+5V": 0.8, "+5V_S": 1.0}

# ------------------------------------------------------------------ settings and numbers
Z_LEAD = 5.0                                  # mm per turn, SFU2005, motor coupled straight to it (IntuiLATHE)
Z_PULSES = 1250                               # C00.28 of the Z drive: pulses of A and of B per motor turn, default 2500
Z_MAX_RPM = 6000.0                            # the motor's top speed
SUPPLY = (5.15, 5.25)                         # set the supply to 5.2 V at J5
R_CORE, CHAIN_M, I_MAX, R_FUSE = 0.138, 2.0, 0.6, 0.21     # ohm/m of one 0.14 mm2 core (igus CF10, at most), m, A, ohm


def z_resolution():
    """mm per count: four counts per pulse."""
    return Z_LEAD / (4 * Z_PULSES)


def z_count_rate(rpm=Z_MAX_RPM):
    return rpm / 60 * 4 * Z_PULSES


def volts_at_scanner(v=SUPPLY[0], i=I_MAX):
    """5 V at the carrier board: fuse, then two cores each way."""
    return v - i * (R_FUSE + 2 * R_CORE * CHAIN_M / 2)


def low_at_scanner(v_ol=0.4, pull=2.2e3, v=SUPPLY[1]):
    """Highest low level at the scanner's input, against its pull-up."""
    i = (v - v_ol) / (pull + R_OUT + R_CORE * CHAIN_M)
    return v_ol + i * (R_OUT + R_CORE * CHAIN_M)


def encoder_delay(v_t=3.13 / 4.5, c_cable=300e-12):
    """Rise of the open-collector line to the highest threshold (s), 2 m of cable at 150 pF/m (assumed)."""
    return -math.log(1 - v_t) * (R_PULL * (c_cable + C_FILT) + R_SER * C_FILT)
