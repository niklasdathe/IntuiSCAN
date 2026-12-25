"""Carrier board of the electronics box (issue #160): the one source of the design.

One STM32F401 module reads the line sensor, counts spindle and Z, switches the LED and reads the thermometer. The board
adds what the module does not have: LED current source, input filters, plugs. No KiCad import here, so the tests
(sim/electronics/tests/test_carrier_board.py) run anywhere; sch.py and pcb.py turn this into KiCad files and
cad/gen/saddle_box.py takes sizes and positions.

Board frame: u to the right and v up, seen from the lid; origin at the board centre. In the box u runs towards -z of the
scanner head and v towards the face with the four glands (+y).

Sources (2026-12-23):
  [RM]   ST RM0368 rev. 4, STM32F401 reference manual: timers, trigger tables 43, 50, 54
  [DS]   ST STM32F401xB/xC datasheet: pins, 5 V tolerance, converter ENOB
  [WE]   WeAct MiniSTM32F4x1 V3.1, maker's schematic and outline drawing
  [LVC]  TI SN74LVC14A datasheet SCAS285: thresholds, 5.5 V inputs
  [OPA]  Microchip MCP6021/2/3/4 datasheet DS20001685: 10 MHz, 7 V/us, offset 0.5 mV
  [REF]  TI LM4040 datasheet SLOS456: 3.0 V shunt reference, 0.5 %, 82 uA to 15 mA; DBZ package: 1 cathode, 2 anode, 3 open
  [FET]  Infineon IRLR024N datasheet: threshold 1 to 2 V, 480 pF, 0.08 ohm at 5 V, 50 K/W on 1 inch2 of copper
  [JST]  JST PH series: 2 A with AWG 24, 6.0 mm header, 8.0 mm with the plug on
  [TP]   LAPP UNITRONIC FD CP (TP) plus product information PRO241: 60 pF/m, 0.65 uH/m, 7.5 x d moving, 4 x d fixed, 10 million bends
  [ECN]  USB cable ECN of the USB-IF: one-way delay below 26 ns whatever the length (section 7.1.16)
  [USB]  USB 2.0 specification table 5-9: 19 bulk packets of 64 bytes per 1 ms frame (unverified, from memory)
"""
from __future__ import annotations

import math

# ------------------------------------------------------------------ mechanics (mm)
BOARD_W, BOARD_H, BOARD_T = 90.0, 44.0, 1.6
HOLES = [(-41.5, 18.5), (41.5, 18.5), (-41.5, -18.5), (41.5, -18.5)]       # M3, 3.2 mm (ISO 273 fine series)
MODULE = dict(l=52.81, w=20.78, rows=15.24, pitch=2.54, first=1.40)        # [WE]: outline, first pin to the USB end
MODULE_AT = (-14.6, -11.1)                                                 # u of the first pins, v of the centre line
MODULE_LIFT, MODULE_T, MODULE_TOP = 2.5, 1.6, 3.3                          # pin header plastic, board, USB socket
PLUG_V = 6.0                                                               # pin row of all four plugs
PLUG_H = 8.0                                                               # header with plug, above the board [JST]
PLUGS = {"J2": (-36.0, 2), "J4": (-18.0, 4), "J1": (-6.8, 14), "J3": (24.3, 10)}      # u of pin 1, pins
PLUG_BODY = lambda n: (2.0 * (n - 1) + 3.9, 4.5)                                       # length, depth [JST]

# ------------------------------------------------------------------ circuit values
V_REF = 3.0
R_SENSE = 1.0
R_SET1, R_SET2 = 6.98e3, 1.0e3
R_FB, R_OFF, C_INT = 1.0e3, 100e3, 220e-12
R_MON1, R_MON2 = 10.0e3, 49.9e3
R_REF = 1.0e3
R_PULL, R_SER, C_FILT = 2.2e3, 1.0e3, 100e-12
R_VBUS1, R_VBUS2 = 10e3, 15e3
R_V5 = 10e3

R6, C6 = "Resistor_SMD:R_0603_1608Metric", "Capacitor_SMD:C_0603_1608Metric"


def _p(sym, val, fp, part, at, nets, block, note=""):
    return dict(sym=sym, value=val, fp=fp, part=part, at=at, nets=nets, block=block, note=note)


def _r(val, at, a, b, block, note=""):
    return _p("Device:R", val, R6, f"{val} 1 % 0603", at, {"1": a, "2": b}, block, note)


def _c(val, at, a, block, note="", kind="X7R 25 V", b="GND"):
    return _p("Device:C", val, C6, f"{val} {kind} 0603", at, {"1": a, "2": b}, block, note)


# module pads: row A from the USB end along the edge towards the plugs, row B along the other edge [WE]
ROW_A = ["5V", "G", "3V3", "PB10", "PB2", "PB1", "PB0", "PA7", "PA6", "PA5", "PA4", "PA3", "PA2", "PA1", "PA0", "NRST", "PC15", "PC14", "PC13", "VBAT"]
ROW_B = ["PB12", "PB13", "PB14", "PB15", "PA8", "PA9", "PA10", "PA11", "PA12", "PA15", "PB3", "PB4", "PB5", "PB6", "PB7", "PB8", "PB9", "5V", "G", "3V3"]
MODULE_PADS = {**{f"A{i + 1}": n for i, n in enumerate(ROW_A)}, **{f"B{i + 1}": n for i, n in enumerate(ROW_B)}}

# what each used pin does: net, peripheral signal, alternate function (None: analogue or plain)
PINS = {
    "PA0": ("OS_GAIN", "ADC1_IN0", None, "line sensor, amplified output"),
    "PA1": ("OS_BUF", "ADC1_IN1", None, "line sensor, unity output, for a first test"),
    "PA2": ("ICG", "TIM2_CH3", 1, "line sensor frame pulse"),
    "PA3": ("SH", "TIM2_CH4", 1, "line sensor shutter pulse"),
    "PA6": ("FM", "TIM3_CH1", 2, "line sensor clock, 2 MHz"),
    "PA15": ("LED_OFF", "TIM2_CH1", 1, "strobe, high = LED off; high after reset (JTDI pull-up)"),
    "PA8": ("SP_A", "TIM1_CH1", 1, "spindle encoder A"),
    "PA9": ("SP_B", "TIM1_CH2", 1, "spindle encoder B"),
    "PA10": ("SP_Z", "TIM1_CH3", 1, "spindle index, captures the count in hardware"),
    "PB6": ("Z_A", "TIM4_CH1", 2, "Z signal A"),
    "PB7": ("Z_B", "TIM4_CH2", 2, "Z signal B"),
    "PB8": ("Z_Z", "TIM4_CH3", 2, "Z index, captures the count in hardware"),
    "PA11": ("USB_DM", "USB_OTG_FS_DM", 10, "USB"),
    "PA12": ("USB_DP", "USB_OTG_FS_DP", 10, "USB"),
    "PB10": ("SCL", "I2C2_SCL", 4, "thermometer"),
    "PB3": ("SDA", "I2C2_SDA", 9, "thermometer"),
    "PB0": ("LED_MON", "ADC1_IN8", None, "LED current, 5.99 V/A"),
    "PB1": ("V5_MON", "ADC1_IN9", None, "half the 5 V at the end of the chain cable"),
    "PB12": ("VBUS_S", None, None, "USB host present"),
}
SUPPLY = {"5V": "+5V", "G": "GND", "3V3": "+3V3"}
_u1 = {k: (PINS[n][0] if n in PINS else SUPPLY.get(n)) for k, n in MODULE_PADS.items()}

IN = ["SP_A", "SP_B", "SP_Z", "Z_A", "Z_B", "Z_Z"]
GATES = [("1", "2"), ("3", "4"), ("5", "6"), ("13", "12"), ("11", "10"), ("9", "8")]            # 74LVC14 input, output for each of IN
COL = [28.6 + 1.74 * i for i in range(6)]

# at = (u, v, rotation in degrees counter-clockwise as seen from the lid)
PARTS = {
    "U1": _p("carrier_board:BLACKPILL", "Black Pill F401", "carrier_board:BlackPill", "WeAct MiniSTM32F401CCU6 V3.1", (*MODULE_AT, 0),
             {k: v for k, v in _u1.items() if v}, "mcu"),
    "J1": _p("Connector_Generic:Conn_01x14", "sensor board + TMP117", "Connector_JST:JST_PH_B14B-PH-K_1x14_P2.00mm_Vertical", "JST B14B-PH-K-S",
             (PLUGS["J1"][0], PLUG_V, 0),
             {"1": "+5V", "2": "GND", "3": "ICG_C", "4": "FM_C", "5": "SH_C", "6": "GND", "7": "OS_BUF", "8": "OS_GAIN", "9": "+3V3", "10": "GND",
              "11": "SDA", "12": "SCL", "13": "GND", "14": "GND"}, "plug", "cores 1 to 14 of docs/electronics/sensor-board.md"),
    "J2": _p("Connector_Generic:Conn_01x02", "LED", "Connector_JST:JST_PH_B2B-PH-K_1x02_P2.00mm_Vertical", "JST B2B-PH-K-S",
             (PLUGS["J2"][0], PLUG_V, 0), {"1": "LED_K", "2": "+5V"}, "plug"),
    "J3": _p("Connector_Generic:Conn_01x10", "5 V, spindle, Z", "Connector_JST:JST_PH_B10B-PH-K_1x10_P2.00mm_Vertical", "JST B10B-PH-K-S",
             (PLUGS["J3"][0], PLUG_V, 0), {"1": "+5V", "2": "+5V", "3": "GND", "4": "GND", **{str(5 + i): n + "_C" for i, n in enumerate(IN)}}, "plug"),
    "J4": _p("Connector_Generic:Conn_01x04", "USB", "Connector_JST:JST_PH_B4B-PH-K_1x04_P2.00mm_Vertical", "JST B4B-PH-K-S",
             (PLUGS["J4"][0], PLUG_V, 0), {"1": "VBUS", "2": "USB_DM", "3": "USB_DP", "4": "GND"}, "plug"),
    # 5 V in, supply of the LED driver
    "D2": _p("Diode:SMAJ5.0A", "SMAJ5.0A", "Diode_SMD:D_SMA", "SMAJ5.0A", (11.6, 11.4, 180), {"1": "+5V", "2": "GND"}, "pwr", "clamps wrong or spiky supplies at 9.2 V"),
    "C1": _p("Device:C_Polarized", "100u", "Capacitor_SMD:CP_Elec_6.3x5.8", "100u 10 V, Panasonic EEEHA1A101AP", (10.4, 17.2, 180), {"1": "+5V", "2": "GND"}, "pwr"),
    "C2": _p("Device:C", "10u", "Capacitor_SMD:C_0805_2012Metric", "10u X7R 10 V 0805", (-14.2, 1.1, 180), {"1": "+5V", "2": "GND"}, "pwr"),
    "FB1": _p("Device:FerriteBead", "600R@100MHz", "Inductor_SMD:L_0603_1608Metric", "ferrite bead 600 ohm at 100 MHz, 0603", (-21.8, 1.1, 180), {"1": "+5V", "2": "+5VA"}, "led"),
    "C3": _p("Device:C", "10u", "Capacitor_SMD:C_0805_2012Metric", "10u X7R 10 V 0805", (-21.8, -0.9, 0), {"1": "+5VA", "2": "GND"}, "led"),
    "C4": _c("100n", (-21.8, -2.9, 0), "+5VA", "led"),
    "R1": _r("10k", (-1.9, 1.2, 90), "+5V", "V5_MON", "mon"),
    "R2": _r("10k", (-3.5, 1.2, 270), "V5_MON", "GND", "mon"),
    "C5": _c("100n", (-5.1, 1.2, 270), "V5_MON", "mon"),
    # line sensor
    "R3": _r("47R", (15.9, 1.2, 270), "ICG_C", "ICG", "ccd"),
    "R4": _r("47R", (13.3, 1.2, 270), "SH_C", "SH", "ccd"),
    "R5": _r("47R", (5.7, 1.2, 270), "FM_C", "FM", "ccd"),
    "C6": _c("100p", (21.0, 1.2, 90), "OS_GAIN", "ccd", "holds the converter's sampling charge", "C0G 50 V"),
    "R6": _r("4.7k", (-8.6, 1.2, 90), "+3V3", "SCL", "ccd"),
    "R7": _r("4.7k", (-6.8, 11.0, 90), "+3V3", "SDA", "ccd"),
    # USB
    "U3": _p("Power_Protection:USBLC6-2SC6", "USBLC6-2SC6", "Package_TO_SOT_SMD:SOT-23-6", "ST USBLC6-2SC6", (-14.0, 11.5, 90),
             {"1": "USB_DM", "2": "GND", "3": "USB_DP", "4": "USB_DP", "5": "VBUS", "6": "USB_DM"}, "usb"),
    "R8": _r("10k", (-14.0, 15.0, 0), "VBUS", "VBUS_S", "usb"),
    "R9": _r("15k", (-14.0, 16.8, 180), "VBUS_S", "GND", "usb"),
    # encoder inputs
    "U2": _p("74xx:74HC14", "74LVC14A", "Package_SO:TSSOP-14_4.4x5mm_P0.65mm", "TI SN74LVC14APWR", (21.8, 14.2, 0),
             {**{a: n + "_F" for (a, _), n in zip(GATES, IN)}, **{b: n for (_, b), n in zip(GATES, IN)}, "7": "GND", "14": "+3V3"}, "enc"),
    "C7": _c("100n", (21.8, 18.8, 0), "+3V3", "enc"),
    **{f"R{10 + i}": _r("2.2k", (PLUGS["J3"][0] + 8 + 2 * i, 1.2, 270), n + "_C", "+5V", "enc") for i, n in enumerate(IN)},
    **{f"R{16 + i}": _r("1k", (COL[i], 10.9, 90), n + "_C", n + "_F", "enc") for i, n in enumerate(IN)},
    **{f"C{8 + i}": _c("100p", (COL[i], 17.0, 90), n + "_F", "enc", kind="C0G 50 V") for i, n in enumerate(IN)},
    # LED current source
    "Q1": _p("Transistor_FET:IRLZ44N", "IRLR024N", "Package_TO_SOT_SMD:TO-252-2", "Infineon IRLR024NTRPBF", (-28.5, 15.7, 90), {"1": "GATE", "2": "LED_K", "3": "SENSE"}, "led", "the library symbol of its TO-220 sister, same pins"),
    "R22": _p("Device:R", "1R", "Resistor_SMD:R_1206_3216Metric", "1R 1 % 0.25 W 1206", (-26.0, 6.4, 0), {"1": "SENSE", "2": "GND"}, "led"),
    "U4": _p("Amplifier_Operational:MCP6022", "MCP6022", "Package_SO:SOIC-8_3.9x4.9mm_P1.27mm", "Microchip MCP6022T-I/SN", (-29.0, -5.5, 0),
             {"1": "DRV", "2": "INV", "3": "SET", "4": "GND", "5": "SENSE", "6": "MINV", "7": "MON", "8": "+5VA"}, "led"),
    "R23": _r("100R", (-34.8, 1.1, 0), "DRV", "GATE", "led"),
    "R24": _r("100k", (-31.0, 1.1, 0), "GATE", "GND", "led"),
    "C14": _c("220p", (-35.2, -1.0, 0), "DRV", "led", "integrator, sets the speed", "C0G 50 V", "INV"),
    "R25": _r("1k", (-35.2, -2.8, 0), "SENSE", "INV", "led"),
    "R26": _r("100k", (-35.2, -4.6, 0), "VREF3", "INV", "led", "lifts the feedback 30 mV: LED fully off when SET is low"),
    "R27": _r("6.98k", (-35.2, -6.4, 0), "VREF3", "SET", "led"),
    "R28": _r("1k", (-35.2, -8.2, 180), "SET", "GND", "led"),
    "Q2": _p("Transistor_FET:BSS138", "BSS138", "Package_TO_SOT_SMD:SOT-23", "BSS138", (-35.2, -11.3, 0), {"1": "LED_OFF", "2": "GND", "3": "SET"}, "led"),
    "R29": _r("10k", (-35.2, -14.4, 0), "+3V3", "LED_OFF", "led", "LED stays off until the firmware runs"),
    "D1": _p("Reference_Voltage:LM4040DBZ-3", "LM4040-3.0", "Package_TO_SOT_SMD:SOT-23", "TI LM4040C30IDBZR (SOT-23)", (-29.0, -11.3, 180), {"1": "VREF3", "2": "GND"}, "led"),
    "R30": _r("1k", (-29.0, -14.4, 0), "+5VA", "VREF3", "led"),
    "C15": _c("1u", (-29.0, -16.2, 180), "VREF3", "led"),
    "R31": _r("10k", (-21.8, -6.4, 180), "MINV", "GND", "mon"),
    "R32": _r("49.9k", (-21.8, -8.2, 0), "MINV", "MON", "mon"),
    "R33": _r("1k", (-21.8, -10.0, 0), "MON", "LED_MON", "mon"),
    "C16": _c("1n", (0.6, 1.2, 90), "LED_MON", "mon"),
}
NC = {"D1": ["3"], "U1": [k for k, v in _u1.items() if not v]}
POWER_NETS = ("+5V", "GND", "+5VA")               # get a power flag in the schematic: fed through plugs or the bead
WIDE = {"+5V": 0.8, "LED_K": 1.0, "SENSE": 0.6, "+5VA": 0.4, "VBUS": 0.4}
COOL = ((-37.9, 21.6), (-18.5, 12.4))             # copper of LED_K around Q1, both sides: opposite corners


def module_pad(k):
    """(u, v) of a module pad such as A15."""
    u0, v0 = MODULE_AT
    return u0 + MODULE["pitch"] * (int(k[1:]) - 1), v0 + (0.5 if k[0] == "A" else -0.5) * MODULE["rows"]


# ------------------------------------------------------------------ one controller: rates
FRAME_HZ, PIXELS = 125.0, 3694


def usb_load(bits=16, aux=72):
    """Share of the largest bulk rate at full speed: 19 packets of 64 bytes per 1 ms frame [USB]."""
    return FRAME_HZ * (PIXELS * bits / 8 + aux) / (19 * 64 * 1000)


# USB cable in the chain (issue #178): a chain-rated data cable with one twisted pair for D-/D+. VBUS and ground of the USB plug
# run on the two spare cores of the supply cable, so that both cables bear the 38 mm bend of the lathe's chain (issue #197).
# LAPP does not sell it as a USB cable; its impedance is calculated here from the maker's capacitance and inductance [TP].
USB_CABLE = dict(name="LAPP UNITRONIC FD CP (TP) plus 1 x 2 x 0.25 (0030962)", d=4.7, c=60e-12, l=0.65e-6, length=2.0, bend_moving=7.5, bend_fixed=4.0)
USB_CORES = {"white": "USB_DM", "brown": "USB_DP"}                                            # DIN 47100: pair 1
# Supply cable: igus chainflex CF10.01.12, 12 x 0.14 mm2, shielded, 7.5 mm at most, 5 x d in the chain, 3 x d fixed, 138 ohm/km (catalogue EU2024,
# data sheets 09/2018 and 08/2022). Its colours after DIN 47100: the first ten are pins 1 to 10 of J3, the last two go to J4
SUPPLY_CABLE = dict(name="igus chainflex CF10.01.12, 12 x 0.14", d=7.5, length=2.0, bend_moving=5.0, bend_fixed=3.0, ohm_m=0.138)
SUPPLY_CORES = ("white", "brown", "green", "yellow", "grey", "pink", "blue", "red", "black", "violet")
SUPPLY_TO_J4 = {"grey-pink": "VBUS", "red-blue": "GND"}
CHAIN_BEND = 38.0                                                                            # igus E2.15.20.038.0 in IntuiLATHE params/coolant.yaml
USB_Z0 = 90.0


def usb_line(k=USB_CABLE):
    """(impedance in ohm, one-way delay in s, overshoot of the first edge) of a loss-free line driven from a matched 90 ohm source."""
    z = math.sqrt(k["l"] / k["c"])
    return z, k["length"] * math.sqrt(k["l"] * k["c"]), 2 * z / (z + USB_Z0) - 1


def supply_drop(amps=0.6, k=SUPPLY_CABLE):
    """Volts lost in the supply cable, two cores each way."""
    return amps * k["length"] * k["ohm_m"] * (1 / 2 + 1 / 2)


def counts_per_frame(rpm=6000.0, cpr=2400, v_z=1.0, res=1e-6):
    """Most counts between two readings of the 16-bit counters: spindle, Z at v_z m/s and res m per count."""
    return rpm / 60 * cpr / FRAME_HZ, v_z / res / FRAME_HZ


def input_delay(v_cc=5.0, v_t=2.0, c_cable=450e-12):
    """Rise of an open-collector input to the switching level (s): pull-up against 3 m of cable, then the filter."""
    k = -math.log(1 - v_t / v_cc)
    return k * (R_PULL * (c_cable + C_FILT) + R_SER * C_FILT)


# ------------------------------------------------------------------ LED current source
def led_current(dv_ref=0.0, off=False, r_on=5.0):
    """Current (A). The feedback is V_s * R_OFF/(R_OFF + R_FB) + V_ref * R_FB/(R_OFF + R_FB)."""
    v = V_REF * (1 + dv_ref)
    set_ = v * R_SET2 / (R_SET1 + R_SET2) if not off else v * r_on / (R_SET1 + r_on)
    return max(0.0, (set_ * (R_OFF + R_FB) - v * R_FB) / R_OFF / R_SENSE)


def off_margin(r_on=5.0, v_os=0.5e-3):
    """How far the feedback stays above the set point with the LED switched off (V); must be positive."""
    return V_REF * R_FB / (R_OFF + R_FB) - V_REF * r_on / (R_SET1 + r_on) - v_os


def settle_us(gm=1.0, v_gate=2.5, parts_in=1000):
    """Upper estimate (us) from LED off to 1/parts_in of the final current: the integrator walks the gate up, then settles."""
    i = led_current() / R_FB
    k = gm * R_SENSE / (1 + gm * R_SENSE)
    return (v_gate * C_INT / i + R_FB * C_INT / k * math.log(parts_in)) * 1e6


def monitor_gain():
    return R_SENSE * (1 + R_MON2 / R_MON1)


def drop_left(v5=4.75, v_led=4.0, r_ds=0.08):
    """Voltage left over the MOSFET beyond its on-resistance with the highest LED voltage."""
    i = led_current()
    return v5 - v_led - i * R_SENSE - i * r_ds


def mosfet_watts(v5=5.0, v_led=2.8):
    i = led_current()
    return i * (v5 - v_led - i * R_SENSE)
