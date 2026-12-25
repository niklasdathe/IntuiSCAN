"""Carrier board (issue #160): pins, inputs, LED current source, rates, board file and fit. No KiCad needed."""
import importlib.util
import math
import os
import re
import sys

import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
CD = os.path.join(ROOT, "electronics", "carrier_board")


def _load(name, folder):
    spec = importlib.util.spec_from_file_location(name, os.path.join(ROOT, "electronics", folder, "design.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


D = _load("carrier_board_design", "carrier_board")
SB = _load("sensor_board_design", "sensor_board")
sys.path.insert(0, os.path.join(ROOT, "electronics", "sensor_board"))
import sx                                  # noqa: E402

# Reference: ST STM32F401xB/xC datasheet, table "Alternate function mapping", and ADC1 inputs in the pin table.
ST_AF = {("PA2", "TIM2_CH3"): 1, ("PA3", "TIM2_CH4"): 1, ("PA15", "TIM2_CH1"): 1, ("PA6", "TIM3_CH1"): 2, ("PA8", "TIM1_CH1"): 1,
         ("PA9", "TIM1_CH2"): 1, ("PA10", "TIM1_CH3"): 1, ("PB6", "TIM4_CH1"): 2, ("PB7", "TIM4_CH2"): 2, ("PB8", "TIM4_CH3"): 2,
         ("PA11", "USB_OTG_FS_DM"): 10, ("PA12", "USB_OTG_FS_DP"): 10, ("PB10", "I2C2_SCL"): 4, ("PB3", "I2C2_SDA"): 9}
ST_ADC = {("PA0", "ADC1_IN0"), ("PA1", "ADC1_IN1"), ("PB0", "ADC1_IN8"), ("PB1", "ADC1_IN9")}


def test_every_signal_exists_on_its_pin():
    # Reference: ST_AF and ST_ADC above.
    used = {(p, sig): af for p, (_, sig, af, _) in D.PINS.items() if sig}
    assert {k: v for k, v in used.items() if v is not None} == ST_AF
    assert {k for k, v in used.items() if v is None} == ST_ADC
    assert set(D.PINS) <= set(D.ROW_A) | set(D.ROW_B)


def test_both_counters_are_latched_by_the_timer_that_makes_the_exposure():
    # Reference: ST RM0368 rev. 4: encoder mode uses CH1 and CH2 of one timer (section 12.3.16); table 50: TIM1's ITR1 is
    # TIM2_TRGO; table 54: TIM4's ITR1 is TIM2_TRGO. So encoders sit on TIM1 and TIM4, shutter and strobe on TIM2.
    sig = {n: s for n, s, *_ in D.PINS.values()}
    for axis, tim in (("SP", "TIM1"), ("Z", "TIM4")):
        assert [sig[f"{axis}_{c}"] for c in "ABZ"] == [f"{tim}_CH{i}" for i in (1, 2, 3)]
    assert {sig[n][:4] for n in ("ICG", "SH", "LED_OFF")} == {"TIM2"} and sig["FM"].startswith("TIM3")


def test_module_footprint_is_the_makers():
    # Reference: WeAct MiniF4x1Cx V3.1 outline drawing: 52.81 x 20.78 mm, two rows of 20 pins, 2.54 mm pitch, 15.24 mm apart.
    a1, a20, b1 = D.module_pad("A1"), D.module_pad("A20"), D.module_pad("B1")
    assert a20[0] - a1[0] == pytest.approx(19 * 2.54) and a1[1] - b1[1] == pytest.approx(15.24)
    assert (D.MODULE["l"], D.MODULE["w"]) == (52.81, 20.78) and len(D.ROW_A) == len(D.ROW_B) == 20


def test_sensor_plug_matches_the_sensor_board():
    # Reference: the other end of the cable, electronics/sensor_board/design.py, pin for pin.
    here = {k: v.replace("_C", "") for k, v in D.PARTS["J1"]["nets"].items()}
    there = {k: v.replace("_IN", "") for k, v in SB.PARTS["J1"]["nets"].items() if k != "MP"}
    assert {k: here[k] for k in there} == there
    names = {n: p for p, (n, *_) in D.PINS.items()}
    assert (names["ICG"], names["SH"], names["FM"], names["OS_GAIN"]) == ("PA2", "PA3", "PA6", "PA0")        # Rossel's pin map


def test_encoder_inputs_read_an_open_collector():
    # Reference: Omron E6B2-CWZ6C datasheet: NPN open collector, sinks at most 35 mA, 100 kHz at most;
    # closed form for the RC rise to the highest switching level of the SN74LVC14A, 2.0 V.
    assert 5.25 / D.R_PULL < 0.035
    quarter = 1 / 100e3 / 4
    assert D.input_delay() < quarter
    tau = D.R_PULL * (450e-12 + D.C_FILT) + D.R_SER * D.C_FILT
    assert D.input_delay() == pytest.approx(tau * math.log(5 / 3))


def test_counters_do_not_overrun_between_frames():
    # Reference: closed form. 16-bit counter, half range 32767; the difference between two readings must stay below it.
    sp, z = D.counts_per_frame()
    assert sp == pytest.approx(100 * 2400 / 125) and z == pytest.approx(1e6 / 125)
    assert max(sp, z) < 32767


def test_usb_load():
    # Reference: USB 2.0 specification table 5-9 (unverified): 19 x 64 bytes per ms. Line: 3694 values (Rossel firmware page).
    assert D.usb_load() == pytest.approx((3694 * 2 + 72) * 125 / 1.216e6)
    assert D.usb_load(12) < D.usb_load() < 0.8


def test_usb_over_the_chain_cable():
    # Reference: lossless line, Z = sqrt(L/C) and t = l sqrt(LC), by hand with LAPP's 0.65 uH/m and 60 pF/m: 104.1 ohm, 6.245 ns/m.
    # Limit: USB-IF cable ECN, section 7.1.16: one-way delay below 26 ns. Source matched to 90 ohm: first edge 2 Z / (Z + 90) = 1.073.
    z, t, over = D.usb_line()
    assert z == pytest.approx(104.1, abs=0.1) and t == pytest.approx(2 * 6.245e-9, rel=1e-3)
    assert t < 26e-9 and over == pytest.approx(0.0726, abs=1e-3)
    # Every pin of J4 has one core, and the supply cable's ten others are J3; DIN 47100 has no colour twice.
    assert sorted([*D.USB_CORES.values(), *D.SUPPLY_TO_J4.values()]) == sorted(D.PARTS["J4"]["nets"].values())
    assert len(D.SUPPLY_CORES) == len(D.PARTS["J3"]["nets"]) == 10 and len({*D.SUPPLY_CORES, *D.SUPPLY_TO_J4}) == 12


def test_supply_drop_in_the_chain_cable():
    # Reference: Ohm's law by hand, igus 138 ohm/km at most: 2 m, two cores each way: 0.276 ohm, 0.166 V at 0.6 A.
    assert D.supply_drop() == pytest.approx(0.1656)


def test_led_current_source():
    # Reference: Kirchhoff on the set-point and feedback dividers, solved by hand: set point 3 V x 1/7.98 = 0.37594 V;
    # (0.37594 x 101 - 3) / 100 = 0.34970 A. Luminus SST-10-G: 2.8 to 4.0 V at 350 mA. Microchip DS20001685: offset 0.5 mV at most.
    # Infineon IRLR024N: 0.08 ohm at 5 V, 50 K/W on 1 inch2 of copper.
    assert D.led_current() == pytest.approx(0.34970, abs=2e-5)
    assert D.led_current(off=True) == 0.0 and D.off_margin() > 10 * 0.5e-3
    assert D.drop_left() > 0
    assert D.led_current() * D.monitor_gain() < 3.3
    assert D.mosfet_watts() == pytest.approx(0.3497 * (5 - 2.8 - 0.3497), abs=1e-3) and D.mosfet_watts() * 50 < 60
    assert D.led_current() ** 2 * D.R_SENSE < 0.25 / 2
    assert D.settle_us() < 20                      # the shortest strobe in docs/electronics/design.md section 5


def test_led_is_off_until_the_firmware_runs():
    # Reference: BSS138 is an N-channel MOSFET: gate high pulls the set point to ground.
    n = D.PARTS
    assert n["R29"]["nets"] == {"1": "+3V3", "2": "LED_OFF"} and n["Q2"]["nets"] == {"1": "LED_OFF", "2": "GND", "3": "SET"}


def test_board_file_matches_the_design():
    # Reference: the design table (regression of generated files); KiCad's own rule checks are in fab/*.rpt.
    with open(os.path.join(CD, "carrier_board.kicad_pcb"), encoding="utf8") as f:
        b = sx.load(f.read())
    got = {}
    for f in sx.find(b, "footprint"):
        ref = next(str(p[2]) for p in sx.find(f, "property") if p[1] == "Reference")
        for p in sx.find(f, "pad"):
            n = sx.find(p, "net")
            got[(ref, str(p[1]))] = str(n[0][-1]).lstrip("/") if n else ""
    for ref, p in D.PARTS.items():
        for pin, net in p["nets"].items():
            assert got[(ref, pin)] == net, (ref, pin)
    for rpt, want in (("erc.rpt", ["ERC messages: 0"]), ("drc.rpt", ["Found 0 DRC violations", "Found 0 unconnected pads"])):
        with open(os.path.join(CD, "fab", rpt), encoding="utf8") as f:
            t = f.read()
        assert all(re.search(w, t) for w in want)


def test_board_fits_the_box():
    # Reference: Hammond 1550Z106: largest board 107.07 x 57.07 mm, inside length 108.22 mm; lid screws' bosses in the corners
    # (size assumed). SolidCraft's overlap check of the full model is in cad/reports/saddle_box.json.
    sys.path[:0] = [ROOT, os.path.join(ROOT, "cad", "gen")]
    import json
    import saddle_box as S
    assert D.BOARD_W <= 107.07 and D.BOARD_H <= 57.07
    (_, y0, z0), (ya, yb) = S.layout()["board"], S.layout()["y"]
    assert ya < y0 and y0 + D.BOARD_H < yb       # moves with the box
    assert z0 >= S.Z0 + S.BOSS and z0 + D.BOARD_W <= S.Z0 + S.LEN - S.BOSS
    with open(os.path.join(ROOT, "cad", "reports", "saddle_box.json")) as f:
        assert json.load(f)["overlaps"] == []
