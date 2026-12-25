"""The real firmware file on a simulated STM32F401 with sensor, LED, encoders, thermometer and USB (issue #177).

Build it first: cd firmware && cargo build --release. The last tests also need the command-line program (cargo build --release).
What this cannot show is listed in docs/electronics/firmware.md.
"""
import importlib.util
import json
import os
import re
import subprocess
import threading

import pytest

pytest.importorskip("unicorn")
pytest.importorskip("elftools")

from sim.firmware import bench as B                                 # noqa: E402
from sim.firmware.mcu import MS, Axis, Machine, Reset                   # noqa: E402
from sim.firmware.usb_host import UsbHost                           # noqa: E402
from sim.firmware.world import DARK, World                          # noqa: E402

if not os.path.exists(B.ELF):
    if os.environ.get("CI"):
        raise FileNotFoundError(B.ELF)
    pytest.skip("firmware not built", allow_module_level=True)
CLI = os.path.join(B.ROOT, "target", "release", "intuiscan")


def moving(**k):
    """1500 r/min with 2400 counts per turn, Z at 20 mm/s and 1 um per count, a part edge that moves with every flash."""
    return World(spindle=Axis(700, 60_000, 2400), z=Axis(0, 20_000, 50_000), edge=lambda f: 500 + 37 * f % 3000, **k)


def apart(x, y):
    """Counts between two angles, the short way round."""
    return min((x - y) % 2400, (y - x) % 2400)


def check_frames(b, frames, first_flash=1, tolerance=1):
    """Every frame holds the light of its own flash and the positions at the middle of that flash."""
    w, m = b.world, b.m
    assert frames
    for p in frames:
        k = first_flash + p["frame"]
        w.charge = (b.exposure, k + 1)
        assert p["pixels"] == [w.element(n) for n in range(3694)], f"pixels of frame {p['frame']}"
        t = w.flash_mid[k]
        assert abs(p["spindle"] - (w.spindle.position(t) - m.tim1.base)) <= tolerance
        assert abs(p["z"] - (w.z.position(t) - m.tim4.base)) <= tolerance
        if p["flags"] & 1:
            # The angle since the index: the encoder's position at the index is a multiple of 2400.
            angle = (p["spindle"] - p["index"]) % 2400
            assert apart(angle, w.spindle.position(t)) <= tolerance


def record(world, ms, flags=B.LED, buffer=4000, buffers=1, exposure=200):
    b = B.Bench(world).boot()
    b.exposure = exposure
    b.send(B.START, flags, buffer, buffers, exposure)
    b.m.run(ms)
    return b


def test_clocks_and_pins():
    # Reference: carrier-board.md pin table (electronics/carrier_board/design.py, checked against ST's datasheet there);
    # RM0368 section 6.2: USB needs 48 MHz; F401 datasheet: APB1 at most 42 MHz, everything else 84 MHz.
    spec = importlib.util.spec_from_file_location("d", os.path.join(B.ROOT, "electronics", "carrier_board", "design.py"))
    d = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(d)
    b = record(moving(), 5)
    assert b.m.rcc.clocks() == (84, 48, 42, 84)
    for pin, (net, signal, af, _) in d.PINS.items():
        g, n = b.m.gpio[pin[1]], int(pin[2:])
        if net in ("SCL", "SDA"):                                  # the I2C bus is made by software: open drain
            assert g.mode(n) == 1 and g.r[0x04] >> n & 1, pin
        elif af is not None:
            assert (g.mode(n), g.af(n)) == (2, af), pin
        else:
            assert g.mode(n) == (3 if signal else 0), pin


def test_enumerates_as_a_serial_port():
    # Reference: USB 2.0 chapter 9 and the CDC class: configuration with a communication and a data interface.
    b = B.Bench().boot()
    d, c = b.usb.descriptors["device"], b.usb.descriptors["config"]
    assert d[4] == 2 and int.from_bytes(c[2:4], "little") == len(c) and c[4] == 2
    assert b.usb.descriptors["product"][2:].decode("utf-16le") == "IntuiSCAN scanner"
    assert b.packets() == []


@pytest.mark.parametrize("buffer,buffers,exposure,flags", [
    (4000, 1, 200, B.LED),               # normal use, 125 frames per second
    (4000, 1, 592, B.LED),               # longest flash at that rate
    (3703 + 10, 1, 20, B.LED),           # shortest frame, 134.7 per second
    (4253, 1, 1100, B.LED),              # longest flash the simulation of the optics asks for
    (4100, 2, 300, B.LED),               # two buffers per frame
    (3800, 5, 8000, B.LED),              # a very long flash
])
def test_frames_hold_their_own_flash_angle_and_z(buffer, buffers, exposure, flags):
    # Reference: closed form: positions at the true middle of the flash as the simulated LED saw it; pixel values from the
    # sensor model; timing rules of the TCD1304DG as kept by sim/firmware/world.py; 0.350 A x 5.99 V/A.
    ms = buffer * buffers / 500
    b = record(moving(), 9 * ms + 5, flags, buffer, buffers, exposure)
    status, *rest = b.packets()
    assert status["error"] == 0 and status["running"] == 1 and status["exposure_us"] == exposure
    frames = [p for p in rest if "frame" in p]
    assert [p["frame"] for p in frames] == list(range(len(frames))) and len(frames) >= 6
    check_frames(b, frames)
    assert b.world.broken == [] and b.m.adc.lost == 0
    for p in frames[1:]:
        assert p["led"] == 2600 and p["v5"] == 3103 and p["temp"] == 22.125 * 128 and p["flags"] & 4
    log = [t for t, name, v in b.world.log if name == "led" and v]
    assert {y - x for x, y in zip(log, log[1:])} == {buffer * buffers * 168}


def test_dark_frames_and_the_unity_input():
    # Reference: raw-v1 `kind: dark` is recorded with the LED off; carrier-board.md: PA1 falls with light.
    b = record(moving(), 60, flags=0)
    assert b.world.flashes == 0 and b.world.broken == []
    for p in b.frames():
        assert max(p["pixels"]) <= DARK + 6 and p["led"] < 100 and not p["flags"] & 4
    b = record(moving(), 60, flags=B.LED | B.UNITY)
    px = b.frames()[2]["pixels"]
    assert px[40] < px[3600]


def test_a_long_run():
    # Reference: closed form over 1.3 s at 6000 r/min and 0.5 m/s: no frame lost, 16-bit counters wrapped many times
    # without a slip.
    b = record(World(spindle=Axis(700, 240_000, 2400), z=Axis(0, 500_000), edge=lambda f: 500 + 37 * f % 3000), 1300)
    f = b.frames()
    assert f[-1]["spindle"] > 4 * 65536 and f[-1]["z"] > 8 * 65536
    assert len(f) > 155 and f[-1]["dropped"] == 0 and b.world.broken == []
    check_frames(b, f[::29])
    index = sorted({p["index"] for p in f if p["flags"] & 1})
    assert all((y - x) % 2400 in (0, 1, 2399) for x, y in zip(index, index[1:]))
    assert b.world.thermometer.reads >= 2
    share = b.m.busy_ticks / b.m.now
    print(f"processor busy {share:.0%} (estimate)")
    assert share < 0.6
    # Reference: RM0368 section 15: 32 kHz / 32 and 1001 counts are about 1 s. The model restarts the machine when nobody
    # feeds the watchdog in that time, so reaching this line shows that it was fed.
    assert b.m.iwdg.fed is not None and b.m.iwdg.r[4] == 3 and b.m.iwdg.r[8] == 1000


def test_a_computer_that_stops_reading_costs_frames_not_order():
    # Reference: scan-stream-v1.md: lost frames show as gaps in `frame` and are counted in `dropped`.
    b = record(moving(), 60)
    b.usb.reading = False
    b.m.run(200)
    b.usb.resume()
    b.m.run(100)
    f = b.frames()
    gaps = f[-1]["frame"] + 1 - len(f)
    assert 15 < gaps < 26 and f[-1]["dropped"] == gaps
    check_frames(b, f)
    assert b.world.broken == []


def test_link_test_and_its_estimated_rate():
    # Reference: scan-stream-v1.md, test pattern 1021 i + frame modulo 4096. The rate is an estimate (bus times assumed in
    # usb_host.py); the measurement on hardware is `intuiscan linktest`.
    b = B.Bench().boot()
    b.send(B.LINK_TEST)
    b.m.run(200)
    f = b.frames()
    assert all(p["flags"] == 8 and p["pixels"] == [(1021 * i + p["frame"]) % 4096 for i in range(3694)] for p in f)
    assert [p["frame"] for p in f] == list(range(len(f)))
    (t0, n0), (t1, n1) = b.usb.arrivals[10], b.usb.arrivals[-1]
    rate = (n1 - n0) / ((t1 - t0) / 84e6) / 5588
    print(f"estimated {rate:.0f} frames per second")
    assert rate > 125 * 1.2
    assert b.world.flashes == 0


def test_refused_commands():
    # Reference: scan-stream-v1.md, error codes 1 and 2. Foreign bytes (a modem program's "AT") get no answer.
    b = B.Bench().boot()
    b.usb.send(b"AT+GMM\r")
    b.m.run(5)
    assert b.packets() == []
    bad = bytearray(B.command(B.START, B.LED, 4000, 1, 200))
    bad[12] ^= 1
    b.usb.send(bytes(bad))
    b.m.run(5)
    b.send(B.START, B.LED, 4000, 1, 596)                           # would flash during the readout
    b.m.run(5)
    assert [(p["error"], p["running"]) for p in b.packets()] == [(1, 0), (2, 0)]
    b.m.run(30)
    assert b.world.flashes == 0


def test_led_stays_off_after_stop_closing_and_unplugging():
    # Reference: issue #177: LED off unless frames are wanted. CDC PSTN 1.2: closing the port clears DTR.
    def quiet(b):
        n = b.world.flashes
        assert n > 2
        b.m.run(3)
        n = b.world.flashes
        b.m.run(40)
        assert b.world.flashes == n and b.world.led == 0

    b = record(moving(), 60)
    b.send(B.STOP)
    quiet(b)
    assert b.packets()[-1]["running"] == 0
    # ... and it starts again, with fresh frame numbers and continuous counts.
    before = b.world.flashes
    b.usb.received.clear()
    b.send(B.START, B.LED, 4000, 1, 200)
    b.m.run(60)
    check_frames(b, b.frames(), first_flash=before + 1)

    b = record(moving(), 60)
    b.usb.open_port(False)
    quiet(b)

    b = record(moving(), 60)
    b.world.vbus = False
    with pytest.raises(Reset, match="requested"):
        b.m.run(200)


def test_waits_for_a_computer():
    # Reference: USB 2.0 section 7.1.5: a self-powered device must not pull up D+ without VBUS.
    b = B.Bench(World(vbus=False))
    b.m.run(50)
    assert not b.usb.connected
    b.world.vbus = True
    b.m.run(50, until=lambda: b.usb.connected)


def test_bare_module():
    # Reference: none; the first test on hardware is a module without the carrier board, so it must work there too.
    b = record(World(bare=True), 100)
    f = b.frames()
    assert len(f) > 5 and all(p["temp"] == -32768 and not p["flags"] & 1 for p in f)


def test_bootloader_command():
    # Reference: AN2606: the F401's bootloader starts from system memory at 0x1FFF0000.
    b = B.Bench().boot()
    b.send(B.BOOTLOADER)
    with pytest.raises(Reset, match="requested"):
        b.m.run(50)
    again = Machine(B.ELF, World(), UsbHost(), ram=b.m.ram())
    again.run(1)
    assert again.pc & ~1 == 0x1FFF_0100
    # Only once: the next restart is a normal one.
    third = Machine(B.ELF, World(), UsbHost(), ram=again.ram())
    third.run(50, until=lambda: third.usb.configured)


needs_cli = pytest.mark.skipif(not os.path.exists(CLI) and not os.environ.get("CI"), reason="intuiscan not built")


def with_port(b, *args):
    """Run the command-line program on the simulated scanner; returns its result."""
    master, slave = os.openpty()
    path, done, out = os.ttyname(slave), threading.Event(), []

    def program():
        try:
            out.append(subprocess.run([CLI, *(path if a == "PORT" else a for a in args)], capture_output=True, text=True, timeout=100))
        finally:
            done.set()
    th = threading.Thread(target=program)
    th.start()
    try:
        b.serve(master, done.is_set)
    finally:
        th.join()
        os.close(slave)
        os.close(master)
    return out[0]


@needs_cli
def test_record_from_the_simulated_scanner(tmp_path):
    # Reference: docs/formats/raw-v1.md; positions and pixels as above. Both programs are the ones that ship.
    b = B.Bench(moving()).boot()
    b.exposure = 200
    out = tmp_path / "cap"
    r = with_port(b, "record", "--port", "PORT", "--out", str(out), "--frames", "20", "--exposure-us", "200",
                  "--z-um-per-count", "1", "--theta-counts-per-rev", "2400", "--kind", "flat")
    assert r.returncode == 0, r.stderr
    assert "20 frames at 125.0 Hz" in r.stderr
    meta = json.loads((out / "meta.json").read_text())
    assert meta["polarity"] == "normal" and "firmware 0.1.0" in meta["notes"] and meta["source"] == "sensor"
    raw = (out / "frames.u16").read_bytes()
    rows = [dict(zip(h, v.split(","))) for h, *v in [(out / "aux.csv").read_text().split()] for h in [h.split(",")] for v in v]
    assert len(rows) == 20 and len(raw) == 20 * 3694 * 2
    w = b.world
    for k, row in enumerate(rows):
        w.charge = (200, k + 2)
        px = [int.from_bytes(raw[i:i + 2], "little") for i in range(k * 7388, (k + 1) * 7388, 2)]
        assert px == [w.element(n) for n in range(3694)]
        t = w.flash_mid[k + 1]
        assert int(row["frame"]) == k and float(row["t_us"]) == 8000 * k
        assert abs(int(row["z_counts"]) - (w.z.position(t) - b.m.tim4.base)) <= 1
        if not int(row["flags"]) & 4:
            assert apart(int(row["theta_counts"]), w.spindle.position(t)) <= 1
        assert float(row["temp_head_C"]) == 22.125
    assert w.broken == [] and w.led == 0


@needs_cli
def test_record_reports_z_counts_lost_while_the_drive_is_off(tmp_path):
    # Reference: closed form: Z runs at 250 counts per ms, one index per 5000 counts (docs/electronics/lathe-board.md), and
    # the drive is off for 3 ms: 750 counts are lost. Without that, record must not complain.
    for name, off_ms in ("off", 3), ("on", 0):
        w = World(spindle=Axis(700, 60_000, 2400), z=Axis(100, 250_000, 5000))
        midpoint = w.midpoint

        def cut(t, w=w, midpoint=midpoint, off_ms=off_ms):
            midpoint(t)
            if len(w.midpoints) == 12 and off_ms:
                w.z.off = (t + 1000, t + 1000 + off_ms * MS)
        w.midpoint = cut
        r = with_port(B.Bench(w).boot(), "record", "--port", "PORT", "--out", str(tmp_path / name), "--frames", "24",
                      "--exposure-us", "200", "--z-um-per-count", "1", "--theta-counts-per-rev", "2400")
        assert r.returncode == 0, r.stderr
        lost = re.findall(r"(\d+)x Z counts lost or added, first seen at frame (\d+): Z is off by (-?\d+) counts", r.stderr)
        # The saved capture says it too, and so does everything made from it (issue #195).
        saved = subprocess.run([CLI, "info", str(tmp_path / name)], capture_output=True, text=True).stdout
        edges = tmp_path / f"{name}.csv"
        again = subprocess.run([CLI, "replay", str(tmp_path / name), "--out", str(edges)], capture_output=True, text=True)
        assert again.returncode == 0, again.stderr
        said = ["Z counts lost or added 1x" in text for text in (saved, again.stderr, edges.read_text().split("frame,")[0])]
        assert said == [off_ms > 0] * 3
        if not off_ms:
            assert lost == [], r.stderr
            continue
        (n, frame, counts), = lost
        assert n == "1" and abs(int(counts) + 750) <= 1
        # Found at the next index: 23 ms at most, so within 4 frames; exposure 12 is frame 10 of the recording.
        assert 10 <= int(frame) <= 14


@needs_cli
def test_linktest_program():
    # Reference: scan-stream-v1.md. The rate it prints here is the simulation's speed, not USB's.
    r = with_port(B.Bench(World(bare=True)).boot(), "linktest", "--port", "PORT", "--seconds", "1")
    assert "(0 wrong)" in r.stdout, r.stdout + r.stderr
