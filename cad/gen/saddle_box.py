#!/usr/bin/env python3
"""Electronics box on the scanner post of the lathe (issue #128): bought die-cast box, one carrier board, four glands.

    python3 cad/gen/saddle_box.py [--no-render]

Checks the parts for overlaps in SolidCraft and writes cad/reports/saddle_box.json, cad/sc|step/saddle_box.* and
docs/figures/cad/saddle_box_*.png. Head frame of tls2v3.py; the box stands upright on the scanner foot, its lid
faces away from the post. cable_lathe.py checks the same envelope inside the lathe.

Sizes: Hammond 1550Z106 (outside 115.4 x 65.4 x 30.4, largest board 107.07 x 57.07, distributor and maker pages),
Carrier board with its module, plugs and holes: electronics/carrier_board/design.py (issue #160). Marked "assumed": wall,
inside depth, corner bosses.
"""
from __future__ import annotations

import importlib.util
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import sclib                                # noqa: E402
import tls2v3 as V3                         # noqa: E402
from sclib import Part, emit, mat           # noqa: E402

_spec = importlib.util.spec_from_file_location("carrier_board_design", os.path.join(HERE, "..", "..", "electronics", "carrier_board", "design.py"))
CB = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(CB)

LEN, WID, HGT = 115.4, 65.4, 30.4           # outside; along z, y, x on the lathe
PCB_MAX = (107.07, 57.07)
WALL = 3.59                                 # (115.4 - 108.22) / 2, inside length read on the maker's drawing 1550Z106BK
FLOOR, LID = 3.6, 5.0                       # floor thickness: assumed; lid height: maker page
X0 = V3.BRIDGE["post"] + 2.8                # back of the box: 2.8 mm of air or pad to the post
Y1 = V3.BOX_Y                               # face with all four glands, away from the turret
Z0 = -90.9                                  # stands on the lathe's scanner foot
ENVELOPE = ((X0, Y1 - WID, Z0), (X0 + HGT, Y1, Z0 + LEN))
AX = V3.BOX_X                               # x of all gland axes
# (name, gland, side of the box, z, cable diameter, what)
CHAIN_D, USB_D = 6.7, CB.USB_CABLE["d"]    # chain cables: LAPP UNITRONIC FD CP plus 10 x 0.14 (0028885, issue #175); FD CP (TP) plus 2 x 2 x 0.25 (0030919, issue #178)
CHAIN_CORES = {"5 V": 2, "GND": 2, "spindle A/B/Z": 3, "Z scale A/B/Z": 3}
GLANDS = [("rx", V3.GLAND_M16, 1, V3.BOX_RX_Z, V3.CABLE_RX[1], "sensor cable"),
          ("tx", V3.GLAND_M12, 1, V3.BOX_TX_Z, V3.CABLE_TX[1], "LED cable"),
          ("chain", V3.GLAND_M16, 1, V3.BOX_CHAIN_Z, CHAIN_D, "5 V, encoder and scale, to the cable chain"),
          ("usb", V3.GLAND_M12, 1, V3.BOX_USB_Z, USB_D, "USB, to the cable chain")]
GAP = 5.0                                   # floor to board: pin ends of module and plugs stick out 3.2 mm
BOARD = (CB.BOARD_W, CB.BOARD_H, CB.BOARD_T)       # carrier board (z, y, x)
BOARD_C = (Y1 - 30.95, -33.2)               # its centre (y, z): between the corner bosses, plugs level with their glands; moves with the box
LID_AIR = 1.0                               # least air to the lid
BOSS = 11.0                                 # corner kept free for the lid screw's boss, from the outside: assumed (the maker's
#                                             drawing has a 103.00 spacing, read as the lid screws: 6.2 from the end + 4 radius)


def layout():
    """Positions shared by the parts and the tests."""
    xi = X0 + FLOOR
    b0 = (xi + GAP, BOARD_C[0] - BOARD[1] / 2, BOARD_C[1] - BOARD[0] / 2)
    return dict(floor=xi, top=X0 + HGT - LID, y=(Y1 - WID + WALL, Y1 - WALL), z=(Z0 + WALL, Z0 + LEN - WALL), board=b0)


def parts():
    g = layout()
    (xb, yb, zb), xt = g["board"], g["board"][0] + BOARD[2]
    out = []

    def box(n, lo, hi, col, m, kind="bought", op=1.0):
        P = Part(f"box_{n}", kind=kind, color=col, material=m, opacity=op)
        P.box(lo, hi)
        out.append(P)
        return P
    B = box("body", ENVELOPE[0], (X0 + HGT - LID, Y1, Z0 + LEN), "#9aa3ad", "Hammond 1550Z106, die-cast aluminium, IP66 to IP68", op=0.25)
    B.box([g["floor"], g["y"][0], g["z"][0]], [X0 + HGT, g["y"][1], g["z"][1]], op="cut")
    box("lid", (X0 + HGT - LID, ENVELOPE[0][1], Z0), (ENVELOPE[1][0], Y1, Z0 + LEN), "#9aa3ad", "its lid with gasket, 4 x M4", op=0.12)
    for n, G, s, z, d, what in GLANDS:
        y = Y1 if s > 0 else Y1 - WID
        out[0].cyl([AX, y + s, z], [0, -s, 0], G["d"], WALL + 2, op="cut")           # tapped in the wall, no locknut
        P = Part(f"box_gland_{n}", kind="bought", color="#2b2b2b", material=f"cable gland {G['name']} IP68: {what}")
        P.cyl([AX, y, z], [0, s, 0], G["af"] / 0.8660254, G["length"] - G["thread"])
        P.cyl([AX, y + s * 0.01, z], [0, -s, 0], G["d"], G["thread"])
        P.thru([AX, y + s * G["length"], z], [0, -s, 0], d + 0.2, G["length"] + 10)
        out.append(P)
    yc, zc = BOARD_C
    at = lambda u, v: (yc + v, zc - u)                         # board frame to the head frame
    C = box("carrier", (xb, yb, zb), (xt, yb + BOARD[1], zb + BOARD[0]), "#2f6b46", "carrier board, 2 layers, electronics/carrier_board")
    for i, (u, v) in enumerate(CB.HOLES):
        y, z = at(u, v)
        C.cyl([xb - 1, y, z], [1, 0, 0], 3.2, BOARD[2] + 2, op="cut")
        P = Part(f"box_standoff_{i}", kind="bought", color="#c0c4c8", material="M3 x 5 spacer, screw from the board side into the floor")
        P.cyl([g["floor"], y, z], [1, 0, 0], 5.0, GAP)
        P.cyl([xt, y, z], [1, 0, 0], 5.5, 3.0)                  # head of the M3 screw, ISO 4762
        out.append(P)

    def on(n, u0, u1, v0, v1, lo, hi, col, m):
        """Box on the board between u0..u1 and v0..v1, lo..hi above its face."""
        (ya, za), (yb_, zb_) = at(u0, v0), at(u1, v1)
        return box(n, (xt + lo, min(ya, yb_), min(za, zb_)), (xt + hi, max(ya, yb_), max(za, zb_)), col, m)
    m, (u0, v0) = CB.MODULE, CB.MODULE_AT
    ul, lift = u0 - m["first"], CB.MODULE_LIFT
    on("blackpill", ul, ul + m["l"], v0 - m["w"] / 2, v0 + m["w"] / 2, lift, lift + CB.MODULE_T, "#1f2226",
       "WeAct Black Pill STM32F401CCU6: line sensor, spindle, Z, temperature, LED pulse, USB")
    t = lift + CB.MODULE_T
    on("blackpill_usb", ul - 1.2, ul + 6.2, v0 - 4.5, v0 + 4.5, t, t + CB.MODULE_TOP, "#c0c4c8", "its USB-C socket, not used in the box")
    on("blackpill_chip", u0 + 21, u0 + 28, v0 - 3.5, v0 + 3.5, t, t + 0.6, "#333333", "STM32F401CCU6")
    for s_, n in ((1, "a"), (-1, "b")):
        r = v0 + s_ * m["rows"] / 2
        on(f"blackpill_pins_{n}", u0 - 1.27, u0 + 19 * 2.54 + 1.27, r - 1.2, r + 1.2, 0.0, lift, "#111111", "2.54 mm pin header, soldered")
    for ref, n, w in (("J1", "j_sensor", "sensor cable"), ("J2", "j_led", "LED cable"), ("J3", "j_chain", "chain cable"), ("J4", "j_usb", "USB cable")):
        u, k = CB.PLUGS[ref]
        ln, dp = CB.PLUG_BODY(k)
        on(n, u - 1.95, u - 1.95 + ln, CB.PLUG_V - 2.8, CB.PLUG_V - 2.8 + dp, 0.0, CB.PLUG_H, "#e8e4d8", f"JST PH, {k}-way, plugged: {w}")
    for n, ref, sz, h, w in (("mosfet", "Q1", (6.6, 9.9), 2.4, "IRLR024N, LED current source, cooled by the board's copper"), ("driver", "U4", (6.0, 4.9), 1.75, "MCP6022, LED current source"),
                             ("bulk", "C1", (6.6, 6.6), 5.8, "100 uF, supply"), ("inputs", "U2", (6.4, 5.0), 1.2, "74LVC14A, spindle and Z inputs"),
                             ("clamp", "D2", (5.2, 2.6), 2.4, "SMAJ5.0A, supply clamp")):
        u, v, _ = CB.PARTS[ref]["at"]
        on(n, u - sz[0] / 2, u + sz[0] / 2, v - sz[1] / 2, v + sz[1] / 2, 0.0, h, "#222222", w)
    return out


def heat():
    """Calculated: losses inside the box and its rise over the air. h = 10 W/(m2 K), still air with radiation: assumed."""
    a, b, c = LEN / 1000, WID / 1000, HGT / 1000
    area = 2 * (a * b + a * c + b * c)
    w = dict(led_driver=round(CB.mosfet_watts() + CB.led_current() ** 2 * CB.R_SENSE, 2), black_pill=0.3)          # driver: LED at its lowest voltage; module: assumed
    return dict(watts=w, total_w=round(sum(w.values()), 2), area_m2=round(area, 4), rise_k=round(sum(w.values()) / (10.0 * area), 1))


def main(render=True):
    ps = parts()
    cm = [c for P in ps for c in emit(P, P.name, mat())]
    q = [{"command": "inspect.interference", "params": {}},
         {"command": "file.export", "params": {"format": "step", "path": os.path.join(V3.CAD, "step", "saddle_box.step")}}]
    os.makedirs(V3.TMP, exist_ok=True)
    sc = os.path.join(V3.CAD, "sc", "saddle_box.sc")
    r = sclib.run_script(cm + q, os.path.join(V3.TMP, "saddle_box.json"), save=sc, results=True)
    if not isinstance(r, list) or "interferences" not in r[len(cm)]:
        raise SystemExit("no overlap result was read: " + json.dumps(r)[:2000])
    if os.path.exists(sc + ".bak"):
        os.remove(sc + ".bak")
    rep = dict(note="model only; sizes marked assumed in cad/gen/saddle_box.py", envelope_head_frame=ENVELOPE,
               overlaps=[dict(a=x["a"], b=x["b"], volume_mm3=round(x["volume_mm3"], 2)) for x in r[len(cm)]["interferences"] if x["volume_mm3"] >= 0.5],
               glands=[dict(name=n, size=G["name"], z=z, cable_d=d, use=w) for n, G, _, z, d, w in GLANDS],
               heat=heat(), parts=[dict(name=P.name, what=P.material) for P in ps])
    with open(os.path.join(V3.CAD, "reports", "saddle_box.json"), "w") as f:
        json.dump(rep, f, indent=1)
    if render:
        c = [(a + b) / 2 for a, b in zip(*ENVELOPE)]
        V3.shot([c_ for P in ps for c_ in emit(P, P.name, mat(), opacity=0.12 if P.name in ("box_body", "box_lid") else None)],
                "saddle_box_open", {"target": c, "yaw": -0.75, "pitch": 0.35, "distance": 170, "fov": 0}, 1500, 1100)
    return rep


if __name__ == "__main__":
    print(json.dumps({k: v for k, v in main("--no-render" not in sys.argv).items() if k != "parts"}, indent=1))
