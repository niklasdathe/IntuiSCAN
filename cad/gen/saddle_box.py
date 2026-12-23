#!/usr/bin/env python3
"""Electronics box on the scanner post of the lathe (issue #128): bought die-cast box, one carrier board, four glands.

    python3 cad/gen/saddle_box.py [--no-render]

Checks the parts for overlaps in SolidCraft and writes cad/reports/saddle_box.json, cad/sc|step/saddle_box.* and
docs/figures/cad/saddle_box_*.png. Head frame of tls2v3.py; the box stands upright on the scanner foot, its lid
faces away from the post. cable_lathe.py checks the same envelope inside the lathe.

Sizes: Hammond 1550Z106 (outside 115.4 x 65.4 x 30.4, largest board 107.07 x 57.07, distributor and maker pages),
WeAct Black Pill 52.81 x 20.78 (stm32-base.org), Raspberry Pi Pico 2 51 x 21. Marked "assumed": wall, inside depth,
heights of the boards' parts, the plugs, corner bosses. The carrier board has no circuit drawing yet.
"""
from __future__ import annotations

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import sclib                                # noqa: E402
import tls2v3 as V3                         # noqa: E402
from sclib import Part, emit, mat           # noqa: E402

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
CHAIN_D, USB_D = 6.7, 5.5                   # chain cables: LAPP UNITRONIC FD CP plus 10 x 0.14 (0028885, issue #175); USB 2.0 cable: 5.5 assumed
CHAIN_CORES = {"5 V": 2, "GND": 2, "spindle A/B/Z": 3, "Z scale A/B/Z": 3}
GLANDS = [("rx", V3.GLAND_M16, 1, V3.BOX_RX_Z, V3.CABLE_RX[1], "sensor cable"),
          ("tx", V3.GLAND_M12, 1, V3.BOX_TX_Z, V3.CABLE_TX[1], "LED cable"),
          ("chain", V3.GLAND_M16, 1, V3.BOX_CHAIN_Z, CHAIN_D, "5 V, encoder and scale, to the cable chain"),
          ("usb", V3.GLAND_M12, 1, V3.BOX_USB_Z, USB_D, "USB, to the cable chain")]
GAP = 5.0                                   # floor to board: the MOSFET lies under it
BOARD = (105.0, 47.5, 1.6)                  # carrier board (z, y, x)
PIN = 2.5                                   # plastic of the pin headers, both modules soldered on
LID_AIR = 1.0                               # least air to the lid
BOSS = 11.0                                 # corner kept free for the lid screw's boss, from the outside: assumed (the maker's
#                                             drawing has a 103.00 spacing, read as the lid screws: 6.2 from the end + 4 radius)


def layout():
    """Positions shared by the parts and the tests."""
    xi = X0 + FLOOR
    yc, zc = Y1 - WID / 2, Z0 + LEN / 2
    b0 = (xi + GAP, yc - BOARD[1] / 2, zc - BOARD[0] / 2)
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
    box("carrier", (xb, yb, zb), (xt, yb + BOARD[1], zb + BOARD[0]), "#2f6b46", "carrier board, 2 layers (not designed yet)")
    for i, (dy, dz) in enumerate(((4, 58), (43.5, 58), (4, 101), (43.5, 101))):
        P = Part(f"box_standoff_{i}", kind="bought", color="#c0c4c8", material="M3 x 5 spacer, screw from the board side into the floor")
        P.cyl([g["floor"], yb + dy, zb + dz], [1, 0, 0], 5.0, GAP)
        out.append(P)
    # the two modules side by side at the lower end, solid part height on their fronts
    y = yb + 1.0
    for n, w, h, hh, col, m in (("blackpill", 20.78, 52.81, 3.3, "#1f2226", "WeAct Black Pill STM32F401CCU6: line sensor"),
                                ("pico", 21.0, 51.0, 3.0, "#2f8a4a", "Raspberry Pi Pico 2: spindle, Z, temperature, LED pulse")):
        P = box(n, (xt + PIN, y, zb + 1.0), (xt + PIN + 1.6, y + w, zb + 1.0 + h), col, m)
        P.box([xt + PIN + 1.6, y + 4.0, zb + 3.0], [xt + PIN + 1.6 + hh, y + w - 4.0, zb + h - 6.0])
        for yy in (y + 1.5, y + w - 1.5):
            H = Part(f"box_{n}_pins_{int(yy > y + 5)}", kind="bought", color="#111111", material="2.54 mm pin header, soldered")
            H.box([xt, yy - 1.2, zb + 2.0], [xt + PIN, yy + 1.2, zb + 2.0 + 48.3])
            out.append(H)
        y += w + 3.0
    # connectors for the four cables, beside their glands
    zc = zb + 55.5
    for n, a, c, m in (("j_sensor", (33.0, 41.0), (0.0, 30.0), "14-way 2.0 mm plug: sensor cable"),
                       ("j_led", (33.0, 41.0), (33.0, 42.0), "4-way 2.0 mm plug: LED cable"),
                       ("j_chain", (6.5, 14.5), (6.0, 36.0), "14-way 2.0 mm plug: chain cable"),
                       ("j_usb", (6.5, 14.5), (38.0, 47.0), "4-way 2.0 mm plug: USB")):
        box(n, (xt, yb + a[0], zc + c[0]), (xt + 8.0, yb + a[1], zc + c[1]), "#e8e4d8", m + " (size assumed)")
    box("usb_hub", (xt, yb + 17.0, zc + 12.0), (xt + 1.5, yb + 24.0, zc + 19.0), "#222222", "USB hub chip: one cable for both modules (type not chosen)")
    box("driver", (xt, yb + 19.0, zc + 30.0), (xt + 2.0, yb + 29.0, zc + 36.0), "#222222", "LED driver: op-amp and 1 ohm sense resistor")
    P = box("mosfet", (g["floor"], yb + 18.7, zc + 26.0), (g["floor"] + 4.5, yb + 28.7, zc + 41.0), "#33363a",
            "LED driver MOSFET, TO-220, on the box floor with an insulating thermal pad")
    P.name = "box_mosfet"
    return out


def heat():
    """Calculated: losses inside the box and its rise over the air. h = 10 W/(m2 K), still air with radiation: assumed."""
    a, b, c = LEN / 1000, WID / 1000, HGT / 1000
    area = 2 * (a * b + a * c + b * c)
    w = dict(led_driver=0.71, black_pill=0.3, pico=0.1, hub=0.1)          # driver: worst case, docs/electronics/design.md 5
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
