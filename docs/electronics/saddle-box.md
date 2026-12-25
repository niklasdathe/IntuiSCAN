# Electronics box on the scanner post

Issue #128. Status: **modelled only**, nothing built or measured. `python3 cad/gen/saddle_box.py` builds the model,
checks it for overlaps and writes `cad/reports/saddle_box.json`; `cad/gen/cable_lathe.py` checks it in the lathe.

![box, lid and walls transparent](../figures/cad/saddle_box_open.png)
![in the lathe](../figures/cad/tls2v3_lathe_cables.png)

## What the lathe has to provide

| | |
|---|---|
| Box | Hammond 1550Z106, die-cast aluminium, IP66 to IP68 (sourced), 115.4 × 65.4 × 30.4 mm, about 0.21 kg (sourced: shipping weight) |
| Place | upright on the scanner foot, back 2.8 mm from the post. Head frame: x 196.8 to 227.2, y −35.4 to 30, z −90.9 to 24.5. Machine X = x, Y = z, Z = beam plane − y |
| Lid | faces machine X +, away from the post, four M4 screws |
| Glands to the scanner | M16 at z −40 for the sensor cable, M12 at z 2 for the LED cable |
| Glands to the cable chain | M16 at z −70 and M12 at z −19. All four glands sit on x 212 of the face away from the turret (y 44.2), because the boring bars pass the other face when the turret turns (issue #170). They stick out 26 and 22 mm |
| Chain cable 1 | 12 × 0.14 mm² shielded, 7.5 mm, at least 37.5 mm bend when moving, 22.5 mm fixed; the chain gives 38 mm (igus CF10.01.12, issue #197). All twelve cores are used: 5 V and GND two each, spindle A/B/Z, Z scale or Z motor signal A/B/Z, 5 V and ground of the USB plug. The shield is no conductor for current |
| At the cabinet end | [lathe-board.md](lathe-board.md): makes these six signals and the fused 5 V from the Z drive, the spindle encoder and a 5.2 V supply (issue #183) |
| Chain cable 2 | USB data, 1 twisted pair of 0.25 mm² shielded, PUR, 4.7 mm (LAPP UNITRONIC FD CP (TP) plus 0030962, issue #197), at least 35.3 mm bend when moving, 19 mm fixed. See [carrier-board.md](carrier-board.md) |

The model has no overlap with the lathe in six poses, nor with the space the
turning turret sweeps with all tools and its longest boring bars. In the old place the two glands cut 11 200 mm³ into
that space. The route from
the glands to the chain belongs to the lathe (IntuiLATHE `mechanics/params/scanner_head.yaml`).

The chain gland stays 11 mm away from the box's end, because the lid screws have bosses in the corners (103.00 mm
spacing on the maker's drawing, boss size assumed: check it on the part before drilling).

## Inside

- One carrier board, 90 × 44 mm, on four 5 mm spacers, designed in [carrier-board.md](carrier-board.md) (issue #160). One Black
  Pill does everything: line sensor, spindle, Z, temperature, LED pulse. There is no second controller and no USB hub.
- One plug per cable, level with its gland as far as the module allows.
- The LED driver's MOSFET is soldered to the board and cooled by its copper. Nothing is screwed to the box floor.
- The glands screw into threads in the 3.6 mm wall (calculated from the maker's inside length). A locknut for M16 does not fit beside the lid.

## Checks

| | value | kind |
|---|---|---|
| Overlaps between the parts | 0 | calculated (SolidCraft) |
| Heat in the box | 1.07 W at most: LED driver 0.77, module 0.3 | calculated and assumed |
| Box over air temperature | 4.1 K, with 10 W/(m² K) | calculated, coefficient assumed |
| Cable from sensor board to Black Pill | about 0.4 m: 0.15 m outside, the rest in head and box | calculated |
| Load on clock and analogue lines | about 60 pF at 150 pF/m | calculated, value per metre assumed |
| Voltage lost on 2 m of chain cable | 0.17 V at 0.6 A with two cores per pole | calculated, 0.138 Ω/m per core at most (igus) |

The sensor board was sized for 150 to 300 pF (`sensor-board.md`), so the clock and analogue lines are safe at 2 MHz with
this short cable. The run of more than 1 m that issue #128 worried about is gone. With 4.75 V left at the box, the LED
driver keeps 0.4 to 1.6 V over the MOSFET at 350 mA (LED 2.8 to 4.0 V, sense resistor 0.35 V).
