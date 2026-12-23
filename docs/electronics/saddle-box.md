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
| Glands to the cable chain | M16 at z −70 and M12 at z −19. All four glands sit on x 212 of the face away from the turret (y 30), because the boring bars pass the other face when the turret turns (issue #170). They stick out 26 and 22 mm |
| Chain cable 1 | 10 × 0.14 mm² shielded, PUR, 6.7 mm, at least 50 mm bend when moving, 75 mm in the chain (LAPP UNITRONIC FD CP plus 0028885, issue #175). All ten cores are used: 5 V and GND two each, spindle A/B/Z, Z scale or Z motor signal A/B/Z. The shield is no conductor for current |
| Chain cable 2 | USB 2.0 cable made for chains, up to 7 mm (type not chosen, 5.5 mm assumed) |

The model has no overlap with the lathe in six poses, nor with the space the
turning turret sweeps with all tools and its longest boring bars. In the old place the two glands cut 11 200 mm³ into
that space. The route from
the glands to the chain belongs to the lathe (IntuiLATHE `mechanics/params/scanner_head.yaml`).

The chain gland stays 11 mm away from the box's end, because the lid screws have bosses in the corners (103.00 mm
spacing on the maker's drawing, boss size assumed: check it on the part before drilling).

## Inside

- One carrier board, 105 × 47.5 mm, on four 5 mm spacers. The Black Pill (line sensor) and the Pico 2 (spindle, Z,
  temperature, LED pulse) sit side by side on it. The other half holds one plug per cable; the
  cores of the chain cable run over the modules to their plug. **The board has no circuit
  drawing yet.**
- One USB cable for both modules through a small hub chip on the carrier board (type not chosen). Both modules send at
  full speed, 12 Mbit/s shared. The line sensor needs 7.4 Mbit/s at 125 frames/s (`design.md`), so this has to be tried.
- The LED driver's MOSFET lies on the box floor under the board, with an insulating pad. The box is its heatsink.
- The glands screw into threads in the 3.6 mm wall (calculated from the maker's inside length). A locknut for M16 does not fit beside the lid.

## Checks

| | value | kind |
|---|---|---|
| Overlaps between the parts | 0 | calculated (SolidCraft) |
| Heat in the box | 1.2 W at most: LED driver 0.7, modules and hub 0.5 | calculated and assumed |
| Box over air temperature | 4.6 K, with 10 W/(m² K) | calculated, coefficient assumed |
| Cable from sensor board to Black Pill | about 0.4 m: 0.16 m outside, the rest in head and box | calculated |
| Load on clock and analogue lines | about 60 pF at 150 pF/m | calculated, value per metre assumed |
| Voltage lost on 3 m of chain cable | 0.25 V at 0.6 A with two cores per pole | calculated, 0.14 Ω/m per core assumed |

The sensor board was sized for 150 to 300 pF (`sensor-board.md`), so the clock and analogue lines are safe at 2 MHz with
this short cable. The run of more than 1 m that issue #128 worried about is gone. With 4.75 V left at the box, the LED
driver keeps 0.4 to 1.6 V over the MOSFET at 350 mA (LED 2.8 to 4.0 V, sense resistor 0.35 V).
