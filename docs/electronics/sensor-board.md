# TCD1304 sensor board for the 80 × 80 receiver

Issue #105. Status: **designed, not built or measured**. Every number is tagged **sourced** (datasheet),
**calculated**, **assumed** or **prediction**. The circuit and layout are our own, drawn from the datasheets.

![board](../figures/electronics/sensor_board_iso.png)
![front and back](../figures/electronics/sensor_board_front_back.png)
![in the receiver](../figures/cad/tls2v3_sensor_fit.png)

## What it is

- 26 × 50 × 1.6 mm, 2 layers, black solder mask, four M2.5 holes at ±10 / ±21 mm, 2.9 mm wide and
  4.1 mm long so the board slides ±0.8 mm along the pixel line.
- The TCD1304DG(8Z,K) sits in two 11-way 2.54 mm turned-pin strips, 10.16 mm apart, pixel line along the 50 mm side.
- All 32 soldered parts are on the front, so one side is assembled. The low ones sit under the CCD.
  The back is a ground plane crossed by only a few short tracks.
- One 8-way JST GH plug at the side edge; the cable leaves through an M16 gland in the outer side wall of the receiver (igus CF240.PUR.01.14, issue #126).

| J1 pin | Signal | Black Pill pin (Rossel firmware, STM32F401CCU6) |
|---|---|---|
| 1 | +5 V | 5V |
| 2, 6 | GND | GND |
| 3 | ICG | PA2 |
| 4 | φM | PA6 |
| 5 | SH | PA3 |
| 7 | OS, unity gain (falls with light) | PA1 on the carrier board; PA0 for a first test with Rossel's firmware |
| 8 | OS × 4.02 with offset (rises with light) | PA0, normal use |

The receiver cable has 14 cores (igus CF240.PUR.01.14). Cores 1 to 8 go to the pins above, the rest is for the
temperature sensor (`design.md` section 7) and spare grounds. No colour code is given here, number the cores when crimping:

| Core | Signal | Goes to |
|---|---|---|
| 1 to 8 | J1 pins 1 to 8 | carrier board J1, same numbers |
| 9 | +3.3 V | TMP117 VIN, 3.3 V of the Black Pill |
| 10 | GND | TMP117 GND |
| 11 | SDA | TMP117 SDA, PB3 |
| 12 | SCL | TMP117 SCL, PB10 |
| 13, 14 | GND | spare, both ends to GND, laid beside the analogue core |
| shield | | gland of the electronics box only |

The carrier board ([carrier-board.md](carrier-board.md)) takes all 14 cores and reads both outputs on two inputs. Without it, connect only one of them to
PA0. Pin 8 rises with light, so the capture must be marked
`"polarity": "normal"` (`docs/formats/raw-v1.md`); pin 7 is `"inverted"`, as with Rossel's board. The pin map is from
<https://tcd1304.wordpress.com/connecting-the-ccd-and-mcu/>.

## Circuit

![schematic](../figures/electronics/sensor_board_schematic.png)

| Block | Choice | Why |
|---|---|---|
| CCD supply | TPS73601 at 4.03 V (63.4 k / 27 k, calculated) | the CCD is characterised at 4.0 V and needs ≥ 4.0 V for clocks above 2.4 MHz (sourced); a 3 % spread can still end at 3.9 V, which is fine at the 2 MHz used |
| Clock drivers | 74AHC86 at 4.03 V, 47–100 Ω in series | the CCD wants a high level of at least VDD − 0.5 V = 3.53 V (sourced), more than 3.3 V logic gives; SH is a 600 pF load (sourced) |
| Pulse polarity | JP1 on the XOR gates, inverting as delivered | Rossel's firmware expects an inverting driver; for firmware with direct pulses cut the bridge and solder "NON" |
| Unused CCD pins | pins 6–20 to ground | as in the datasheet's drive circuit (page 11, sourced) |
| OS follower | half of an MCP6022 on 5 V | the CCD's output impedance is 0.5–1 kΩ (sourced); the follower drives the cable |
| Gain stage | other half: V = 5.02 · V_trim − 4.02 · V_OS | 0.6 V swing becomes 2.4 V: about 3000 of the 4096 ADC codes instead of 745 (calculated) |
| Reference | TI LM4040C30IDBZR, 3.0 V, with the multi-turn trimmer RV1 | sets the dark level of pin 8 to 0.3 V for any OS level of 1.5–3.5 V (sourced spread; trimmer needs 1.26–2.86 V, has 1.21–3.0 V, calculated) |
| Output clamp | BAT54C from both outputs into the 3.0 V reference | outputs end near 3.3 V when the CCD is unplugged; 14 mA worst case, the reference takes 15 mA (sourced) |

Speed (calculated, upper estimate): a full-scale step settles to half a 12-bit LSB in 2.0 µs with a 300 pF
cable, 1.5 µs with 150 pF. A pixel lasts 2 µs at φM = 2 MHz. **Limit:** at φM = 4 MHz (1 µs per pixel) pin 8
does not settle fully; use a faster op-amp in the same footprint for that. Keep the cable short.

**Limit:** pin 7 bends above about 3.0 V because of the clamp, so a CCD with a dark level in the upper part
of its 1.5–3.5 V range must use pin 8.

## Fit in the receiver

`cad/gen/tls2v3.py` takes the size, holes and parts from `electronics/sensor_board/design.py`.

- 0 overlaps and 0 beam contacts with the board, its sockets, plug and cable modelled.
- The sockets put the board further back than the placeholder, so the receiver tube grows from
  180 to 182.4 mm and the gap to the folded-back cartridge drops from 11.9 to 10.5 mm.
- The sensor carrier's foot is sawn to 28.5 instead of 30 mm: the placeholder layout left 1.4 mm to the L2 bar
  where the focus slot promises 5 mm; it is now 5.3 mm.

## Checks

- KiCad electrical rule check: 0 findings. Layout rule check with schematic parity: 0 findings, 0 unrouted
  (`electronics/sensor_board/fab/erc.rpt`, `drc.rpt`; 0.2 mm tracks, 0.15 mm least gap, 0.3 mm vias).
- `sim/electronics/tests/test_sensor_board.py`: circuit against the datasheet limits, footprint against the
  package code, board file against the design table, fit against the CAD.

## CCD geometry (checked, issue #114)

Read from the package drawing on page 13 of Toshiba's datasheet (rev. 1.5, 2026-05-20):

| | Drawing | First assumed |
|---|---|---|
| Package | 41.6 ± 0.5 × 9.65 ± 0.3 mm | 41.6 × 10.2 mm |
| Height without leads | 3.22 ± 0.5 mm | 3.4 mm |
| Rows, pitch | 10.16 mm, 2.54 mm | same |
| Glass front to pixels | 3.22 − 1.7 = 1.52 mm; 1.29 mm in the ray trace, because the 0.7 mm window moves the focus back 0.23 mm | 1.0 mm |
| Pixel line along the package | first pixel 6.25 ± 0.8 mm from the edge: centred within 0.05 mm | centred |
| Pixel line across the package | 4.825 ± 0.5 mm from the edge: centred | centred |

The pin group is drawn centred on the package but not dimensioned. The ±0.8 mm of the first pixel is ±1.6 mm at
the object, nearly all of the 1.75 mm of spare field at each end, so the board holes are slots that can take it out.

## Before it goes into the head

Bring-up test with limits: [../bench/sensor-board.md](../bench/sensor-board.md) (issue #135). Not carried out yet.

## Before ordering

1. Socket height (2.8 mm) and tail length (1.6 mm behind the board) are **assumed** for standard turned-pin strips.
   Check them on the strips you buy. The CCD leads are 4.0 ± 0.5 mm long and may bottom out in a shallow
   strip; the CCD then sits higher, which the ±5 mm focus travel covers.
2. Print the board 1:1 and lay the CCD on it before soldering.
3. Order the CCD as **TCD1304DG(8Z,K)**. The older TCD1304DG(8Z,AW) is discontinued (Mouser, 2026-12-22). Toshiba's
   change notice [20CN-007](https://www.mouser.com/PCN/Toshiba_America_Electronic_Components_Inc_20CN_007_1.pdf)
   (2020-07-29) names (8Z,K) as its successor: other package ceramic, adhesive and an added die bonder, no change
   to the technical data. An (8Z,AW) from old stock should therefore fit this board too, but the package sizes
   above come from the 2026 datasheet, so measure an old part first.
4. The CCD was out of stock at DigiKey on 2026-12-20, EUR 40.81 net (`docs/bom/bom.md`). The other parts and the
   board are not priced here.

## Files and rebuilding

`electronics/sensor_board/`: `design.py` (the one source: circuit, values, placement), `sensor_board.kicad_*`,
`fab/` (Gerber and drill zip, parts list, placement list). `build.sh` rebuilds everything with KiCad 10 and
freerouting. Changes go into `design.py`, not into the KiCad files.

Sources: [TCD1304DG](https://toshiba.semicon-storage.com/info/TCD1304DG_Web_Datasheet_en_20260520.pdf?did=13709&prodName=TCD1304DG),
[TPS736](https://www.ti.com/lit/gpn/tps736), [SN74AHC86](https://www.ti.com/lit/gpn/sn74ahc86),
[MCP6022](https://logosfoundation.org/instrum_gwr/rodo/MCP6023.pdf), [LM4040](https://www.ti.com/lit/gpn/LM4040).
