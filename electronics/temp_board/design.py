"""Temperature sensor board of the receiver (issue #162): TMP117, one capacitor, four solder pads. The one source of
the design; sch.py and pcb.py turn it into KiCad files, cad/gen/tls2v3.py takes the size. No KiCad import here.

Board frame: x along the board, y up, seen from the part side; origin at the centre. The back is bare ground copper
under solder mask and is taped flat to the metal it measures.

Source [TMP]: TI TMP117 datasheet SNOSD82D (read 2026-12-23): DRV package 2 x 2 mm, pins, address table, 0.1 uF at the
supply pin, and for solid surfaces a thin board with a copper plane on its underside. On a rigid board the thermal pad stays
unsoldered, because solder there strains the chip and shifts the reading. Pull-up resistors make heat, so they sit at the
carrier board, not here.
"""
W, H, T = 14.0, 9.0, 0.8                          # mm
PART_H = 1.0                                      # tallest part above the board: capacitor 0603 0.9, chip 0.8
SIZE = (W, H, T + PART_H)

# pad: (x, y, width, height)
CHIP = (2.2, 0.0)
CHIP_PADS = {str(n): ((-0.95 if n <= 3 else 0.95), (0.65 - 0.65 * (n - 1) if n <= 3 else -0.65 + 0.65 * (n - 4)), 0.5, 0.35)
             for n in range(1, 7)}                # rows 1.9 to 1.95 mm apart, 0.65 mm pitch [TMP, DRV land pattern]
WIRE_PADS = {str(i + 1): (0.0, 3.0 - 2.0 * i, 2.4, 1.3) for i in range(4)}
WIRES_X = -5.2
CAP = (5.3, 0.0, 270)                             # x, y, rotation: pad 1 (+3V3) up

NETS = {
    "J1": {"1": "SDA", "2": "SCL", "3": "GND", "4": "+3V3"},
    "U1": {"1": "SCL", "2": "GND", "4": "GND", "5": "+3V3", "6": "SDA"},       # ADD0 to ground: address 0x48
    "C1": {"1": "+3V3", "2": "GND"},
}
NO_CONNECT = {"U1": ["3"]}                        # ALERT is not used: open drain, may stay open
PIN_NAMES = {"1": "SCL", "2": "GND", "3": "ALERT", "4": "ADD0", "5": "V+", "6": "SDA"}
PARTS = {"J1": ("Conn_01x04", "wires", "temp_board:Wires_4", ""),
         "U1": ("TMP117", "TMP117", "temp_board:TMP117_DRV", "TI TMP117AIDRVR"),
         "C1": ("C", "100n", "Capacitor_SMD:C_0603_1608Metric", "100n X7R 25 V 0603")}
WIDTH = 0.25                                      # track width
