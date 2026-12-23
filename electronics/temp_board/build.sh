#!/bin/bash
# Rebuild the board: schematic -> ERC -> layout -> DRC -> fabrication files, figures. Needs KiCad 10 only (no router).
#   KICAD_CLI, KICAD_PYTHON, KICAD10_SYMBOL_DIR, KICAD10_FOOTPRINT_DIR
set -euo pipefail
cd "$(dirname "$0")"
N=temp_board; T=$(mktemp -d); FIG=../../docs/figures/electronics; mkdir -p fab "$FIG"
rm -f $N.kicad_pcb $N.kicad_pro
python3 sch.py "$KICAD10_SYMBOL_DIR"
"$KICAD_CLI" sch erc --severity-all --exit-code-violations -o fab/erc.rpt $N.kicad_sch
"$KICAD_CLI" sch export netlist --format kicadxml -o "$T/n.xml" $N.kicad_sch
"$KICAD_PYTHON" pcb.py "$T/n.xml" "$KICAD10_FOOTPRINT_DIR"
"$KICAD_CLI" pcb drc --severity-all --schematic-parity --exit-code-violations -o fab/drc.rpt $N.kicad_pcb
"$KICAD_CLI" pcb export gerbers -l F.Cu,B.Cu,F.Mask,B.Mask,F.SilkS,B.SilkS,F.Paste,Edge.Cuts -o "$T/g/" $N.kicad_pcb
"$KICAD_CLI" pcb export drill -o "$T/g/" $N.kicad_pcb
python3 -c "import shutil,sys; shutil.make_archive('fab/temp_board_gerbers','zip',sys.argv[1])" "$T/g"
"$KICAD_CLI" pcb export pos --side front --format csv --units mm --smd-only -o fab/temp_board_pos.csv $N.kicad_pcb
"$KICAD_CLI" sch export bom --fields 'Reference,Value,Part,Footprint,${QUANTITY}' --labels 'Refs,Value,Part,Footprint,Qty' \
  --group-by 'Value,Footprint' -o fab/temp_board_bom.csv $N.kicad_sch
"$KICAD_CLI" sch export svg -o "$T/s" $N.kicad_sch
cp "$T/s/$N.svg" "$FIG/temp_board_schematic.svg"
"$KICAD_CLI" pcb render --quality high --background opaque --side top --rotate '-40,0,25' --zoom 0.9 --perspective -w 1400 --height 1000 \
  -o "$FIG/temp_board_iso.png" $N.kicad_pcb
