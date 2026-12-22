#!/bin/bash
# Rebuild the board: schematic -> ERC -> placement -> freerouting -> ground pour -> DRC -> fabrication files, figures.
# Needs KiCad 10 (kicad-cli, its Python and libraries) and freerouting 2.2. Nothing here ships with the runtime.
#   KICAD_CLI, KICAD_PYTHON, FREEROUTING, KICAD10_SYMBOL_DIR, KICAD10_FOOTPRINT_DIR, KICAD10_3DMODEL_DIR
set -euo pipefail
cd "$(dirname "$0")"
N=sensor_board; T=$(mktemp -d); FIG=../../docs/figures/electronics; mkdir -p fab "$FIG"
rm -f $N.kicad_pcb $N.kicad_pro
python3 sch.py "$KICAD10_SYMBOL_DIR"
"$KICAD_CLI" sch erc --severity-all --exit-code-violations -o fab/erc.rpt $N.kicad_sch
"$KICAD_CLI" sch export netlist --format kicadxml -o "$T/n.xml" $N.kicad_sch
"$KICAD_PYTHON" pcb.py place "$T/n.xml" "$KICAD10_FOOTPRINT_DIR" "$T/b.dsn"
(cd "$T" && "$FREEROUTING" --gui.enabled=false -de b.dsn -do b.ses -mp 60 -mt 1 > route.log 2>&1)
"$KICAD_PYTHON" pcb.py finish "$T/b.ses"
"$KICAD_CLI" pcb drc --severity-all --schematic-parity --exit-code-violations -o fab/drc.rpt $N.kicad_pcb
"$KICAD_CLI" pcb export gerbers -l F.Cu,B.Cu,F.Mask,B.Mask,F.SilkS,B.SilkS,F.Paste,Edge.Cuts -o "$T/g/" $N.kicad_pcb
"$KICAD_CLI" pcb export drill -o "$T/g/" $N.kicad_pcb
python3 -c "import shutil,sys; shutil.make_archive('fab/sensor_board_gerbers','zip',sys.argv[1])" "$T/g"
"$KICAD_CLI" pcb export pos --side front --format csv --units mm --smd-only -o fab/sensor_board_pos.csv $N.kicad_pcb
"$KICAD_CLI" sch export bom --fields 'Reference,Value,Part,Footprint,${QUANTITY}' --labels 'Refs,Value,Part,Footprint,Qty' \
  --group-by 'Value,Footprint' -o fab/sensor_board_bom.csv $N.kicad_sch
"$KICAD_CLI" sch export pdf -o "$T/s.pdf" $N.kicad_sch
pdftoppm -r 130 -png -singlefile "$T/s.pdf" "$FIG/sensor_board_schematic"
R="$KICAD_CLI pcb render --quality high --background opaque -w 1500 --height 1100"
$R --side top --rotate '-50,0,35' --zoom 0.95 --perspective -o "$FIG/sensor_board_iso.png" $N.kicad_pcb &
$KICAD_CLI pcb render --quality high --background opaque --side top -w 900 --height 1650 -o "$T/top.png" $N.kicad_pcb &
$KICAD_CLI pcb render --quality high --background opaque --side bottom -w 900 --height 1650 -o "$T/bot.png" $N.kicad_pcb &
wait
python3 figures.py "$T" "$FIG"
