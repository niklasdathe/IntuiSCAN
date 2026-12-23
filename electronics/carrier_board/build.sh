#!/bin/bash
# Rebuild the board: schematic -> ERC -> placement -> freerouting -> ground pour -> DRC -> fabrication files, figures.
# Needs KiCad 10 (kicad-cli, its Python and libraries), freerouting 2.2 (Java 25) and pdftoppm.
#   KICAD_CLI, KICAD_PYTHON, FREEROUTING, KICAD10_SYMBOL_DIR, KICAD10_FOOTPRINT_DIR, KICAD10_3DMODEL_DIR
set -euo pipefail
cd "$(dirname "$0")"
N=carrier_board; T=$(mktemp -d); FIG=../../docs/figures/electronics; mkdir -p fab "$FIG"
rm -f $N.kicad_pcb $N.kicad_pro
python3 sch.py "$KICAD10_SYMBOL_DIR"
"$KICAD_CLI" sch erc --severity-all --exit-code-violations -o fab/erc.rpt $N.kicad_sch
"$KICAD_CLI" sch export netlist --format kicadxml -o "$T/n.xml" $N.kicad_sch
# freerouting 2.2.0 sometimes stops with an exception and leaves nets open, so try until the layout check is clean
for try in 1 2 3 4 5 6 fail; do
  [ $try != fail ] || { echo "no clean layout in six tries"; exit 1; }
  "$KICAD_PYTHON" pcb.py place "$T/n.xml" "$KICAD10_FOOTPRINT_DIR" "$T/b.dsn"
  (cd "$T" && "$FREEROUTING" --gui.enabled=false --usage_and_diagnostic_data.disable_analytics=true -de b.dsn -do b.ses -mp 60 -mt 1 > route.log 2>&1)
  "$KICAD_PYTHON" pcb.py finish "$T/b.ses"
  if "$KICAD_CLI" pcb drc --severity-all --schematic-parity --exit-code-violations -o fab/drc.rpt $N.kicad_pcb; then break; fi
done
"$KICAD_CLI" pcb export gerbers -l F.Cu,B.Cu,F.Mask,B.Mask,F.SilkS,B.SilkS,F.Paste,Edge.Cuts -o "$T/g/" $N.kicad_pcb
"$KICAD_CLI" pcb export drill -o "$T/g/" $N.kicad_pcb
python3 -c "import shutil,sys; shutil.make_archive('fab/carrier_board_gerbers','zip',sys.argv[1])" "$T/g"
"$KICAD_CLI" pcb export pos --side front --format csv --units mm --smd-only -o fab/carrier_board_pos.csv $N.kicad_pcb
"$KICAD_CLI" sch export bom --fields 'Reference,Value,Part,Footprint,${QUANTITY}' --labels 'Refs,Value,Part,Footprint,Qty' \
  --group-by 'Value,Footprint' -o fab/carrier_board_bom.csv $N.kicad_sch
"$KICAD_CLI" sch export pdf -o "$T/s.pdf" $N.kicad_sch
pdftoppm -r 130 -png -singlefile "$T/s.pdf" "$T/s"
"$KICAD_CLI" pcb render --quality high --background opaque --side top --rotate '-50,0,25' --zoom 0.95 --perspective -w 1600 --height 1100 -o "$T/iso.png" $N.kicad_pcb &
"$KICAD_CLI" pcb render --quality high --background opaque --side top -w 1600 --height 850 -o "$T/top.png" $N.kicad_pcb &
"$KICAD_CLI" pcb render --quality high --background opaque --side bottom -w 1600 --height 850 -o "$T/bot.png" $N.kicad_pcb &
wait
python3 - "$T" "$FIG" <<'P'
import sys
from PIL import Image
t, fig = sys.argv[1:]
a = [Image.open(f"{t}/{k}.png").convert("RGB") for k in ("top", "bot")]
w = Image.new("RGB", (a[0].width, 2 * a[0].height), "white")
for i, im in enumerate(a):
    w.paste(im, (0, i * im.height))
for im, k in ((w, "front_back"), (Image.open(f"{t}/iso.png"), "iso"), (Image.open(f"{t}/s.png"), "schematic")):
    im.convert("RGB").quantize(colors=256, dither=Image.Dither.NONE).save(f"{fig}/carrier_board_{k}.png")
P
