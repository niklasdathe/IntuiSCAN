"""Layout figure: front and back renders side by side, plus copper plots from the board file."""
import os
import sys

from PIL import Image


def small(im, path):
    im.convert("RGB").quantize(colors=256, dither=Image.Dither.NONE).save(path)
    print(path, os.path.getsize(path) // 1024, "kB")


t, fig = sys.argv[1:3]
a = [Image.open(os.path.join(t, f)).convert("RGB") for f in ("top.png", "bot.png")]
W = Image.new("RGB", (sum(i.width for i in a), a[0].height), "white")
x = 0
for i in a:
    W.paste(i, (x, 0))
    x += i.width
small(W, os.path.join(fig, "sensor_board_front_back.png"))
for f in ("sensor_board_iso.png", "sensor_board_schematic.png"):
    small(Image.open(os.path.join(fig, f)), os.path.join(fig, f))
