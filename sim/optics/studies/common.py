"""Shared helpers for the optics studies (figures, result files)."""
import json
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
FIG = os.path.join(ROOT, "docs", "figures", "optics")
OUT = os.path.join(ROOT, "sim", "optics", "out")
os.makedirs(FIG, exist_ok=True)
os.makedirs(OUT, exist_ok=True)

# palette (colour-blind safe, Okabe-Ito)
C = dict(blue="#0072B2", orange="#E69F00", green="#009E73", red="#D55E00", purple="#CC79A7",
         sky="#56B4E9", yellow="#F0E442", grey="#666666", black="#000000")
OPT_COL = {"shadow": C["grey"], "nontelecentric": C["red"], "objtelecentric": C["orange"],
           "bitelecentric": C["blue"]}

plt.rcParams.update({"figure.dpi": 110, "savefig.dpi": 110, "font.size": 9,
                     "axes.grid": True, "grid.alpha": 0.3, "axes.spines.top": False,
                     "axes.spines.right": False, "legend.frameon": False})


def savefig(fig, name, note="prediction (simulation)"):
    fig.text(0.995, 0.005, f"IntuiSCAN optics - {note}", ha="right", va="bottom", fontsize=6, color="#888")
    path = os.path.join(FIG, name)
    dpi = 110
    fig.savefig(path, bbox_inches="tight", dpi=dpi)
    kb = os.path.getsize(path) / 1024
    while kb > 290 and dpi > 60:
        dpi -= 10
        fig.savefig(path, bbox_inches="tight", dpi=dpi)
        kb = os.path.getsize(path) / 1024
    plt.close(fig)
    print(f"  wrote {os.path.relpath(path, ROOT)} ({kb:.0f} KB)")
    return path


HALF_FIELD = 27.9    # mm, traced half field of the v0.2 receiver on the 3648 active pixels


def axis_X(params):
    return float(params["receiver"]["optical_axis_X_mm"]["value"])


def _clean(o):
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return _clean(o.tolist())
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, float):
        return round(o, 9)
    return o


def save_json(obj, name):
    path = os.path.join(OUT, name)
    with open(path, "w") as fh:
        json.dump(_clean(obj), fh, indent=1)
    print(f"  wrote {os.path.relpath(path, ROOT)}")
    return path
