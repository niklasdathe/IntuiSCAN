"""Shared matplotlib style for docs/figures/sim (static PNG, light surface).

Categorical slots in fixed order (validated default palette): blue, orange, aqua,
yellow, magenta, green, violet.  Every figure says 'simulation (prediction)'.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from .params import PARAMS_PATH, REPO  # noqa: E402

C = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2"]
TEXT = "#191919"
TEXT2 = "#666666"
GRID = "#e6e6e6"
FIG = REPO / "docs" / "figures" / "sim"
OUT = REPO / "sim" / "e2e" / "out"
# results of a design other than TLS-1 get its name, so the TLS-1 record stays (issue #147)
TAG = "" if PARAMS_PATH.stem == "tls1" else f"_{PARAMS_PATH.stem}"

plt.rcParams.update({
    "figure.dpi": 110, "savefig.dpi": 110, "font.size": 9, "axes.titlesize": 10,
    "axes.edgecolor": TEXT2, "axes.labelcolor": TEXT, "xtick.color": TEXT2,
    "ytick.color": TEXT2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 1.6,
    "legend.frameon": False, "axes.prop_cycle": matplotlib.cycler(color=C),
})


def save(fig, name, note="simulation (prediction)"):
    FIG.mkdir(parents=True, exist_ok=True)
    if note:
        fig.text(0.995, 0.005, note, ha="right", va="bottom", fontsize=7, color=TEXT2)
    fig.tight_layout()
    path = FIG / name
    fig.savefig(path, optimize=True) if False else fig.savefig(path)
    plt.close(fig)
    return path
