"""v3 against v2.7 and the K1 concept (issue #102): docs/figures/cad/tls2v3_compare.png.

    python3 cad/gen/tls2v3_fig.py      # after tls2v3.py and concepts_fig.py

Numbers from cad/reports/concepts/compare.json (v2.7, K1) and cad/reports/tls2v3.json; all are
model predictions, stock at EUR 12/kg is an assumption (machining not priced).
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REP = os.path.join(HERE, "..", "reports")
FIG = os.path.join(HERE, "..", "..", "docs", "figures", "cad")


def rows():
    c = {r["name"]: r for r in json.load(open(os.path.join(REP, "concepts", "compare.json")))}
    v = json.load(open(os.path.join(REP, "tls2v3.json")))
    v27, k1 = c["v2.7 machined trays"], c["K1 tube + plate"]
    v3 = dict(name="v3 80x80x2 tubes", al_g=v["aluminium_g"], stock_eur=v["stock"]["eur"], f1=v["fe"]["modes_hz"][0],
              dX=v["fe"]["load"]["x"]["dX_max_um"], made=len(v["made_parts"]))
    return [dict(v27, name="v2.7\nmachined"), dict(k1, name="K1\n100 tube"), dict(v3, name="v3\n80x80x2")]


def main():
    R = rows()
    panels = [("al_g", "aluminium incl. brackets (g)", "{:.0f}", "lower is better"),
              ("stock_eur", "stock incl. brackets (EUR)", "{:.0f}", "lower is better"),
              ("f1", "receiver first mode (Hz)", "{:.0f}", "higher is better"),
              ("dX", "edge error at 1 g along X (um)", "{:.2f}", "lower is better"),
              ("made", "made parts", "{:d}", "lower is better")]
    fig, axs = plt.subplots(1, 5, figsize=(15, 3.6))
    for ax, (k, t, fmt, hint) in zip(axs, panels):
        vals = [r[k] for r in R]
        cols = ["#b5bcc6", "#b5bcc6", "#2f6db5"]
        ax.bar(range(3), vals, color=cols, width=0.6)
        for i, v in enumerate(vals):
            ax.text(i, v, fmt.format(v), ha="center", va="bottom", fontsize=10, color="#222")
        ax.set_xticks(range(3), [r["name"] for r in R], fontsize=9)
        ax.set_title(t, fontsize=10, loc="left")
        ax.text(0, 1.0, hint, transform=ax.transAxes, fontsize=8, color="#666", va="bottom", ha="left")
        ax.set_title(t + "\n", fontsize=10, loc="left")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.tick_params(axis="y", labelsize=8, colors="#555")
        ax.set_ylim(0, max(vals) * 1.18)
    fig.suptitle("TLS-2 head: v3 (both modules in 80 x 80 x 2 tube) against v2.7 and the K1 concept (model predictions; stock at 12 EUR/kg assumed)",
                 fontsize=11, x=0.01, ha="left")
    fig.tight_layout()
    out = os.path.join(FIG, "tls2v3_compare.png")
    fig.savefig(out, dpi=110)
    print(out)


if __name__ == "__main__":
    main()
