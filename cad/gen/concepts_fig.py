"""Comparison figure and numbers for the housing concepts (issue #97).

    python3 cad/gen/concepts_fig.py     # after concepts.py --fe; writes
                                        # docs/figures/concepts/compare.png, cad/reports/concepts/compare.json

Stock is priced at the study's EUR 12/kg (params/tls2.yaml al_plate_eur_per_kg, an assumption,
not a quote) for plate, bar and tube alike; machining is not priced.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
REP = os.path.join(HERE, "..", "reports")
sys.path.insert(0, HERE)

RHO = 2.70e-3       # g/mm3
EUR = 12.0


def tube_kg_m(w, h, t):
    return (2 * (w + h) * t - 4 * t * t) * RHO        # g/mm = kg/m


def v27():
    d = json.load(open(os.path.join(REP, "interference_tls2v2.json")))
    s = json.load(open(os.path.join(REP, "stiffness", "v2.7.json")))
    hw = sum(d["hardware"].values())
    return dict(name="v2.7 machined trays", al_g=d["mass_g_estimate"]["aluminium"], stock_eur=d["stock"]["eur"],
                f1=s["modes_hz"][0], dX=s["load"]["x"]["dX_max_um"], made=len(d["made_parts"]), fasteners=hw,
                trap45=0.0, trap60=340.0 + 184.0,
                stock_parts={p["part"]: p["eur"] for p in d["stock"]["parts"]})


def concept(key, v27s):
    import concepts as K
    d = json.load(open(os.path.join(REP, "concepts", f"{key}.json")))
    L = K.layout()
    C = K.build(key, L)
    t = d.get("tube_wall_mm", K.TUBE[2])
    ln = {m: C.y_end[m] - C.y0 for m in ("rx", "tx")}
    kg = 0.0
    if key == "K1s":
        w_, h_, t_ = K.TX_SMALL
        kg += tube_kg_m(100, 100, t) * ln["rx"] / 1e3 + tube_kg_m(w_, h_, t_) * ln["tx"] / 1e3
        kg += 2 * 100 * 100 * K.CAP_T * RHO / 1e3 + 2 * w_ * h_ * K.CAP_T * RHO / 1e3
        kg += (90 * ln["rx"] * 14 + (w_ - 2 * t_ - 2) * ln["tx"] * 8) * RHO / 1e3
    if key in ("K1", "K3"):
        kg += tube_kg_m(100, 100, t) * ln["rx"] / 1e3 + tube_kg_m(K.TUBE_TX_W, 100, t) * ln["tx"] / 1e3
        kg += 4 * 100 * 100 * K.CAP_T * RHO / 1e3 * 0.5 + 4 * 100 * 100 * K.CAP_T * RHO / 1e3 * 0.5 * K.TUBE_TX_W / 100
    if key == "K1":       # plates from 14 mm plate: seat rails left standing (10 mm floor)
        kg += (90 * ln["rx"] + 56 * ln["tx"]) * 14 * RHO / 1e3
    if key == "K2":
        kg += (100 * (ln["rx"] + 12) + K.TUBE_TX_W * (ln["tx"] + 12)) * 13 * RHO / 1e3
        kg += tube_kg_m(100, 100, 3) * 0.75 * ln["rx"] / 1e3 + tube_kg_m(K.TUBE_TX_W, 100, 3) * 0.75 * ln["tx"] / 1e3
        kg += 4 * 100 * 87 * K.CAP_T * RHO / 1e3
    # carriers, mirror mounts and brackets: the v2.7 parts' stock
    same = [p for p in v27s if any(k in p for k in ("bracket", "mirror_backer", "sensor_carrier", "slit_carrier", "stop_carrier"))]
    eur = kg * EUR + sum(v27s[p] for p in same)
    if key == "K3":     # plain holders from bar instead of a plate: L1, L2, collimator saddles
        eur += 3 * 1.5
    made = {"K1": 8 + 7 + 2, "K1s": 8 + 7 + 2, "K3": 9 + 7 + 2, "K2": 8 + 7 + 2}[key]     # rx + tx + brackets (listed in docs/cad/concepts.md)
    fe = d.get("fe")
    if fe is None and key == "K1s":     # the receiver module (the FE model) is K1's, unchanged
        fe = json.load(open(os.path.join(REP, "concepts", "K1.json")))["fe"]
    return dict(name={"K1": "K1 tube + plate", "K1s": "K1s, illuminator 80x80", "K3": "K3 bare tube", "K2": "K2 plate + U lid"}[key],
                al_g=d["al_with_brackets_g"], stock_eur=round(eur, 0),
                f1=fe["modes_hz"][0] if fe else None, dX=fe["load"]["x"]["dX_max_um"] if fe else None, made=made,
                trap45=d["pour_rx"]["45"]["trap_area_mm2"] + d["pour_tx"]["45"]["trap_area_mm2"],
                trap60=d["pour_rx"]["60"]["trap_area_mm2"] + d["pour_tx"]["60"]["trap_area_mm2"],
                clearance=min(v[0] for v in d["sweep"]["sweep"].values()),
                cartridge_folded=min(v[0] for v in d["cartridge_folded_back"].values()))


def main():
    a = v27()
    rows = [a] + [concept(k, a["stock_parts"]) for k in ("K1", "K1s", "K3", "K2")]
    for r in rows:
        r.pop("stock_parts", None)
    os.makedirs(os.path.join(REP, "concepts"), exist_ok=True)
    json.dump(rows, open(os.path.join(REP, "concepts", "compare.json"), "w"), indent=1)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ink, ink2, grey, blue = "#191919", "#666666", "#b3b3b3", "#257de0"
    panels = [("al_g", "Aluminium incl. brackets (g)", None), ("stock_eur", "Stock at €12/kg, assumed (€)", None),
              ("f1", "First mode, rx module (Hz)", 100.0), ("dX", "Edge error at 1 g along X (µm)", None),
              ("made", "Made parts", None), ("trap60", "Standing water at 60° tilt (mm²)", None)]
    fig, axs = plt.subplots(2, 3, figsize=(13, 6.2), dpi=150)
    names = [r["name"] for r in rows]
    y = np.arange(len(rows))[::-1]
    for ax in axs.ravel():
        ax.set_ylim(-0.6, len(rows) - 0.4)
    for ax, (k, title, req) in zip(axs.ravel(), panels):
        vals = [r[k] for r in rows]
        for yi, v, r in zip(y, vals, rows):
            if v is None:
                ax.text(0.02, yi, "not computed", va="center", color=ink2, fontsize=8,
                        transform=ax.get_yaxis_transform())
                continue
            ax.barh(yi, v, height=0.56, color=blue if r["name"].startswith("K1s") else grey)
            ax.text(v, yi, f" {v:.3g}" if isinstance(v, float) and v < 10 else f" {v:g}", va="center", color=ink, fontsize=8)
        if req:
            ax.axvline(req, color=ink2, lw=1, ls="--")
            ax.text(req, y[0] + 0.45, " requirement", color=ink2, fontsize=7, va="bottom")
        ax.set_yticks(y, names if ax in axs[:, 0] else [""] * len(y), fontsize=8, color=ink)
        ax.set_title(title, fontsize=9, color=ink, loc="left")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.tick_params(axis="x", labelsize=7, colors=ink2)
        mx = max(v for v in vals if v is not None) if any(v is not None for v in vals) else 1
        ax.set_xlim(0, max(mx * 1.25, (req or 0) * 1.25, 1))
    fig.suptitle("TLS-2e housings: v2.7 against the extrusion concepts (predictions from the models; K1s highlighted)",
                 fontsize=10, color=ink, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    out = os.path.join(HERE, "..", "..", "docs", "figures", "concepts", "compare.png")
    fig.savefig(out)
    print(json.dumps(rows, indent=1))


if __name__ == "__main__":
    main()
