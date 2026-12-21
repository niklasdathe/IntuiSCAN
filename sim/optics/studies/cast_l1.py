"""Cast / SLA / PMMA L1 option, geometric part: what surface ripple of L1 does to the
mapping (prediction).

python -m sim.optics.studies.cast_l1

A sinusoidal sag ripple A cos(2 pi x / p) on the convex surface of L1 (x = radial
direction X).  Closed form (thin prism, 4f mapping X -> f1 * angle): local slope
2 pi A / p deviates rays by (n-1) 2 pi A / p, i.e. an object-space mapping ripple of
amplitude  dX = f1 (n-1) 2 pi A / p  for periods longer than the beam footprint on L1
(~0.9 mm); shorter periods diffract by lambda/p and are blocked by the stop when
lambda/p > NA (p < 176 um).  The traced result (centroid of the stop-sampled bundle,
then the degree-7 calibration of mc_builds) is compared with the closed form.
"""
import numpy as np

from .common import plt, savefig, save_json, C, HALF_FIELD
from ..receiver import load_params
from .. import designs as dz
from .. import mc_builds as mc


def main():
    params = load_params("tls1")
    cfg = mc._cfg(params, True)
    S0 = dz.TracedReceiver(params, {}, cfg=cfg)
    n = float(dz.material("K9").n(S0.lam))
    f1 = S0.b["info"]["efl1"]
    X = S0.Xa + np.linspace(-HALF_FIELD + 0.5, HALF_FIELD - 0.5, 221)
    o0 = S0.map(X, 0 * X)
    rows = []
    fig, axs = plt.subplots(1, 2, figsize=(11, 3.6))
    for A_nm in (10.0, 50.0):
        for p in (0.5, 1.0, 2.0, 5.0, 10.0):
            S = dz.TracedReceiver(params, {"L1": {"ripple": (A_nm * 1e-6, p, 0.0, 0.3)}}, cfg=cfg)
            o = S.map(X, 0 * X)
            dX = (o["u_centroid_mm"] - o0["u_centroid_mm"]) / 0.5 * 1e3
            dXc = (o["u_mm"] - o0["u_mm"]) / 0.5 * 1e3
            fb = mc.build_field(S)
            A = dict(mc.ASSUMPTIONS, sigma_edge_um=0.0, sigma_pin_um=0.0, sigma_Y_cal_mm=0.0, Y_meas_halfwidth_mm=0.0)
            g, _ = mc.calibrate(S, np.random.default_rng(0), fb, "poly", A)
            ev = mc.evaluate(S, g, np.random.default_rng(1), fb, A)
            closed = f1 * (n - 1) * 2 * np.pi * A_nm * 1e-6 / p * 1e3
            rows.append(dict(A_nm=A_nm, p_mm=p, closed_form_um=closed,
                             traced_chief_amp_um=float(np.ptp(dXc) / 2),
                             traced_centroid_amp_um=float(np.ptp(dX) / 2),
                             after_poly7_cal_max_um=float(np.max(np.abs(ev["eps_um"])))))
            print(rows[-1])
            if A_nm == 50.0:
                axs[0].plot(X, dX, lw=0.8, label=f"p = {p} mm")
    axs[0].set_xlabel("X (mm)")
    axs[0].set_ylabel("mapping change, bundle centroid (um)")
    axs[0].set_title("L1 ripple 50 nm amplitude", fontsize=8)
    axs[0].legend(fontsize=7)
    for A_nm, col in ((10.0, C["blue"]), (50.0, C["red"])):
        r = [q for q in rows if q["A_nm"] == A_nm]
        pp = [q["p_mm"] for q in r]
        axs[1].loglog(pp, [q["closed_form_um"] for q in r], ":", color=col, label=f"{A_nm:.0f} nm closed form f1(n-1)2piA/p")
        axs[1].loglog(pp, [q["traced_centroid_amp_um"] for q in r], "o-", color=col, label=f"{A_nm:.0f} nm traced (centroid)")
        axs[1].loglog(pp, [max(q["after_poly7_cal_max_um"], 1e-3) for q in r], "s--", color=col, label=f"{A_nm:.0f} nm after deg-7 calibration")
    axs[1].axvline(0.9, color=C["grey"], ls=":")
    axs[1].annotate("footprint on L1", (0.92, 0.02), fontsize=7, color=C["grey"])
    axs[1].set_xlabel("ripple period p on L1 (mm)")
    axs[1].set_ylabel("object-space mapping ripple (um)")
    axs[1].legend(fontsize=6)
    fig.suptitle("Cast/SLA L1: surface ripple -> mapping error (prediction, geometric)", fontsize=9)
    fig.tight_layout()
    savefig(fig, "cast_l1_ripple.png")
    save_json(dict(f1=f1, n=n, rows=rows), "cast_l1.json")


if __name__ == "__main__":
    main()
