"""Task 5: thermal behaviour of the receiver (K9 vs PMMA vs epoxy L1, aluminium vs PETG).

python -m sim.optics.studies.thermal

All numbers are predictions from the ray-trace model with the thermal data of
sim/optics/materials.py (sources cited there).  The sensor stays where it was focused at
20 C; spacings expand with the rail material, element centres rise along +X with the
holder material (mount_ref_mm above the rail datum).  Readings are taken in pixels, so
the silicon pitch expansion (2.6 ppm/K) is included.
"""
import copy
import numpy as np

from .common import plt, savefig, save_json, C
from ..receiver import load_params
from .. import designs as dz
from .. import materials as mat

XS = np.array([-4.0, 0.0, 10.0, 23.5, 40.0, 50.0, 54.0])   # 54 lies beyond the v0.2 field: geometric extrapolation


def variants(params):
    base = dz._cfg_from_params(params, "bitelecentric")
    ffl = 149.1      # L1 front focal distance from the convex vertex (EFL; H at the vertex)
    V = {}

    def mk(name, opt="bitelecentric", L1mat="K9", L1y=70.0, struct="aluminium_6060", mount="PETG"):
        c = copy.deepcopy(base) if opt == "bitelecentric" else dz._cfg_from_params(params, opt)
        c["L1"]["material"] = L1mat
        c["L1"]["y"] = L1y
        c["thermal"]["struct"] = struct
        c["thermal"]["mount"] = mount
        c["stop"]["shift"] = None
        st, sh = dz.compute_nominal(c)
        c["stop"]["shift"] = st
        c["sensor"]["shift"] = sh
        V[name] = c
    mk("K9, v0.2 (object at L1 front focus) / Al rail / PETG holders", L1y=ffl)
    mk("K9, v0.2 / Al rail / Al holders", L1y=ffl, mount="aluminium_6060")
    mk("K9, v0.2 / Al rail / holders referenced at axis height", L1y=ffl, mount="none")
    mk("K9, v0.2 / PETG rail / PETG holders (all printed)", L1y=ffl, struct="PETG")
    mk("K9, v0.1 layout (L1 at Y=70) / Al / PETG", L1y=70.0)
    mk("PMMA L1, v0.2 / Al / PETG", L1mat="PMMA", L1y=ffl)
    mk("PMMA L1, v0.1 layout / Al / PETG", L1mat="PMMA", L1y=70.0)
    mk("epoxy L1, v0.2 / Al / PETG", L1mat="EPOXY", L1y=ffl)
    mk("object-telecentric K9, v0.2 / Al / PETG", opt="objtelecentric", L1y=ffl)
    return V


def drift(c, dT=1.0, grad=0.0):
    S0 = dz.TracedReceiver(None, cfg=c)
    S1 = S0.perturb_thermal(dT, grad)
    o0 = S0.map(XS, 0 * XS, transmission=False)
    o1 = S1.map(XS, 0 * XS, transmission=False)
    m = o0["magnification"]
    pitch0 = S0.pitch
    dX = (o1["u_px"] - o0["u_px"]) * pitch0 / np.abs(m) * 1e3      # um of apparent X
    scale = np.polyfit(XS, dX, 1)[0] * 1e3                           # ppm (um per m)
    i54, i0, i25 = list(XS).index(54.0), list(XS).index(0.0), list(XS).index(23.5)
    return dict(dX_um=dX, offset_um=dX[i25], scale_ppm=scale, dX54_um=dX[i54], dX0_um=dX[i0],
                dD_stale_datum_um=2 * dX[i54], dD_redatum_um=2 * (dX[i54] - dX[i0]),
                chief_drift_urad_edge=float((o1["chief_angle_rad"] - o0["chief_angle_rad"])[i54] * 1e6),
                focus_drift_obj_mm=float((o1["defocus_obj_mm"] - o0["defocus_obj_mm"])[i25]),
                L1_y=c["L1"]["y"])


def main():
    params = load_params("tls1")
    lam = 0.527
    res = {"materials": {}, "variants": {}}
    # thin-lens focal coefficients with ranges (closed form df/f = alpha - (dn/dT)/(n-1))
    for name, m in (("K9", mat.H_K9L), ("PMMA", mat.PMMA), ("EPOXY", mat.EPOXY)):
        n = float(m.n(lam))
        rg = mat.THERMAL_RANGES["H-K9L" if name == "K9" else name]
        lo_hi = []
        if name != "K9":
            for a in rg["alpha"][::2]:
                for d in rg["dndT"][::2]:
                    lo_hi.append(1e6 * (a - d / (n - 1)))
        res["materials"][name] = dict(n=n, alpha=m.alpha_per_K, dndT=float(m.dndT(np.asarray(lam))),
                                      focal_ppm_per_K=m.focal_ppm_per_K(lam),
                                      focal_ppm_range=[min(lo_hi), max(lo_hi)] if lo_hi else None)
        # traced EFL change of a D75 f150 PCX in this material for +1 K (check of the formula)
        spec = dict(dz.DESIGN["L1"], material=name)
        e0, _ = dz.paraxial_of(dz.lens_surfaces(spec, 20.0), lam)
        e1, _ = dz.paraxial_of(dz.lens_surfaces(spec, 21.0), lam)
        res["materials"][name]["traced_efl_ppm_per_K"] = (e1 / e0 - 1) * 1e6
    V = variants(params)
    for name, c in V.items():
        print(name)
        u = drift(c, 1.0, 0.0)
        g = drift(c, 0.0, 1.0)
        res["variants"][name] = dict(uniform_per_K=u, gradient_per_K=g)
        print("  uniform: offset %.2f um/K scale %.1f ppm/K dD(re-datum) %.2f um/K | grad: scale %.1f ppm/K"
              % (u["offset_um"], u["scale_ppm"], u["dD_redatum_um"], g["scale_ppm"]))
    # figure
    fig, axs = plt.subplots(1, 2, figsize=(11, 3.8))
    cols = [C["blue"], C["sky"], C["black"], C["grey"], C["green"], C["red"], C["yellow"], C["purple"], C["orange"]]
    cols = cols[:len(V)]
    names = list(V)
    for name, col in zip(names, cols):
        r = res["variants"][name]
        axs[0].plot(XS, r["uniform_per_K"]["dX_um"], "o-", color=col, ms=3, label=name)
    axs[0].set_xlabel("X (mm)")
    axs[0].set_ylabel("apparent X shift per +1 K uniform (um)")
    axs[0].set_yscale("symlog", linthresh=1)
    axs[0].legend(fontsize=6)
    lab = [n.replace(" / ", "/\n", 1) for n in names]
    y = np.arange(len(names))
    a = axs[1]
    a.barh(y - 0.2, [abs(res["variants"][n]["uniform_per_K"]["dD_redatum_um"]) for n in names], 0.4,
           color=C["blue"], label="|dD| per K, uniform, datum re-measured")
    a.barh(y + 0.2, [abs(res["variants"][n]["gradient_per_K"]["dD_redatum_um"]) for n in names], 0.4,
           color=C["orange"], label="|dD| per K of L1-L2 gradient")
    a.set_yticks(y)
    a.set_yticklabels(lab, fontsize=6)
    a.set_xscale("log")
    a.axvline(0.3, color="k", ls=":", lw=0.8)
    a.annotate("0.3 um", (0.3, len(names) - 0.6), fontsize=7)
    a.set_xlabel("|dD| of a 108 mm part (edge X=54, extrapolated), um per K")
    a.legend(fontsize=6, loc="lower right")
    fig.suptitle("Thermal drift of the receiver mapping (prediction; ray trace, sensor fixed at its 20 C focus)",
                 fontsize=9)
    fig.tight_layout()
    savefig(fig, "thermal.png")
    save_json(res, "thermal.json")
    return res


if __name__ == "__main__":
    main()
