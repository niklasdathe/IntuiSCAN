"""Task 4: receiver NA trade study (0.0015 - 0.006).

python -m sim.optics.studies.na_study
"""
import copy
import numpy as np

from .common import plt, savefig, save_json, C, HALF_FIELD, axis_X
from ..receiver import load_params
from .. import designs as dz

LAM = 0.527e-3   # mm (params source.wavelength_nm)


def esf_incoherent(x_mm, NA, lam=LAM, W020=0.0, n=4096):
    """Edge spread function of an incoherent 1-D imaging system with a uniform slit
    pupil of half-width NA and defocus W020 (waves at the pupil edge).

    Reference: Goodman, Introduction to Fourier Optics (3rd ed.), sec. 6.3-6.4: the
    incoherent PSF is |FT(pupil)|^2; the ESF is its running integral.  For W020 = 0 the
    LSF is sinc^2(2 NA x / lam)."""
    p = np.linspace(-1, 1, n)
    pupil = np.exp(2j * np.pi * W020 * p ** 2)
    # amplitude LSF a(x) = sum_p pupil(p) exp(2 pi i NA p x / lam)
    xs = np.linspace(-6 * lam / NA - 2 * abs(W020) * 4 * lam / NA, 6 * lam / NA + 2 * abs(W020) * 4 * lam / NA, 2001)
    ph = np.exp(2j * np.pi * np.outer(xs, p) * NA / lam)
    a = ph @ pupil / n
    lsf = np.abs(a) ** 2
    esf = np.cumsum(lsf)
    esf /= esf[-1]
    return np.interp(x_mm, xs, esf), xs, esf


def width_10_90(NA, W020=0.0):
    _, xs, esf = esf_incoherent(0.0, NA, W020=W020)
    return np.interp(0.9, esf, xs) - np.interp(0.1, esf, xs)


def main():
    params = load_params("tls1")
    base = dz._cfg_from_params(params, "bitelecentric")
    NAs = np.array([0.0015, 0.002, 0.003, 0.004, 0.005, 0.006])
    X = axis_X(params) + np.linspace(-HALF_FIELD, HALF_FIELD, 9)
    rows = []
    for NA in NAs:
        c = copy.deepcopy(base)
        c["NA"] = NA
        c["stop_x"] = c["stop_z"] = 2 * NA * 149.13
        # keep the stop shift of the baseline; re-balance the sensor focus for this NA
        st = dz.NOMINAL_CACHE[dz._key(base)][0]
        c["stop"]["shift"] = st
        c["sensor"]["shift"] = dz.NOMINAL_CACHE[dz._key(base)][1]
        S = dz.TracedReceiver(None, cfg=c, stop_shift=st)
        o = S.map(X, 0 * X, transmission=False)
        W = np.maximum(np.abs(o["defocus_waves"]), np.abs(o["defocus_sag_waves"]))
        w0 = width_10_90(NA)
        wedge = width_10_90(NA, W020=float(W.max()))
        dof = 0.25 * 2 * LAM / NA ** 2           # |W020| <= 0.25 wave  ->  +-dof
        rows.append(dict(NA=NA, stop_mm=c["stop_x"], lam_over_NA_um=LAM / NA * 1e3,
                         esf_10_90_um=w0 * 1e3, esf_10_90_field_edge_um=wedge * 1e3,
                         max_field_W_waves=float(W.max()), dof_pm_mm=dof,
                         throughput_rel=(NA / 0.003) ** 2,
                         ripple_pass_period_min_mm=LAM / NA,
                         footprint_L1_mm=2 * NA * c["L1"]["y"],
                         dust50um_dip_pct_at_window=100 * (0.05 / (2 * NA * 62.0)) ** 2,
                         max_chief_mrad=float(np.max(np.abs(o["chief_angle_rad"]))) * 1e3,
                         # shot-noise scaling of the edge precision with exposure set to the
                         # same well fill: sigma ~ sqrt(edge width)  (Cramer-Rao for a
                         # sloped edge, e.g. Winick, JOSA A 3 (1986) 1809) -- relative
                         sigma_rel_fixed_fill=np.sqrt(w0 / width_10_90(0.003)),
                         # same exposure time: photons ~ NA^2, sigma ~ sqrt(w)/sqrt(N)
                         sigma_rel_fixed_exposure=np.sqrt(w0 / width_10_90(0.003)) / (NA / 0.003)))
        print({k: round(v, 4) for k, v in rows[-1].items()})
    # defocus tolerance curve: ESF width vs depth for the candidate NAs
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.6))
    na = np.array([r["NA"] for r in rows])
    axs[0].plot(na * 1e3, [r["esf_10_90_um"] for r in rows], "o-", color=C["blue"], label="ESF 10-90 %, in focus")
    axs[0].plot(na * 1e3, [r["esf_10_90_field_edge_um"] for r in rows], "s--", color=C["orange"], label="at field edge (field curvature)")
    axs[0].plot(na * 1e3, [r["lam_over_NA_um"] for r in rows], ":", color=C["grey"], label="lambda/NA")
    axs[0].set_xlabel("object-space NA (x 1e-3)")
    axs[0].set_ylabel("object-space edge width (um)")
    axs[0].legend(fontsize=7)
    ax = axs[1]
    for r, col in zip(rows, [C["sky"], C["green"], C["blue"], C["purple"], C["orange"], C["red"]]):
        dy = np.linspace(0, 30, 31)
        w = [width_10_90(r["NA"], W020=float(d * r["NA"] ** 2 / (2 * LAM))) * 1e3 for d in dy]
        ax.plot(dy, w, color=col, label=f"NA {r['NA']}")
    ax.set_xlabel("edge depth |Y| (mm)")
    ax.set_ylabel("ESF 10-90 % width (um)")
    ax.legend(fontsize=7)
    ax = axs[2]
    ax.plot(na * 1e3, [r["throughput_rel"] for r in rows], "o-", color=C["green"], label="light through the stop (rel.)")
    ax.plot(na * 1e3, [r["sigma_rel_fixed_fill"] for r in rows], "s-", color=C["blue"], label="edge noise, same well fill (rel.)")
    ax.plot(na * 1e3, [r["max_field_W_waves"] for r in rows], "^-", color=C["red"], label="field-edge defocus (waves)")
    ax.plot(na * 1e3, [r["dust50um_dip_pct_at_window"] / 10 for r in rows], "v-", color=C["grey"], label="50 um dust on window: dip /10 (%)")
    ax.set_xlabel("object-space NA (x 1e-3)")
    ax.axvline(3.0, color="k", lw=0.8, ls=":")
    ax.legend(fontsize=7)
    fig.suptitle("NA trade study for the bi-telecentric receiver (prediction; incoherent 1-D ESF model)", fontsize=10)
    fig.tight_layout()
    savefig(fig, "na_tradeoff.png")
    save_json(rows, "na_study.json")
    return rows


if __name__ == "__main__":
    main()
