"""Task 1 — physical optics of edge formation along X.  Figures -> docs/figures/sim,
numbers -> sim/e2e/out/imaging.json.  All results are predictions of the model."""
from __future__ import annotations

import argparse
import json
import time

import numpy as np

from . import imaging as im
from . import params as P
from . import scenes as S
from .figstyle import C, OUT, TEXT2, plt, save

_P = P.load()
SIG = round(P.sigma_ill(_P), 4)
LAM0 = float(P.v(_P, "source.wavelength_nm"))
FWHM = float(P.v(_P, "source.spectral_fwhm_nm"))
LAM = LAM0 * 1e-6


def e50(x, I, near=0.0, bright=None):
    b = bright if bright is not None else I[(x > near + 1.5) & (x < near + 3.5)].mean()
    return im.edge_at(x, I / b, 0.5, near)


def validation(res):
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.2))
    # (a) Fresnel knife edge
    x, dx = im.grid(65.536, 0.002)
    t = im.pin_transmission(x, -30.0, 0.0)
    z = 100.0
    I = np.abs(im.angular_spectrum_propagate(t.astype(complex), dx, LAM, z)) ** 2
    sel = np.abs(x) < 0.8
    ax[0].plot(x[sel], im.fresnel_knife_edge(x[sel], z, LAM), color=C[0], label="Fresnel integrals")
    ax[0].plot(x[sel][::12], I[sel][::12], "o", ms=3, color=C[1], label="angular spectrum")
    ax[0].axhline(0.25, color=TEXT2, lw=0.8, ls=":")
    ax[0].set(title="(a) knife edge, plane wave, z = 100 mm", xlabel="x (mm)", ylabel="I / I0")
    ax[0].legend(fontsize=7)
    res["fresnel_max_abs_err"] = float(np.max(np.abs(I[sel] - im.fresnel_knife_edge(x[sel], z, LAM))))
    # (b) coherent edge, rect pupil, oblique incidence
    NA = 0.003
    x, dx = im.grid(65.536, 0.001)
    df = 1 / (len(x) * dx)
    t = im.pin_transmission(x, -30.0, 0.0)
    errs = {}
    for i, fr in enumerate((0.0, 0.5, 1.3)):
        th = np.round(fr * NA / LAM / df) * df * LAM
        _, I = im.Imager(NA=NA, sigma=0, n_lam=1, n_src=1, ill_center=th).image(t, dx)
        ref = np.abs(im.coherent_edge_analytic(x, NA, LAM, th)) ** 2
        s2 = np.abs(x) < 0.4
        ax[1].plot(x[s2], ref[s2], color=C[i], label=f"θ = {fr:.1f} NA (Si/Ci closed form)")
        ax[1].plot(x[s2][::25], I[s2][::25], "o", ms=3, color=C[i], mfc="none")
        errs[str(fr)] = float(np.max(np.abs(I[s2] - ref[s2])))
    ax[1].set(title="(b) coherent edge, 1-D rect pupil NA 0.003", xlabel="x (mm)")
    ax[1].legend(fontsize=7)
    res["coherent_max_abs_err"] = errs
    # (c) incoherent limit
    xs = np.linspace(-0.4, 0.4, 801)
    x, dx = im.grid(16.384, 0.001)
    t = im.pin_transmission(x, -4.0, 0.0)
    ax[2].plot(xs, im.incoherent_edge_analytic(xs, NA, LAM), color=TEXT2, lw=2.5,
               label="incoherent (triangle OTF)")
    inc = {}
    for i, sg in enumerate((1.5, 4.0, 16.0)):
        _, I = im.Imager(NA=NA, sigma=sg, n_lam=1, n_src=int(2 * sg * 100)).image(t, dx)
        I = I * sg if sg >= 1 else I
        ax[2].plot(x[np.abs(x) < 0.4], I[np.abs(x) < 0.4], color=C[i], lw=1.2, label=f"σ = {sg}")
        inc[str(sg)] = float(np.max(np.abs(I - im.incoherent_edge_analytic(x, NA, LAM))[np.abs(x) < 0.5]))
    ax[2].set(title="(c) partially coherent → incoherent", xlabel="x (mm)")
    ax[2].legend(fontsize=7)
    res["incoherent_max_abs_err_vs_sigma"] = inc
    save(fig, "imaging_validation.png")


def esf_and_convergence(res, quick):
    o = S.OpticsSettings.from_params(_P)
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.2))
    sig = sorted({0.0, 0.8, 1.0, 1.2, 1.5, 2.0, 3.0, SIG})
    off = []
    for i, s in enumerate(sig):
        n = 1 if s == 0 else int(max(200, 100 * s))
        x, I = im.knife_esf(o.NA, s, LAM0, FWHM, 3, n, 0.0, 0.001, 16.384)
        b = I[(x > 1.5) & (x < 3.5)].mean()
        off.append(e50(x, I))
        if s in (0.0, 1.0, 1.5, SIG):
            sel = (x > -0.4) & (x < 0.4)
            ax[0].plot(x[sel] * 1e3, I[sel] / b, lw=1.3, label=f"σ = {s}")
    ax[0].axvline(0, color=TEXT2, lw=0.8, ls=":")
    ax[0].set(title=f"ESF, knife edge, NA 0.003, {LAM0:g} nm, FWHM {FWHM:g} nm", xlabel="x − x_edge (µm)",
              ylabel="I / I_bright")
    ax[0].legend(fontsize=7)
    res["e50_offset_um_vs_sigma"] = dict(zip(map(str, sig), [round(v * 1e3, 3) for v in off]))
    ax[1].plot(sig, np.array(off) * 1e3, "o-", color=C[0])
    ax[1].set(title="50 % level vs geometric edge", xlabel="fill factor σ", ylabel="offset (µm)")
    # convergence in number of source points (GL vs midpoint) and wavelengths
    ns = [20, 40, 80, 150, 300] + ([] if quick else [600])
    conv = {"gl": [], "mid": []}
    for rule in ("gl", "mid"):
        for n in ns:
            imgr = im.Imager(NA=o.NA, sigma=SIG, n_lam=3, n_src=n)
            th, ws = im.source_samples(o.NA, SIG, n, rule=rule)
            imgr.samples = (lambda th=th, ws=ws: (*im.spectrum_samples(LAM0, FWHM, 3), th, ws))
            x, d = im.grid(16.384, 0.001)
            _, I = imgr.image(im.pin_transmission(x, -4.096, 0.0), d)
            conv[rule].append(e50(x, I) * 1e3)
    ax[2].semilogx(ns, conv["gl"], "o-", color=C[0], label="Gauss–Legendre split at ±NA")
    ax[2].semilogx(ns, conv["mid"], "s--", color=C[1], label="midpoint rule")
    ax[2].set(title="convergence: source points", xlabel="source points", ylabel="50 % offset (µm)")
    ax[2].legend(fontsize=7)
    res["convergence_src"] = {"n": ns, **conv}
    # wavelengths and grid step (reported in json)
    lamc = {}
    for nl in (1, 3, 5, 9):
        x, I = im.knife_esf(o.NA, SIG, LAM0, FWHM, nl, 300, 0.0, 0.001, 16.384)
        lamc[str(nl)] = round(e50(x, I) * 1e3, 4)
    dxc = {}
    for dx in (0.004, 0.002, 0.001, 0.0005):
        x, I = im.knife_esf(o.NA, SIG, LAM0, FWHM, 3, 300, 0.0, dx, 16.384)
        dxc[str(dx)] = round(e50(x, I) * 1e3, 4)
    winc = {}
    for w in (8.192, 16.384, 32.768):
        x, I = im.knife_esf(o.NA, SIG, LAM0, FWHM, 3, 300, 0.0, 0.001, w)
        winc[str(w)] = round(e50(x, I) * 1e3, 4)
    res["convergence_lam"] = lamc
    res["convergence_dx"] = dxc
    res["convergence_window"] = winc
    save(fig, "imaging_esf_convergence.png")


def defocus_and_na(res):
    fig, ax = plt.subplots(1, 2, figsize=(8, 3.2))
    dys = np.array([-40, -20, -10, -5, -2, 0, 2, 5, 10, 20, 40.0])
    for i, NA in enumerate((0.0015, 0.003, 0.006)):
        v = []
        for dy in dys:
            x, I = im.knife_esf(NA, SIG, LAM0, FWHM, 3, 240, float(dy), 0.001, 16.384)
            v.append(e50(x, I) * 1e3)
        v = np.array(v)
        ax[0].plot(dys, v - v[dys == 0], "o-", ms=3, color=C[i], label=f"NA {NA}")
        res[f"defocus_bias_um_NA{NA}"] = dict(zip(map(str, dys), np.round(v - v[dys == 0], 4).tolist()))
        x, I = im.knife_esf(NA, SIG, LAM0, FWHM, 3, 240, 0.0, 0.001, 16.384)
        b = I[(x > 1.5) & (x < 3.5)].mean()
        sel = (x > -0.3) & (x < 0.3)
        ax[1].plot(x[sel] * 1e3, I[sel] / b, color=C[i], label=f"NA {NA}")
    ax[0].set(title="50 % edge shift vs object depth Y", xlabel="Y offset (mm)", ylabel="shift (µm)")
    ax[0].legend(fontsize=7)
    ax[1].set(title=f"ESF vs NA (σ = {SIG})", xlabel="x − x_edge (µm)", ylabel="I / I_bright")
    ax[1].legend(fontsize=7)
    save(fig, "imaging_defocus_na.png")


def thick_object(res, quick):
    """Mie (exact) vs Kirchhoff thin strip: bias of the 50 % edge vs diameter."""
    NA = 0.003
    lam, wl = im.spectrum_samples(LAM0, FWHM, 3)
    th, ws = im.source_samples(NA, SIG, 120 if quick else 200)
    Ds = [0.1, 0.3, 1.0, 3.0] if quick else [0.1, 0.2, 0.5, 1.0, 2.0, 3.0, 6.0]
    mats = [("PEC E-pol", "E", None), ("PEC H-pol", "H", None),
            ("steel E", "E", im.METALS["steel"]), ("steel H", "H", im.METALS["steel"]),
            ("Al E", "E", im.METALS["aluminium"]), ("Al H", "H", im.METALS["aluminium"])]
    out = {"D_mm": Ds, "kirchhoff_e50_minus_R_um": []}
    for name, _, _ in mats:
        out[name] = []
    out["steel unpolarised"] = []
    out["Al unpolarised"] = []
    b = float(np.sum(ws[np.abs(th) < NA]))
    t0 = time.time()
    for D in Ds:
        R = D / 2
        x = np.linspace(R - 0.25, R + 0.25, 401)
        Ik = im.kirchhoff_strip_image(R, x, NA, lam, wl, th, ws)
        ek = im.edge_at(x, Ik / b, 0.5, R)
        out["kirchhoff_e50_minus_R_um"].append((ek - R) * 1e3)
        imgs = {}
        for name, pol, m in mats:
            imgs[name] = im.mie_image(R, x, NA, lam, wl, th, ws, pol=pol, m=m)
            out[name].append((im.edge_at(x, imgs[name] / b, 0.5, R) - ek) * 1e3)
        for mat in ("steel", "Al"):
            Iu = 0.5 * (imgs[f"{mat} E"] + imgs[f"{mat} H"])
            out[f"{mat} unpolarised"].append((im.edge_at(x, Iu / b, 0.5, R) - ek) * 1e3)
        print(f"  thick object D={D} done ({time.time() - t0:.0f} s)", flush=True)
    # power-law fit of the unpolarised steel / Al bias for extrapolation to D <= 100 mm
    fits = {}
    for mat in ("steel unpolarised", "Al unpolarised"):
        sel = np.array(Ds) >= 0.5
        pf = np.polyfit(np.log(np.array(Ds)[sel]), np.log(np.array(out[mat])[sel]), 1)
        fits[mat] = {"exponent": float(pf[0]), "coef_um_at_1mm": float(np.exp(pf[1]))}
    out["powerlaw_fit"] = fits
    res["thick_object"] = out
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.3))
    for i, name in enumerate(["PEC E-pol", "PEC H-pol", "steel unpolarised", "Al unpolarised"]):
        ax[0].semilogx(Ds, out[name], "o-", ms=4, color=C[i], label=name)
    Dx = np.logspace(np.log10(0.5), 2, 30)
    for i, mat in enumerate(("steel unpolarised", "Al unpolarised")):
        f = fits[mat]
        ax[0].semilogx(Dx, f["coef_um_at_1mm"] * Dx ** f["exponent"], ":", color=C[2 + i], lw=1)
    ax[0].axhline(0, color=TEXT2, lw=0.8)
    ax[0].set(title="thick cylinder vs thin screen: 50 % edge shift\n(exact Mie / Leontovich; dotted: power-law extrapolation)",
              xlabel="diameter (mm)", ylabel="outward shift of edge (µm, radius)")
    ax[0].legend(fontsize=7)
    ax[1].semilogx(Ds, out["kirchhoff_e50_minus_R_um"], "o-", color=C[0])
    ax[1].set(title="thin strip: 50 % level minus geometric edge\n(proximity of the opposite edge)",
              xlabel="diameter (mm)", ylabel="offset (µm)")
    save(fig, "imaging_thick_object.png")
    (OUT / "thick_bias.json").write_text(json.dumps({"D_mm": Ds, **{k: out[k] for k in
                                                     ("steel unpolarised", "Al unpolarised")},
                                                     "kirchhoff_e50_minus_R_um": out["kirchhoff_e50_minus_R_um"],
                                                     "powerlaw_fit": fits}, indent=1))


def feed_marks(res, quick):
    """Turned surface (cusp profile, nose radius 0.4 mm) seen in the 2-D (x, z) model."""
    o = S.OpticsSettings.from_params(_P)
    Ras = [0.4, 0.8, 1.6, 3.2]
    rn = 0.4
    R0 = 5.0
    out = {"Ra_um": Ras, "feed_mm": [], "Rt_um": [], "mean_line_depth_um": [],
           "edge_minus_peak_um_mean": [], "edge_minus_peak_um_pp_vs_slot_phase": []}
    n_src = 12 if quick else 16
    lam, wl = im.spectrum_samples(LAM0, FWHM, 3)
    zwin = 2.048
    slot = 0.1

    def run(rz, f):
        nper = max(1, int(round(zwin / f)))
        L = nper * f
        dz = L / 512
        z = np.arange(512) * dz
        dx = 0.001
        Nx = 2048
        x = R0 - 1.2 + np.arange(Nx) * dx
        r = rz(z)
        lo = np.clip(x[None, :] - dx / 2, (r - 0.6)[:, None], r[:, None])
        hi = np.clip(x[None, :] + dx / 2, (r - 0.6)[:, None], r[:, None])
        t = 1.0 - (hi - lo) / dx
        I = im.image_2d(t.astype(complex), dx, dz, o.NA, o.NA, o.sigma, lam, wl, n_src=n_src)
        bright = I[:, x > R0 + 0.5].mean()
        edges = []
        for zc in np.linspace(0, f, 9)[:-1] + L / 2:
            sel = np.abs(z - zc) <= slot / 2
            prof = I[sel].mean(axis=0) / bright
            edges.append(im.edge_at(x, prof, 0.5, R0))
        return np.array(edges)

    ref = run(lambda z: np.full_like(z, R0), 0.1)
    for Ra in Ras:
        f = S.feed_for_Ra(Ra, rn)
        prof = lambda z, f=f: R0 - (rn - np.sqrt(rn ** 2 - (np.mod(z, f) - f / 2) ** 2))
        zz = np.linspace(0, f, 2001)
        dep = R0 - prof(zz)
        e = run(prof, f)
        out["feed_mm"].append(float(f))
        out["Rt_um"].append(float(dep.max() * 1e3))
        out["mean_line_depth_um"].append(float(dep.mean() * 1e3))
        out["edge_minus_peak_um_mean"].append(float((e - ref.mean()).mean() * 1e3))
        out["edge_minus_peak_um_pp_vs_slot_phase"].append(float(np.ptp(e) * 1e3))
        print(f"  feed marks Ra={Ra} done", flush=True)
    res["feed_marks"] = out
    fig, ax = plt.subplots(figsize=(5.2, 3.3))
    ax.plot(Ras, -np.array(out["edge_minus_peak_um_mean"]), "o-", color=C[0], label="optical edge below peak envelope")
    ax.plot(Ras, out["mean_line_depth_um"], "s--", color=C[1], label="mean line below peaks")
    ax.plot(Ras, out["Rt_um"], "^:", color=C[2], label="Rt (peak-to-valley)")
    ax.set(title="turned surface at the silhouette (2-D partially coherent)",
           xlabel="Ra (µm), nose radius 0.4 mm", ylabel="depth below peak envelope (µm, radius)")
    ax.legend(fontsize=7)
    save(fig, "imaging_feed_marks.png")


def windows_contamination(res, quick):
    o = S.OpticsSettings.from_params(_P)
    x, dx = im.grid(16.384, 0.001)
    t = im.pin_transmission(x, -4.096, 0.0)
    imgr = im.Imager(NA=o.NA, sigma=SIG, n_lam=3, n_src=120 if quick else 200)
    _, I0 = imgr.image(t, dx)
    _, F0 = imgr.image(np.ones_like(t), dx)
    b = F0.mean()
    e0 = im.edge_at(x, I0 / b, 0.5, 0.0)
    d_win = P.v(P.load(), "object.clearance_window_y_mm")
    slot = 0.1
    out = {"window_y_mm": d_win, "speck": {}, "film": {}}
    offs = np.linspace(-0.6, 0.6, 13 if quick else 25)
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.3))
    for i, dsp in enumerate((20, 50, 100)):
        fz = min(1.0, dsp * 1e-3 / (slot + 2 * o.NA * d_win))
        b_flat, b_noflat = [], []
        for off in offs:
            sc = [im.Screen(d_win, im.speck_screen(x, off, dsp))]
            _, Is = imgr.image(t, dx, sc)
            _, Fs = imgr.image(np.ones_like(t), dx, sc)
            Im = (1 - fz) * I0 + fz * Is
            Fm = (1 - fz) * F0 + fz * Fs
            b_flat.append((im.edge_at(x, Im / Fm, 0.5, 0.0) - e0) * 1e3)
            b_noflat.append((im.edge_at(x, Im / F0, 0.5, 0.0) - e0) * 1e3)
        out["speck"][str(dsp)] = {"z_fraction": fz, "max_abs_bias_flat_um": float(np.nanmax(np.abs(b_flat))),
                                  "max_abs_bias_noflat_um": float(np.nanmax(np.abs(b_noflat)))}
        ax[0].plot(offs, b_noflat, "o-", ms=3, color=C[i], label=f"{dsp} µm speck, flat w/o speck")
        ax[0].plot(offs, b_flat, "--", color=C[i], lw=1, label=f"{dsp} µm, flat with speck")
    ax[0].set(title=f"speck on receiver window (Y = {d_win} mm)", xlabel="speck position − edge (mm)",
              ylabel="edge bias (µm)")
    ax[0].legend(fontsize=6)
    # coolant / water film bump: thickness h0 * exp(-x^2/2w^2)
    for i, (h0, w) in enumerate(((0.1, 0.5), (0.5, 0.5), (1.0, 1.0))):
        bb, geo = [], []
        for off in offs:
            sc = [im.Screen(d_win, im.film_screen(x, lambda xx, off=off, h0=h0, w=w: h0 * np.exp(-0.5 * ((xx - off) / w) ** 2)))]
            _, Is = imgr.image(t, dx, sc)
            bb.append((im.edge_at(x, Is / F0, 0.5, 0.0) - e0) * 1e3)
            hp = -h0 * 1e-3 * (-off) / w ** 2 * np.exp(-0.5 * (off / w) ** 2)
            geo.append(-d_win * 0.33 * hp * 1e3)
        out["film"][f"h{h0}_w{w}"] = {"max_abs_bias_um": float(np.nanmax(np.abs(bb))),
                                      "max_abs_geometric_um": float(np.max(np.abs(geo)))}
        ax[1].plot(offs, bb, "o-", ms=3, color=C[i], label=f"film bump {h0} µm, w {w} mm")
        ax[1].plot(offs, geo, ":", color=C[i], lw=1)
    ax[1].set(title="coolant film on window (dotted: d·(n−1)·h′)", xlabel="bump position − edge (mm)",
              ylabel="edge bias (µm)")
    ax[1].legend(fontsize=6)
    save(fig, "imaging_window_contamination.png")
    # window tilt (static shift) and stray light with a naive fixed threshold
    out["window_tilt_shift_um_3mm_1mrad"] = float(im.window_tilt_shift_mm(3.0, 1e-3) * 1e3)
    slope = np.gradient(I0 / b, x)[np.argmin(np.abs(x - e0))]
    out["esf_slope_per_mm_at_50pct"] = float(slope)
    out["veil_1pct_bias_fixed_threshold_um"] = float(0.01 / 2 / slope * 1e3)
    res["windows"] = out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args(argv)
    OUT.mkdir(parents=True, exist_ok=True)
    res = {}
    t = time.time()
    for fn in (validation, esf_and_convergence, defocus_and_na, thick_object, feed_marks,
               windows_contamination):
        print(f"[imaging] {fn.__name__}", flush=True)
        if fn in (validation, defocus_and_na):
            fn(res)
        else:
            fn(res, a.quick)
    res["runtime_s"] = time.time() - t
    (OUT / "imaging.json").write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps(res, indent=1, default=float)[:3000])


if __name__ == "__main__":
    main()
