"""Task 2 — L1 surface errors as a phase screen at its real distance from the object.

The stop is the Fourier plane of L1, so ripple of period p deflects light by lam/p.
We test the claim:  lam/p >> NA  -> filtered (light loss only);  low-order form error
-> static distortion (calibratable);  mid band (lam/p <~ NA, period ~ footprint) ->
blur/bias.  Model: Imager with a Screen at d = L1_y (paraxial angular spectrum, exact
for free space + ideal lenses).  Results are predictions.
"""
from __future__ import annotations

import argparse
import json
import time

import numpy as np

from . import imaging as im
from . import params as P
from .figstyle import C, OUT, TAG, TEXT2, plt, save

N_GLASS = {"K9": 1.5195, "PMMA": 1.4934, "epoxy": 1.55, "SLA resin": 1.52}


def _setup(quick):
    p = P.load()
    d = P.v(p, "receiver.L1_y_mm")
    NA = P.v(p, "receiver.NA_object")
    imgr = im.Imager(NA=NA, sigma=P.sigma_ill(p), lam0_nm=P.v(p, 'source.wavelength_nm'), fwhm_nm=P.v(p, 'source.spectral_fwhm_nm'), n_lam=3, n_src=90 if quick else 180)
    x, dx = im.grid(16.384, 0.001)
    return p, d, NA, imgr, x, dx


def edge_bias_screen(imgr, x, dx, d, h_fn, x0s, n_glass=1.52, ref=None):
    """50 % edge position minus the unscreened position, for edges at x0s.
    h_fn(x) = surface height (mm) on L1 in object-referred coordinates."""
    t0 = im.pin_transmission(x, -4.096, 0.0)
    if ref is None:
        _, I0 = imgr.image(t0, dx)
        _, F0 = imgr.image(np.ones_like(t0), dx)
        ref = (im.edge_at(x, I0 / F0.mean(), 0.5, 0.0), F0.mean())
    e0, b = ref
    out, loss = [], []
    for x0 in x0s:
        # move the screen instead of the edge (same thing for a shift-invariant system)
        scr = im.Screen(d, lambda lam, x0=x0: np.exp(1j * 2 * np.pi / lam * (n_glass - 1) * h_fn(x + x0)))
        _, I = imgr.image(t0, dx, [scr])
        bright = I[(x > 1.5) & (x < 3.5)].mean()
        out.append(im.edge_at(x, I / bright, 0.5, 0.0) - e0)
        loss.append(1 - bright / b)
    return np.array(out), np.array(loss), ref


def sine_transfer(res, quick):
    p, d, NA, imgr, x, dx = _setup(quick)
    W = len(x) * dx
    ns = [2, 4, 8, 16, 32, 64, 96, 128, 192, 256, 384, 512, 768] if quick else \
        [1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 40, 48, 64, 80, 96, 128, 160, 192, 256, 320, 384, 512, 640, 768]
    a = 20e-6  # 20 nm surface amplitude
    n = N_GLASS["K9"]
    pers, B, Bgeo, L = [], [], [], []
    ref = None
    for k in ns:
        per = W / k
        h = lambda xx, per=per: a * np.sin(2 * np.pi * xx / per)
        x0s = np.linspace(0, per, 9)[:-1]
        b, loss, ref = edge_bias_screen(imgr, x, dx, d, h, x0s, n, ref)
        pers.append(per)
        B.append(0.5 * np.ptp(b) * 1e3)
        Bgeo.append(d * (n - 1) * a * 2 * np.pi / per * 1e3)
        L.append(float(np.mean(loss)))
    pers, B, Bgeo = np.array(pers), np.array(B), np.array(Bgeo)
    lam = P.v(p, 'source.wavelength_nm') * 1e-6
    res["sine"] = {"amplitude_nm": 20, "d_mm": d, "n": n, "period_mm": pers.tolist(),
                   "bias_amp_um": B.tolist(), "geometric_um": Bgeo.tolist(), "light_loss": L,
                   "p_at_lam_over_p_eq_NA_mm": lam / NA, "p_at_2NA_mm": lam / (2 * NA),
                   "p_at_(1+sigma)NA_mm": lam / ((1 + imgr.sigma) * NA), "sigma": imgr.sigma, "footprint_mm": 2 * NA * d}
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.4))
    ax[0].loglog(pers, B, "o-", ms=4, color=C[0], label="wave model (bias amplitude)")
    ax[0].loglog(pers, Bgeo, ":", color=C[1], label="geometric: d·(n−1)·h′ (prism)")
    for v, lab in ((lam / ((1 + imgr.sigma) * NA), "λ/p=(1+σ)NA"), (lam / NA, "λ/p=NA"), (2 * NA * d, "footprint 2·NA·d")):
        ax[0].axvline(v, color=TEXT2, lw=0.8, ls="--")
        ax[0].text(v, ax[0].get_ylim()[0] * 1.5 if False else 1e-3, lab, rotation=90, fontsize=6, color=TEXT2,
                   va="bottom", ha="right")
    ax[0].set(title=f"edge bias per 20 nm sinusoidal ripple on L1 (d = {d:g} mm)",
              xlabel="ripple period p on L1 (mm)", ylabel="bias amplitude (µm)")
    ax[0].legend(fontsize=7)
    ax[1].semilogx(pers, np.array(L) * 100, "o-", ms=4, color=C[2])
    ax[1].set(title="light loss of the open beam", xlabel="ripple period p (mm)", ylabel="loss (%)")
    save(fig, f"l1_ripple_transfer{TAG}.png")
    return pers, B


def technologies(res, quick, pers=None, B=None):
    """Random screens with band-limited PSDs for candidate L1 technologies."""
    p, d, NA, imgr, x, dx = _setup(quick)
    W = len(x) * dx
    rng = np.random.default_rng(7)
    span = 4.0 if quick else 8.0
    step = 0.08 if quick else 0.04
    x0s = np.arange(0, span, step)

    def band(pmin, pmax, rms_nm, kind="flat"):
        k = np.arange(1, len(x) // 2)
        per = W / k
        sel = (per >= pmin) & (per <= pmax)
        amp = np.zeros(len(k))
        amp[sel] = 1.0
        ph = rng.uniform(0, 2 * np.pi, len(k))
        hh = (amp[None, :] * np.cos(2 * np.pi * k[None, :] * (x[:, None] - x[0]) / W + ph[None, :])).sum(1) \
            if sel.sum() < 400 else None
        if hh is None:
            spec = np.zeros(len(x), complex)
            spec[1:len(k) + 1] = amp * np.exp(1j * ph)
            hh = np.fft.ifft(spec).real
        hh = hh / hh.std() * rms_nm * 1e-6
        return hh

    def fresnel(pf, dead=0.03):
        idx = np.floor((x - x[0]) / pf).astype(int)
        ph = rng.uniform(0, 2 * np.pi, idx.max() + 2)
        frac = np.mod(x - x[0], pf) / pf
        # residual phase: random constant per facet (step height not an integer number of
        # waves), expressed as an equivalent height; dead zones (draft) opaque
        return ph[idx] / (2 * np.pi) * 525e-6 / 0.49, (frac > dead)

    techs = {
        "polished K9, mid-spatial 1-10 mm, 5 nm rms": (band(1, 10, 5), N_GLASS["K9"], None),
        "CNC-turned PMMA tool marks 10-50 µm, 50 nm rms": (band(0.01, 0.05, 50), N_GLASS["PMMA"], None),
        "SLA layer lines 25-50 µm, 200 nm rms (coated)": (band(0.025, 0.05, 200), N_GLASS["SLA resin"], None),
        "cast-epoxy waviness 1-10 mm, 200 nm rms": (band(1, 10, 200), N_GLASS["epoxy"], None),
        "mid band 0.1-1 mm, 20 nm rms": (band(0.1, 1.0, 20), N_GLASS["K9"], None),
    }
    hf, amp_mask = fresnel(0.4)
    out = {}
    fig, ax = plt.subplots(figsize=(7.5, 3.6))
    t0 = im.pin_transmission(x, -4.096, 0.0)
    _, I0 = imgr.image(t0, dx)
    _, F0 = imgr.image(np.ones_like(t0), dx)
    ref = (im.edge_at(x, I0 / F0.mean(), 0.5, 0.0), F0.mean())
    for i, (name, (h, n, _)) in enumerate(techs.items()):
        hfun = lambda xx, h=h: np.interp(np.mod(xx - x[0], W) + x[0], x, h)
        b, loss, _ = edge_bias_screen(imgr, x, dx, d, hfun, x0s, n, ref)
        # calibration with reference edges every 'cal' mm removes a smooth part: fit a
        # cubic spline with knots at the calibration spacing (here 2 mm and 5 mm)
        resid = {}
        for cal in (1.0, 2.0, 5.0):
            knots = np.arange(x0s[0], x0s[-1] + 1e-9, cal)
            if len(knots) < 2:
                knots = np.array([x0s[0], x0s[-1]])
            sm = np.interp(x0s, knots, np.interp(knots, x0s, b))
            resid[str(cal)] = float(np.std(b - sm) * 1e3)
        # depth stability: same screen with the object 1 mm further away (d + 1)
        b2, _, _ = edge_bias_screen(imgr, x, dx, d + 1.0, hfun, x0s[::4], n, ref)
        out[name] = {"bias_rms_um": float(np.std(b) * 1e3), "bias_pp_um": float(np.ptp(b) * 1e3),
                     "residual_rms_um_after_cal_spacing_mm": resid,
                     "change_per_mm_depth_um_rms": float(np.std(b2 - b[::4]) * 1e3),
                     "light_loss": float(np.mean(loss)), "height_rms_nm": float(np.std(h) * 1e6)}
        ax.plot(x0s, (b - b.mean()) * 1e3, lw=1.1, color=C[i % len(C)], label=name)
        print(f"  L1 {name}: rms {np.std(b)*1e3:.3f} µm", flush=True)
    # Fresnel lens: phase steps + dead zones
    scr_amp = amp_mask.astype(float)

    def fres_bias(x0s):
        bb, ll = [], []
        for x0 in x0s:
            sh = int(round(x0 / dx))
            s = lambda lam, sh=sh: np.roll(scr_amp * np.exp(1j * 2 * np.pi / lam * 0.49 * hf), -sh)
            _, I = imgr.image(t0, dx, [im.Screen(d, s)])
            br = I[(x > 1.5) & (x < 3.5)].mean()
            bb.append(im.edge_at(x, I / br, 0.5, 0.0) - ref[0])
            ll.append(1 - br / ref[1])
        return np.array(bb), np.array(ll)
    bf, lf = fres_bias(x0s)
    name = "PMMA Fresnel facets 0.4 mm (random step phase, 3 % dead zone)"
    out[name] = {"bias_rms_um": float(np.std(bf) * 1e3), "bias_pp_um": float(np.ptp(bf) * 1e3),
                 "light_loss": float(np.mean(lf))}
    ax.plot(x0s, (bf - bf.mean()) * 1e3, lw=1.1, color=C[6], label=name)
    ax.set(title="edge bias vs edge position for L1 technologies (one realisation each)",
           xlabel="edge position on the field (mm)", ylabel="bias − mean (µm)")
    ax.legend(fontsize=6, loc="upper right")
    save(fig, f"l1_technologies{TAG}.png")
    res["technologies"] = out
    # requirement: max surface ripple amplitude per band so that the uncalibrated part
    # of the edge bias stays below 0.1 µm (one tenth of the 1.5 µm radius budget share)
    if pers is not None:
        req = {}
        pf = P.v(p, "source.wavelength_nm") * 1e-6 / ((1 + P.sigma_ill(p)) * NA)
        for lo, hi, label in ((0.005, pf, f"p < {pf*1e3:.0f} µm (filtered band)"),
                              (pf, 0.5, f"{pf*1e3:.0f} µm - 0.5 mm (mid band)"),
                              (0.5, 5.0, "0.5 - 5 mm (mid/low, below calibration spacing)"),
                              (5.0, 20.0, "> 5 mm (low order, calibrated if stable)")):
            sel = (pers >= lo) & (pers < hi)
            if sel.any():
                Bmax = float(np.max(np.array(B)[sel])) / 20.0     # µm per nm
                req[label] = {"bias_um_per_nm_max": Bmax,
                              "max_amplitude_nm_for_0.1um": (0.1 / Bmax) if Bmax > 0 else None}
        res["requirement"] = req


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args(argv)
    OUT.mkdir(parents=True, exist_ok=True)
    res = {}
    t = time.time()
    pers, B = sine_transfer(res, a.quick)
    technologies(res, a.quick, pers, B)
    res["runtime_s"] = time.time() - t
    (OUT / f"l1{TAG}.json").write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps(res, indent=1, default=float)[:4000])


if __name__ == "__main__":
    main()
