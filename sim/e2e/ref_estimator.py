"""Minimal Python port of the edge estimator — FOR CROSS-CHECKING ONLY.

The final numbers of the simulation come from the Rust estimator
(`target/release/intuiscan`, see sim/e2e/pipeline.py).  This port follows the same
published pipeline (docs/formats/raw-v1.md, edges-v1.md, crates/intuiscan-core docs):
OB clamp -> dark/flat correction -> coarse hysteresis segmentation -> refinement by
  thr: linear interpolation of the 50 % level between local plateaus,
  fit: least-squares pixel-integrated erf ESF (Gaussian LSF) with free levels,
  tpl: least-squares fit of a template ESF (nominal optics, NOT the truth).
It never opens truth.json.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy import optimize, special

from .scenes import read_capture


def _light(meta, fr):
    a0, a1 = meta["dark_ref_pixels"]
    ob = fr[:, a0:a1].astype(float).mean(axis=1, keepdims=True)
    act = fr[:, meta["active_first"]:meta["active_first"] + meta["active_count"]].astype(float)
    return (ob - act) if meta.get("polarity", "inverted") == "inverted" else (act - ob)


class Corrector:
    def __init__(self, dark=None, flat=None):
        self.dark = dark
        self.flat = flat

    @classmethod
    def from_capture(cls, path, meta):
        path = Path(path)
        d = f = None
        if meta.get("dark_capture"):
            m, fr, _ = read_capture(path / meta["dark_capture"])
            d = _light(m, fr).mean(axis=0)
        if meta.get("flat_capture"):
            m, fr, _ = read_capture(path / meta["flat_capture"])
            f = _light(m, fr).mean(axis=0)
        return cls(d, f)

    def apply(self, L):
        if self.dark is not None:
            L = L - self.dark
        if self.flat is not None:
            ref = self.flat - (self.dark if self.dark is not None else 0)
            return L / np.maximum(ref, 1.0)
        return L / np.percentile(L, 99)


def coarse(t, lo=0.3, hi=0.7):
    s = np.convolve(t, np.ones(3) / 3, mode="same")
    state = None
    out = []
    last = None
    for i, v in enumerate(s):
        if v < lo:
            if state == "hi":
                out.append((0.5 * (last + i), -1))
            state = "lo"
            last = i
        elif v > hi:
            if state == "lo":
                out.append((0.5 * (last + i), +1))
            state = "hi"
            last = i
        elif state is not None and ((state == "hi" and v >= 0.5) or (state == "lo" and v <= 0.5)):
            last = i
    return out


def _G(x):
    return x * special.ndtr(x) + np.exp(-0.5 * x * x) / np.sqrt(2 * np.pi)


def erf_model(u, c, a, u0, s):
    return c + a * s * (_G((u + 0.5 - u0) / s) - _G((u - 0.5 - u0) / s))


def refine_thr(t, u_c, pol, plateau=(12, 30)):
    n = len(t)
    i = int(round(u_c))
    lo_idx = np.arange(max(0, i - plateau[1]), max(0, i - plateau[0]))
    hi_idx = np.arange(min(n, i + plateau[0]), min(n, i + plateau[1]))
    if len(lo_idx) < 3 or len(hi_idx) < 3:
        return np.nan
    a, b = np.median(t[lo_idx]), np.median(t[hi_idx])
    lev = 0.5 * (a + b)
    w = np.arange(max(1, i - 10), min(n - 1, i + 10))
    s = t[w] - lev
    cross = np.nonzero(np.sign(s[:-1]) * np.sign(s[1:]) <= 0)[0]
    if len(cross) == 0:
        return np.nan
    k = cross[np.argmin(np.abs(w[cross] - u_c))]
    j = w[k]
    return j + (lev - t[j]) / (t[j + 1] - t[j])


def refine_fit(t, u_c, pol, half=10, s0=2.0):
    i = int(round(u_c))
    u = np.arange(max(0, i - half), min(len(t), i + half + 1)).astype(float)
    y = t[u.astype(int)]
    a0 = (y[-3:].mean() - y[:3].mean())
    p0 = [y[:3].mean(), a0, u_c, s0]
    try:
        p, cov = optimize.curve_fit(erf_model, u, y, p0=p0, maxfev=200)
        r = y - erf_model(u, *p)
        return p[2], float(np.sqrt(cov[2, 2])) if np.isfinite(cov[2, 2]) else np.nan, p
    except Exception:
        return np.nan, np.nan, None


class TemplateFit:
    """Template ESF (pixel units) from nominal design optics: E(d), d = u - u0 for a
    dark->bright edge."""

    def __init__(self, d, E):
        self.d, self.E = d, E

    @classmethod
    def nominal(cls, params):
        from . import params as P
        from .scenes import OpticsSettings, knife_table
        from .sensor import integrate_pixels
        o = OpticsSettings.from_params(params)
        s, E = knife_table(o, 0.0)
        mpx = abs(P.v(params, "receiver.magnification")) / (P.v(params, "sensor.pitch_um") * 1e-3)
        d = np.arange(-40, 40.001, 0.05)
        sub = (np.arange(8) + 0.5) / 8 - 0.5
        Ed = np.interp((d[:, None] + sub[None, :]) / mpx, s, E).mean(axis=1)
        return cls(d, Ed)

    def __call__(self, u, c, a, u0, pol):
        dd = (u - u0) * pol
        return c + a * np.interp(dd, self.d, self.E)

    def refine(self, t, u_c, pol, half=14):
        i = int(round(u_c))
        u = np.arange(max(0, i - half), min(len(t), i + half + 1)).astype(float)
        y = t[u.astype(int)]
        f = lambda uu, c, a, u0: self(uu, c, a, u0, pol)
        try:
            p, cov = optimize.curve_fit(f, u, y, p0=[0.0, 1.0, u_c], maxfev=200)
            return p[2], float(np.sqrt(abs(cov[2, 2])))
        except Exception:
            return np.nan, np.nan


def estimate(path, method="fit", params=None, template=None):
    """Run the port on a capture directory -> list of dict rows (edges-v1 fields)."""
    path = Path(path)
    meta, fr, aux = read_capture(path)
    corr = Corrector.from_capture(path, meta)
    L = _light(meta, fr)
    z_k = meta.get("z_um_per_count")
    cpr = meta.get("theta_counts_per_rev")
    if method == "tpl" and template is None:
        from . import params as P
        template = TemplateFit.nominal(params or P.load())
    rows = []
    for k in range(len(fr)):
        t = corr.apply(L[k])
        for (u_c, pol) in coarse(t):
            sig = np.nan
            if method == "thr":
                u0 = refine_thr(t, u_c, pol)
            elif method == "fit":
                u0, sig, _ = refine_fit(t, u_c, pol)
            else:
                u0, sig = template.refine(t, u_c, pol)
            a = aux[k]
            rows.append(dict(frame=k, t_us=int(a["t_us"]),
                             z_mm=(int(a["z_counts"]) * z_k * 1e-3) if z_k else 0.0,
                             theta_rad=(int(a["theta_counts"]) % cpr / cpr * 2 * np.pi) if cpr else np.nan,
                             u_px=u0, sigma_px=sig, polarity=pol, method=method, flags=0))
    return rows
