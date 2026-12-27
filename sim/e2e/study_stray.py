"""Ghosts, stray light and window waviness (issue #16).  All results are predictions.

Ghosts: every pair of reflecting surfaces of the receiver (window, four lenses, sensor
cover glass, field-mask foil, silicon) sends a doubly reflected copy of the shadow to the sensor.  Radiance
is conserved along a ray, so the irradiance of a ghost relative to the image is
R_i R_j x (angles of the ghost that reach a pixel) / (angles of the image), one factor for
X and one for Z.  The angles follow from paraxial ray matrices, clipped at the lens edges
and at every pass of the stop.  The ghost is added to the wave-optical edge image and to
the flat, and the edge is found with the estimator's erf fit.
Waviness: a slope h' of the window thickness turns the light by (n - 1) h' at the distance d
from the object, so the edge appears shifted by d (n - 1) h' (tests/test_stray.py checks it
against the wave model of study_l1).  The receiver's fold mirror turns it by sqrt(2) h'.

References: Fresnel equations at normal incidence; Snell's law and the law of reflection
in paraxial form (Hecht, Optics 5th ed., 6.2.1); conservation of radiance (Boyd,
Radiometry, 1983, ch. 5).
"""
from __future__ import annotations

import argparse
import json

import numpy as np
from scipy import optimize, special

from sim.optics import designs as DS

from . import imaging as im
from . import params as P
from .figstyle import C, OUT, TEXT2, plt, save
from .sensor import integrate_pixels

R_SI = 0.35             # bare silicon at 527 nm, assumed (n ~ 4.1 gives 0.37)
R_AR = 0.005            # broadband coating per surface, typical catalogue value, assumed
N_COVER = 1.5           # TCD1304DG cover glass (datasheet note "n = 1.5")
T_COVER = 0.7           # mm, assumed: the datasheet drawing was not readable
GAP_COVER = 1.0         # mm between glass and chip, assumed
R_FOIL = {"bare steel": 0.6, "blackened": 0.05}   # field-mask foil, assumed
LIT_Z = 8.0             # half height of the light sheet at the object, mm (16 mm lens strips)
LIT_X = 36.0            # half width of the collimated beam, mm (collimator clear aperture 72)


def _G(x):
    return x * special.ndtr(x) + np.exp(-0.5 * x * x) / np.sqrt(2 * np.pi)


def erf_model(u, c, a, u0, s):
    return c + a * s * (_G((u + 0.5 - u0) / s) - _G((u - 0.5 - u0) / s))


def refine_fit(t, u_c, half=10, s0=2.0):
    """Edge position (px) by a least-squares fit of the pixel-integrated erf edge."""
    i = int(round(u_c))
    u = np.arange(max(0, i - half), min(len(t), i + half + 1)).astype(float)
    y = t[u.astype(int)]
    a0 = (y[-3:].mean() - y[:3].mean())
    p0 = [y[:3].mean(), a0, u_c, s0]
    p, _ = optimize.curve_fit(erf_model, u, y, p0=p0, maxfev=200)
    return p[2]


# ---------------------------------------------------------------- paraxial system


def receiver_surfaces(p):
    """[(name, y, curvature, n_before, n_after, half aperture)] along the unfolded axis,
    y in mm from the object plane, plus y of the stop and of the chip."""
    cfg = DS._cfg_from_params(p, None)
    lam = cfg["lam_um"]
    sysm = DS.build_receiver(cfg)["system"]
    out, n = [], 1.0
    y = 0.0
    prev = np.array([cfg["X_axis"], 0.0, 0.0])
    stop = None
    for s in sysm.surfaces:
        y += float(np.linalg.norm(s.origin - prev))
        prev = s.origin
        if s.is_stop:
            stop = y
        elif s.is_image:
            chip = y
        elif s.kind == "refract":
            n2 = float(s.material.n(lam, s.T_C))
            ap = {"L1": 36.0, "L2": 18.0}.get(s.name[:2], 38.0)
            out.append((s.name, y, s.c, n, n2, ap))
            n = n2
    # the cover glass lies in the last space; it moves the focus by t (1 - 1/n), which the
    # focus adjustment takes out, hence the chip moves back by the same amount
    chip += T_COVER * (1 - 1 / N_COVER)
    y1 = chip - GAP_COVER - T_COVER
    out += [("cover.1", y1, 0.0, 1.0, N_COVER, 18.0), ("cover.2", y1 + T_COVER, 0.0, N_COVER, 1.0, 18.0)]
    return out, stop, chip


def refract(c, n1, n2):
    # Snell about the local normal: n1 (s1 + y c) = n2 (s2 + y c), s = dy/dz, either direction
    return np.array([[1, 0], [c * (n1 / n2 - 1), n1 / n2]])


def mirror(c):
    # s2 + y c = -(s1 + y c)
    return np.array([[1, 0], [-2 * c, -1]])


def shift(dz):
    return np.array([[1, dz], [0, 1]])


def path(surfs, stop, chip, i=None, j=None):
    """Ray matrix object -> chip, and the matrices to every aperture on the way
    [(M, half aperture)], for the direct path (i = None) or for the ghost that is
    reflected at surface j and then at surface i < j.  j = len(surfs) is the chip,
    j = len(surfs) + 1 the field-mask foil, which lies on the cover glass."""
    M = np.eye(2)
    clips = []
    y = 0.0

    def go(to):
        nonlocal M, y
        if min(y, to) < stop < max(y, to):
            clips.append((shift(stop - y) @ M, "stop"))
        M = shift(to - y) @ M
        y = to

    n = len(surfs)
    foil = j == n + 1
    y_foil = surfs[n - 2][1]

    def through(k, forward):
        nonlocal M
        _, yk, c, n1, n2, ap = surfs[k]
        go(yk)
        clips.append((M.copy(), "slot" if k == n - 2 else ap))
        M = (refract(c, n1, n2) if forward else refract(c, n2, n1)) @ M

    last = n if j is None else n - 2 if foil else j
    for k in range(last):
        through(k, True)
    if j is not None:
        go(y_foil if foil else chip if j == n else surfs[j][1])
        M = mirror(0.0 if j >= n else surfs[j][2]) @ M
        for k in range(last - 1, i, -1):
            through(k, False)
        go(surfs[i][1])
        M = mirror(surfs[i][2]) @ M
        for k in range(i + 1, n):
            through(k, True)
    go(chip)
    return M, clips


def angle_fraction(M, clips, half_stop, ill, u, lit, phi, half_slot=18.0):
    """Fraction of the arrival angles phi at chip positions u whose ray, traced back,
    comes from the lit object region (a function lit(x) -> 0/1) inside the source's angles
    and passes every aperture."""
    Mi = np.linalg.inv(M)
    U, F = np.meshgrid(u, phi, indexing="ij")
    x = Mi[0, 0] * U + Mi[0, 1] * F
    s = Mi[1, 0] * U + Mi[1, 1] * F
    ok = lit(x) * (np.abs(s) <= ill)
    for K, ap in clips:
        ok = ok * (np.abs(K[0, 0] * x + K[0, 1] * s) <= {"stop": half_stop, "slot": half_slot}.get(ap, ap))
    return ok.sum(axis=1) * (phi[1] - phi[0])


class Ghosts:
    def __init__(self, p, r_glass="fresnel", r_foil=0.05):
        self.p = p
        self.surfs, self.stop, self.chip = receiver_surfaces(p)
        self.hs = P.v(p, "receiver.stop_x_mm") / 2
        self.ill = P.sigma_ill(p) * P.v(p, "receiver.NA_object")
        self.ill_z = P.v(p, "source.aperture_z_mm") / 2 / P.v(p, "collimator.focal_mm")
        self.R = [((n1 - n2) / (n1 + n2)) ** 2 if r_glass == "fresnel" or s.startswith("cover") else r_glass
                  for s, _, _, n1, n2, _ in self.surfs] + [R_SI, r_foil]
        self.names = [s[0] for s in self.surfs] + ["chip", "mask foil"]
        self.M0, self.c0 = path(self.surfs, self.stop, self.chip)
        self.m = self.M0[0, 0]
        n = len(self.surfs)
        self.slot = P.v(p, "receiver.field_mask_slot_um") * 0.5e-3
        self.pairs = [(i, j) for j in range(1, n + 2) for i in range(min(j, n if j <= n else n - 2))]

    def one(self, i, j, u, lit):
        """Irradiance of ghost (i, j) at chip positions u, image of the open field = 1."""
        phi0 = np.linspace(-0.03, 0.03, 2401)
        phi = np.linspace(-0.6, 0.6, 24001)
        M, cl = path(self.surfs, self.stop, self.chip, i, j)
        if abs(np.linalg.det(M)) < 1e-9:
            return np.zeros(len(u))
        main = angle_fraction(self.M0, self.c0, self.hs, self.ill, np.zeros(1), lambda x: np.ones_like(x), phi0)[0]
        mainz = angle_fraction(self.M0, self.c0, self.hs, self.ill_z, np.zeros(1), lambda x: np.ones_like(x), phi0,
                               self.slot)[0]
        fz = angle_fraction(M, cl, self.hs, self.ill_z, np.zeros(1), lambda z: np.abs(z) <= LIT_Z, phi, self.slot)[0] / mainz
        if fz == 0:
            return np.zeros(len(u))
        # second pass on a grid fitted to the arrival angles that count
        f = np.zeros(len(u))
        Mi = np.linalg.inv(M)
        for k, uu in enumerate(u):
            # x = a + b phi must lie in the beam: limits of phi
            a, b = Mi[0, 0] * uu, Mi[0, 1]
            c, d = Mi[1, 0] * uu, Mi[1, 1]
            lo, hi = -1.0, 1.0
            for q0, q1, lim in ((a, b, LIT_X), (c, d, self.ill)):
                if abs(q1) > 1e-12:
                    e = sorted(((-lim - q0) / q1, (lim - q0) / q1))
                    lo, hi = max(lo, e[0]), min(hi, e[1])
                elif abs(q0) > lim:
                    lo, hi = 1.0, -1.0
            if hi <= lo:
                continue
            ph = lo + (np.arange(2000) + 0.5) / 2000 * (hi - lo)
            f[k] = angle_fraction(M, cl, self.hs, self.ill, np.array([uu]), lit, ph)[0]
        return self.R[i] * self.R[j] * f / main * fz


def edge_shift(g_edge, g_open, x_um, E, m_px_per_um):
    """Shift (um, object side, + = towards the light) of the erf-fitted edge when the ghost
    irradiances g_edge(x), g_open(x) are added to the edge image and to the flat."""
    u = np.arange(-40, 41)
    X = lambda uu: uu / m_px_per_um
    I = integrate_pixels(lambda q: np.interp(q, x_um, E), lambda uu: X(uu - 40.0), 81)
    ge, go = np.interp(X(u), x_um, g_edge), np.interp(X(u), x_um, g_open)
    a = refine_fit(I, 40.0)
    b = refine_fit((I + ge) / (1 + go), 40.0)
    return (b - a) / m_px_per_um


def ghosts(p, r_glass, r_foil, h_edges):
    """Per pair: open-field level and edge shift at the axis-relative edge positions
    h_edges (shadow at h < edge, bright above).  `pin_change_um`: how much the total shift
    changes when the shadow is only a 5 mm pin, i.e. what calibrating on pins leaves."""
    G = Ghosts(p, r_glass, r_foil)
    x_mm, E = im.knife_esf(P.v(p, "receiver.NA_object"), P.sigma_ill(p), P.v(p, "source.wavelength_nm"),
                           P.v(p, "source.spectral_fwhm_nm"), 5, 300)
    mpx = abs(G.m) / P.v(p, "sensor.pitch_um")      # px per um on the object
    xl = np.linspace(-90, 90, 37)                   # um around the edge
    tot_e = {h: np.zeros(len(xl)) for h in h_edges}
    tot_o = {h: np.zeros(len(xl)) for h in h_edges}
    tot_p = {h: np.zeros(len(xl)) for h in h_edges}
    rows = []
    for i, j in G.pairs:
        r = {"pair": f"{G.names[i]} / {G.names[j]}", "R_product": G.R[i] * G.R[j], "level": [], "shift_um": []}
        for h in h_edges:
            u = G.m * (h + xl * 1e-3)
            op = G.one(i, j, u, lambda x: np.ones_like(x))
            ed = G.one(i, j, u, lambda x, h=h: (x > h).astype(float))
            tot_p[h] += G.one(i, j, u, lambda x, h=h: ((x > h) | (x < h - 5.0)).astype(float))
            tot_e[h] += ed
            tot_o[h] += op
            r["level"].append(float(op[len(xl) // 2]))
            r["shift_um"].append(edge_shift(ed, op, xl, np.interp(xl, x_mm * 1e3, E), mpx))
        rows.append(r)
    Ex = np.interp(xl, x_mm * 1e3, E)
    total = [edge_shift(tot_e[h], tot_o[h], xl, Ex, mpx) for h in h_edges]
    pin = [edge_shift(tot_p[h], tot_o[h], xl, Ex, mpx) - t for h, t in zip(h_edges, total)]
    left = np.array(total) - np.polyval(np.polyfit(h_edges, total, 7), h_edges)
    level = [float(tot_o[h][len(xl) // 2]) for h in h_edges]
    dark = [float(tot_e[h][0]) for h in h_edges]     # ghost light in the shadow
    return dict(m=G.m, pairs=rows, total_shift_um=total, total_level=level, shadow_level=dark,
                pin_change_um=pin, after_degree7_um=left.tolist())


# ---------------------------------------------------------------- window waviness


def waviness(rng, x, wca_um, pmin=5.0, pmax=50.0):
    """Random height profile (mm) between two pitches, amplitude proportional to the pitch
    (assumed: no spectrum is published), with a given centre-line average (mean absolute
    deviation).  Returns height and slope."""
    W = 400.0
    k = np.arange(1, int(W / pmin) + 1)
    k = k[(W / k <= pmax)]
    ph = rng.uniform(0, 2 * np.pi, len(k))
    a = 1.0 / k
    a = a / np.sqrt(np.sum(a ** 2) / 2)
    arg = 2 * np.pi * np.outer(x, k) / W + ph
    h = (a * np.cos(arg)).sum(1)
    dh = (-a * 2 * np.pi * k / W * np.sin(arg)).sum(1)
    s = wca_um * 1e-3 * np.sqrt(np.pi / 2)          # Gaussian heights: rms = CLA sqrt(pi/2)
    return h * s, dh * s


# US 6 818 308 B2 (display glass), Table 2: filtered centre-line waviness of unpolished
# float glass 0.03-0.45 um at 5-50 mm pitch, polished 0.01 um (its pitch is not given;
# the same band is assumed here)
WCA = {"float, worst sample (0.45 µm)": 0.45, "float, middle sample (0.15 µm)": 0.15,
       "float, best sample (0.03 µm)": 0.03, "polished (0.01 µm)": 0.01}


def fold(p):
    """Fold mirror behind L1: (um on the object per mrad of beam deflection there, mirror
    position per mm of field)."""
    surfs, stop, chip = receiver_surfaces(p)
    y = P.v(p, "receiver.fold_rx_y_mm")
    M0, _ = path(surfs, stop, chip)
    K, yy = np.eye(2), 0.0
    for s in surfs:
        if s[1] >= y:
            break
        K = refract(s[2], s[3], s[4]) @ shift(s[1] - yy) @ K
        yy = s[1]
    K = shift(y - yy) @ K
    return abs((M0 @ np.linalg.inv(K))[0, 1] / M0[0, 0]), abs(K[0, 0])


def waviness_study(p, n_real=200):
    """Largest D error over X = -4..51 mm from a wavy receiver window or fold mirror."""
    d, n = P.v(p, "object.clearance_window_y_mm"), 1.52
    lever, scale = fold(p)
    x = np.arange(-4, 51.01, 0.25)
    xs = (x - x.mean()) / (np.ptp(x) / 2)
    out = {}
    for part in ("window", "fold mirror"):
        for name, w in WCA.items():
            rng = np.random.default_rng(16)
            raw, poly, dense = [], [], []
            for _ in range(n_real):
                if part == "window":     # two independent faces (assumed)
                    b = 2 * d * (n - 1) * (waviness(rng, x, w)[1] + waviness(rng, x, w)[1]) * 1e3
                else:                    # one face, 45 deg incidence, fold axis along X
                    b = 2 * lever * np.sqrt(2) * waviness(rng, x * scale, w)[1] * 1e3
                res = b - np.polynomial.legendre.legval(xs, np.polynomial.legendre.legfit(xs, b, 7))
                grid = np.arange(x[0], x[-1] + 1e-9, 1.0)
                dn = b - np.interp(x, grid, np.interp(grid, x, b))
                raw.append(np.max(np.abs(b)))
                poly.append(np.max(np.abs(res)))
                dense.append(np.max(np.abs(dn)))
            out[f"{part}: {name}"] = {
                "part": part, "cla_um": w, "raw_p50_um": float(np.median(raw)), "raw_p95_um": float(np.percentile(raw, 95)),
                "after_degree7_p50_um": float(np.median(poly)), "after_degree7_p95_um": float(np.percentile(poly, 95)),
                "after_1mm_map_p95_um": float(np.percentile(dense, 95))}
    return dict(window_d_mm=d, n=n, fold_lever_um_per_mrad=lever, cases=out)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args(argv)
    p = P.load()
    h = list(np.linspace(-27, 27, 11 if a.quick else 28))
    res = {"h_mm": h, "X_mm": [x + P.v(p, "receiver.optical_axis_X_mm") for x in h],
           "cases": {f"{g}, {f}": ghosts(p, r, R_FOIL[f], h)
                     for g, r in (("uncoated", "fresnel"), ("coated", R_AR)) for f in R_FOIL},
           "waviness": waviness_study(p, 50 if a.quick else 400)}
    (OUT / "stray.json").write_text(json.dumps(res, indent=1, default=float))
    figure(res)
    for k, g in res["cases"].items():
        mx = lambda q: round(2 * float(np.max(np.abs(g[q]))), 3)
        print(k, "| level", np.round(np.max(g["total_level"]), 4), "shadow", np.round(np.max(g["shadow_level"]), 4),
              "| D error raw", mx("total_shift_um"), "after degree 7", mx("after_degree7_um"), "pin vs shaft", mx("pin_change_um"))
        for r in sorted(g["pairs"], key=lambda r: -np.max(np.abs(r["shift_um"])))[:6]:
            print("  ", r["pair"], "level", round(max(r["level"]), 5), "shift", round(float(np.max(np.abs(r["shift_um"]))), 3))
    for k, r in res["waviness"]["cases"].items():
        print(k, {q: round(w, 2) for q, w in r.items() if q != "part"})


def figure(res):
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.9))
    X = res["X_mm"]
    for i, (k, g) in enumerate(res["cases"].items()):
        ax[0].plot(X, 2 * np.array(g["total_shift_um"]), "-", color=C[i], label=k + " foil")
        ax[0].plot(X, 2 * np.array(g["after_degree7_um"]), ":", color=C[i])
    ax[0].axhline(0, color=TEXT2, lw=0.8)
    ax[0].set(title="ghosts: error on D before (solid) and\nafter (dotted) calibration", xlabel="edge position X (mm)", ylabel="D error (µm)")
    ax[0].legend(fontsize=7)
    top = sorted(res["cases"]["uncoated, blackened"]["pairs"], key=lambda r: -np.max(r["level"]))[:8]
    y = np.arange(len(top))[::-1]
    ax[1].barh(y, [np.max(r["level"]) * 100 for r in top], color=C[0])
    ax[1].set_yticks(y, [r["pair"] for r in top], fontsize=7)
    ax[1].set(title="strongest ghosts, uncoated, blackened foil", xlabel="level, % of the open beam (largest over the field)")
    cs = res["waviness"]["cases"]
    for i, part in enumerate(("window", "fold mirror")):
        r = [c for c in cs.values() if c["part"] == part]
        w = [c["cla_um"] for c in r]
        ax[2].loglog(w, [c["after_degree7_p50_um"] for c in r], "o-", color=C[i], label=f"{part}, degree-7 calibration")
        ax[2].loglog(w, [c["after_1mm_map_p95_um"] for c in r], "s:", ms=4, color=C[i], label=f"{part}, map every 1 mm (p95)")
    ax[2].axhline(3, color=TEXT2, ls="--", lw=0.8)
    ax[2].text(0.0105, 3.2, "target 3 µm", fontsize=7, color=TEXT2)
    ax[2].set(title="glass waviness: largest D error over the field\n(polished 0.01, float 0.03–0.45 µm)",
              xlabel="centre-line waviness, 5–50 mm pitch (µm)", ylabel="D error (µm)")
    ax[2].legend(fontsize=6)
    save(fig, "stray.png")


if __name__ == "__main__":
    main()
