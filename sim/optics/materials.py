"""Refractive-index, dn/dT and CTE models for the IntuiSCAN optics.

Every coefficient is labelled with its source.  Wavelengths in micrometres inside the
dispersion formulas, temperatures in degC, all dn/dT values are *relative to air*
(the quantity that enters an in-air lens) unless stated otherwise.

Sources
-------
[SCHOTT-BK7]  SCHOTT AG, optical glass data sheet N-BK7 (517642.251), Sellmeier
              B1..C3 and thermal constants D0, D1, D2, E0, E1, lambda_TK;
              CTE alpha(-30/+70 C) = 7.1e-6/K.  Values as published in the SCHOTT
              glass catalogue (also reproduced on refractiveindex.info,
              "specs/schott/optical/N-BK7").
[CDGM-K9L]    CDGM Glass Co., H-K9L catalogue entry (nd 1.51680, vd 64.20).  H-K9L is
              catalogue-equivalent to N-BK7 (same nd/vd code 517642).  We model it
              with the N-BK7 Sellmeier; the nd difference is < 1e-4 (calculated from
              the two catalogue nd values, which are both 1.51680).  CDGM thermal data
              are *unverified* here; the SCHOTT values are used.
[SULTANOVA]   N. Sultanova, S. Kasarova, I. Nikolov, "Dispersion properties of optical
              polymers", Acta Physica Polonica A 116, 585-587 (2009):
              PMMA n^2 - 1 = 1.1819 l^2 / (l^2 - 0.011313), l in um (0.437-1.052 um).
[PMMA-THERM]  dn/dT of PMMA: -1.05e-4/K ... -1.3e-4/K at room temperature
              (e.g. Waxler, Horowitz, Feldman, Appl. Opt. 18, 101 (1979) report
              about -1.05e-4/K at 633 nm; polymer optics handbooks quote -1.1e-4 to
              -1.3e-4).  CTE: Evonik PLEXIGLAS GS/XT product data, 0.07 mm/(m K) =
              70e-6/K (0-50 C); handbooks give 60-90e-6/K.  Nominal values used here:
              dn/dT = -1.1e-4/K (range -1.3e-4..-0.9e-4), alpha = 70e-6/K (60..80).
[EPOXY]       Clear casting epoxies: no single datasheet applies; ranged, *assumed*.
              Typical optical epoxies (EPO-TEK 301/302-3M, Norland NOA-series
              datasheets) give nd 1.50-1.57; CTE below Tg 50-70e-6/K (rising 2-3x
              above Tg, which for room-cure casting resins can be 40-60 C);
              dn/dT -0.8e-4..-1.5e-4/K.  Nominal: n(525) = 1.545, Abbe 40,
              dn/dT = -1.0e-4/K, alpha = 60e-6/K.  *unverified* - measure a coupon.
[AIR]         Edlen / Ciddor standard air; n_air(525 nm, 20 C, 101.325 kPa) ~ 1.000278.
              The lens model works in relative indices (air = 1), consistent with
              catalogue relative indices.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np

T_REF_C = 20.0


@dataclass(frozen=True)
class Material:
    name: str
    kind: str                      # "sellmeier1", "sellmeier_sultanova", "cauchy_abbe"
    coeffs: tuple
    alpha_per_K: float             # linear CTE
    dndT_fn: object = None         # callable(lam_um, n) -> dn/dT relative (1/K); or None
    dndT_const: float = 0.0
    source: str = ""
    note: str = ""

    def n(self, lam_um, T_C=T_REF_C):
        lam = np.asarray(lam_um, dtype=float)
        n0 = self._n20(lam)
        return n0 + self.dndT(lam, n0) * (np.asarray(T_C, dtype=float) - T_REF_C)

    def _n20(self, lam):
        if self.kind == "sellmeier1":
            B1, B2, B3, C1, C2, C3 = self.coeffs
            l2 = lam * lam
            return np.sqrt(1 + B1 * l2 / (l2 - C1) + B2 * l2 / (l2 - C2) + B3 * l2 / (l2 - C3))
        if self.kind == "sellmeier_sultanova":
            A, B = self.coeffs
            l2 = lam * lam
            return np.sqrt(1 + A * l2 / (l2 - B))
        if self.kind == "cauchy_abbe":
            # n(l) = A + B/l^2 fitted to nd at 587.6 nm and Abbe vd (F 486.1, C 656.3)
            nd, vd = self.coeffs
            lF, lC, ld = 0.4861327, 0.6562725, 0.5875618
            B = (nd - 1) / vd / (1 / lF**2 - 1 / lC**2)
            A = nd - B / ld**2
            return A + B / lam**2
        raise ValueError(self.kind)

    def dndT(self, lam_um, n=None):
        lam = np.asarray(lam_um, dtype=float)
        if self.dndT_fn is not None:
            if n is None:
                n = self._n20(lam)
            return self.dndT_fn(lam, n)
        return np.full_like(lam, self.dndT_const, dtype=float)

    def focal_ppm_per_K(self, lam_um=0.525):
        """Thin-lens focal-length temperature coefficient df/(f dT) = alpha - (dn/dT)/(n-1).

        Reference: f = R/(n-1) (lensmaker, thin lens); R scales with alpha
        (free thermal expansion), n with dn/dT.  Result in ppm/K.
        """
        n = float(self._n20(np.asarray(lam_um)))
        return 1e6 * (self.alpha_per_K - float(self.dndT(np.asarray(lam_um), n)) / (n - 1))


def _schott_dndT_bk7(lam, n):
    # [SCHOTT-BK7] absolute dn/dT formula at T = 20 C (dT = 0):
    # dn_abs/dT = (n^2-1)/(2n) * (D0 + E0/(l^2 - lTK^2)),   D1, D2, E1 terms vanish at dT=0
    D0, E0, lTK = 1.86e-6, 4.34e-7, 0.17
    dn_abs = (n * n - 1) / (2 * n) * (D0 + E0 / (lam * lam - lTK * lTK))
    # relative = absolute - n * dn_air/dT ; dn_air/dT ~ -0.93e-6/K at 20 C, 1 atm [AIR]
    return dn_abs + n * 0.93e-6


N_BK7 = Material(
    "N-BK7", "sellmeier1",
    (1.03961212, 0.231792344, 1.01046945, 0.00600069867, 0.0200179144, 103.560653),
    alpha_per_K=7.1e-6, dndT_fn=_schott_dndT_bk7, source="[SCHOTT-BK7]")

H_K9L = Material(
    "H-K9L", N_BK7.kind, N_BK7.coeffs, alpha_per_K=7.1e-6, dndT_fn=_schott_dndT_bk7,
    source="[CDGM-K9L] modelled with [SCHOTT-BK7]",
    note="Commodity 'K9' lenses: material grade/annealing unknown; index tolerance "
         "assumed +-1e-3 (sourcing to confirm).")

PMMA = Material(
    "PMMA", "sellmeier_sultanova", (1.1819, 0.011313), alpha_per_K=70e-6,
    dndT_const=-1.1e-4, source="[SULTANOVA] dispersion, [PMMA-THERM] thermal")

EPOXY = Material(
    "clear casting epoxy (nominal)", "cauchy_abbe", (1.540, 40.0), alpha_per_K=60e-6,
    dndT_const=-1.0e-4, source="[EPOXY] assumed, ranged",
    note="ranges: nd 1.50-1.57, alpha 50-70e-6/K below Tg, dn/dT -0.8e-4..-1.5e-4/K")

AIR = Material("air", "sellmeier_sultanova", (0.0, 0.0), alpha_per_K=0.0, source="[AIR] relative index 1")

MATERIALS = {"N-BK7": N_BK7, "H-K9L": H_K9L, "K9": H_K9L, "PMMA": PMMA,
             "EPOXY": EPOXY, "AIR": AIR}

# thermal ranges used by the thermal study (lo, nominal, hi)
THERMAL_RANGES = {
    "H-K9L": {"alpha": (7.1e-6, 7.1e-6, 7.1e-6), "dndT": (1.8e-6, None, 3.0e-6)},
    "PMMA": {"alpha": (60e-6, 70e-6, 80e-6), "dndT": (-1.3e-4, -1.1e-4, -0.9e-4)},
    "EPOXY": {"alpha": (50e-6, 60e-6, 70e-6), "dndT": (-1.5e-4, -1.0e-4, -0.8e-4)},
}

# Mount materials (linear CTE, 1/K)
# Aluminium 6060-T66: 23.4e-6/K (EN 755-2 / alloy datasheets, e.g. Aalco, 20-100 C) [sourced]
# PETG: 60-70e-6/K (e.g. Eastman Eastar 6763 datasheet ~ 68e-6/K; printed parts vary) [sourced, ranged]
MOUNTS = {"aluminium_6060": 23.4e-6, "PETG": 68e-6, "steel": 11.5e-6,
          "none": 0.0}   # "none": holder referenced at the optical-axis height (no X lift)


def get(name: str) -> Material:
    key = name.upper().replace(" ", "")
    for k, v in MATERIALS.items():
        if k.upper() == key:
            return v
    if "K9" in key or "BK7" in key:
        return H_K9L
    if "PMMA" in key or "ACRYL" in key:
        return PMMA
    if "EPOX" in key:
        return EPOXY
    raise KeyError(name)
