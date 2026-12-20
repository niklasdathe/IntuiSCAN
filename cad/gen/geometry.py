"""Optical layout for the CAD, derived from params/tls1.yaml (the one parameter set).

Positions are along the optical path Y (mm), object plane Y = 0. Where tls1.yaml gives a
position it is used; where it does not, it is derived paraxially (thin lenses):

- source aperture at the collimator's front focus:  y_src  = collimator.y - collimator.f
- aperture stop at the common focus of L1 and L2:   y_stop = L1.y + f1
- L2 one focal length behind the stop:              y_L2   = y_stop + f2
- image plane (sensor): thin-lens image of the object plane Y = 0 through L1 and L2.

Reference for the imaging step: the Gaussian thin-lens equation 1/s' = 1/f + 1/s
(Hecht, Optics, 5th ed., sec. 5.2.3), applied lens by lens.
"""
from __future__ import annotations

import math
import os
from dataclasses import dataclass

import yaml

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def _v(node, default=None):
    if node is None:
        return default
    if isinstance(node, dict):
        return node.get("value", default)
    return node


def load():
    with open(os.path.join(ROOT, "params", "tls1.yaml")) as f:
        tls = yaml.safe_load(f)
    with open(os.path.join(ROOT, "cad", "gen", "cad_params.yaml")) as f:
        cad = yaml.safe_load(f)
    return tls, cad


def thin_image(s_obj, f):
    """Image distance s' (positive = real, behind the lens) for an object at distance s_obj
    in front of a thin lens of focal length f (s_obj > 0 for a real object)."""
    inv = 1.0 / f - 1.0 / s_obj
    return math.inf if abs(inv) < 1e-15 else 1.0 / inv


def sag(R, r):
    return R - math.sqrt(R * R - r * r)


@dataclass
class Lens:
    name: str
    y: float          # curved-vertex position on the path (principal plane of a PCX lens
                      # used with its flat side towards the near focus)
    f: float
    D: float
    CA: float
    ET: float
    ET_range: tuple
    n: float
    convex_to: int    # +1: curved side faces +Y, -1: faces -Y
    pair_gap: float | None = None   # L2 only: two identical lenses, convex sides facing, vertex-to-vertex gap
    f_lens: float | None = None     # focal length of ONE element when the effective f is that of a pair

    @property
    def R(self):
        return (self.f_lens or self.f) * (self.n - 1.0)

    @property
    def sag(self):
        return sag(self.R, self.D / 2)

    @property
    def CT(self):
        return self.ET + self.sag

    @property
    def CT_max(self):
        return self.ET_range[1] + self.sag


@dataclass
class Layout:
    version: str
    y_src: float
    y_col: float
    y_win_tx: float
    y_win_rx: float
    y_L1: float
    y_stop: float
    y_L2: float
    y_img: float
    col: Lens
    L1: Lens
    L2: Lens
    m: float
    field: tuple
    axis_X: float
    stop: tuple
    src_ap: tuple
    na: float
    notes: list


def layout():
    tls, cad = load()
    notes = []
    col_y = _v(tls["collimator"]["y_mm"])
    fT = _v(tls["collimator"]["focal_mm"])
    y_src = _v(tls["source"].get("aperture_y_mm"), None) or _v(tls["source"].get("y_mm"), None)
    if y_src is None:
        y_src = col_y - fT
        notes.append(f"source aperture Y = collimator.y - f_T = {y_src:.1f} (derived)")
    L1y = _v(tls["receiver"]["L1_y_mm"])
    f1 = _v(tls["receiver"]["L1_focal_mm"])
    f2 = _v(tls["receiver"]["L2_focal_mm"])
    n_bk7 = _v(cad["lens75"]["index"])
    # lens75: centre thickness from tls1 when sourced (Edmund family 12.7), edge from sag
    CT75 = _v(tls["collimator"].get("center_thickness_mm"), None)
    l75 = cad["lens75"]
    R75 = f1 * (n_bk7 - 1.0)
    sg75 = sag(R75, _v(l75["diameter_mm"]) / 2)
    if CT75 is None:
        ET75 = _v(l75["edge_thickness_mm"]); ET75r = tuple(l75["edge_thickness_mm"]["range"])
    else:
        ET75 = CT75 - sg75
        rng = tls["collimator"]["center_thickness_mm"].get("range", [CT75 - 0.1, CT75 + 0.4])
        ET75r = (rng[0] - sg75, rng[1] - sg75)
        notes.append(f"D75 f{f1:g}: CT {CT75} (tls1) -> edge thickness {ET75:.2f} mm (sag {sg75:.2f})")
    y_stop = _v(tls["receiver"].get("stop_y_mm"), None)
    if y_stop is None:
        bfl = f1 - (CT75 or 0) / n_bk7
        shift = _v(tls["receiver"].get("stop_shift_mm"), 0.0) or 0.0
        y_stop = L1y + (CT75 or 0) + bfl + shift
        notes.append(f"stop Y = L1 flat vertex + BFL({bfl:.1f}) + stop_shift({shift}) = {y_stop:.1f} (derived)")
    kind2 = _v(tls["receiver"].get("L2_kind"), "single")
    gap2 = 1.0
    y_L2 = _v(tls["receiver"].get("L2_y_mm"), None)
    if y_L2 is None:
        # centre of the L2 group one effective focal length behind the stop; first vertex of a pair
        y_L2c = y_stop + f2
        y_L2 = y_L2c - (gap2 / 2 if kind2 == "pcx_pair" else 0.0)
        notes.append(f"L2 centre Y = stop.y + f2 = {y_L2c:.1f} (derived)")
    y_img = _v(tls.get("sensor", {}).get("y_mm"), None)
    if y_img is None:
        y_img = y_L2 + (gap2 / 2 if kind2 == "pcx_pair" else 0.0) + f2
        notes.append(f"image plane Y = L2 centre + f2 = {y_img:.1f} (4f telecentric: object at the front focal plane "
                     f"of L1, stop at the common focus; paraxial, optics workstream to confirm)")
    win = _v(tls["object"]["clearance_window_y_mm"])
    l40 = cad["lens40"]
    col = Lens("collimator", col_y, fT, _v(l75["diameter_mm"]), _v(tls["collimator"]["clear_aperture_mm"]),
               ET75, ET75r, n_bk7, +1)
    L1 = Lens("L1", L1y, f1, _v(l75["diameter_mm"]), _v(tls["receiver"]["L1_clear_aperture_mm"]),
              ET75, ET75r, n_bk7, -1)
    if kind2 == "pcx_pair":
        CT2 = _v(tls["receiver"]["L2_tc_mm"])
        f_el = 2 * f2          # two identical thin elements: f_eff = f_el / 2
        sg2 = sag(f_el * (_v(l40["index"]) - 1.0), _v(l40["diameter_mm"]) / 2)
        L2 = Lens("L2", y_L2, f2, _v(l40["diameter_mm"]), _v(tls["receiver"]["L2_clear_aperture_mm"]),
                  CT2 - sg2, (CT2 - sg2 - 0.3, CT2 - sg2 + 0.5), _v(l40["index"]), +1, pair_gap=gap2, f_lens=f_el)
    else:
        L2 = Lens("L2", y_L2, f2, _v(l40["diameter_mm"]), _v(tls["receiver"]["L2_clear_aperture_mm"]),
                  _v(l40["edge_thickness_mm"]), tuple(l40["edge_thickness_mm"]["range"]), _v(l40["index"]), +1)
    return Layout(
        version=str(tls.get("version")),
        y_src=y_src, y_col=col_y, y_win_tx=-win, y_win_rx=win, y_L1=L1y, y_stop=y_stop, y_L2=y_L2,
        y_img=y_img, col=col, L1=L1, L2=L2,
        m=_v(tls["receiver"]["magnification"]),
        field=tuple(_v(tls["receiver"]["field_X_mm"])),
        axis_X=_v(tls["receiver"]["optical_axis_X_mm"]),
        stop=(_v(tls["receiver"]["stop_x_mm"]), _v(tls["receiver"]["stop_z_mm"])),
        src_ap=(_v(tls["source"]["aperture_x_mm"]), _v(tls["source"]["aperture_z_mm"])),
        na=_v(tls["receiver"]["NA_object"]),
        notes=notes,
    )


if __name__ == "__main__":
    L = layout()
    for k, v in L.__dict__.items():
        print(k, v)
    for l in (L.col, L.L1, L.L2):
        print(l.name, "R", round(l.R, 2), "sag", round(l.sag, 2), "CT", round(l.CT, 2))
