"""Light envelopes of the head from real rays (issue #132): one source for renders, cutaways and beam checks.

Rays are traced with sim/optics/raytrace.py (vector Snell's law at every window and lens surface, Hecht, Optics,
5th ed., 4.4) on the TLS-2e configuration that cad/gen/tls2_layout.py traces for the CAD. All rays lie in the
measuring plane; geometric optics only, diffraction is not drawn.
"""
from __future__ import annotations

import copy
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))


def cfgs():
    """The TLS-2e receiver and transmitter exactly as cad/gen/tls2_layout.py traces them."""
    import yaml
    sys.path.insert(0, ROOT)
    from sim.optics import designs as dz
    from sim.optics import transmitter as txm
    from sim.optics.receiver import load_params

    v = lambda n: n["value"] if isinstance(n, dict) else n
    with open(os.path.join(HERE, "cad_params.yaml")) as f:
        cad = yaml.safe_load(f)["tls2"]
    c = dz._cfg_from_params(load_params(), "bitelecentric")
    S = dz.TracedReceiver(None, cfg=c)
    col = cad["collimator"]
    t = copy.deepcopy(txm.TX_DESIGN)
    t["X_axis"], t["lam_um"] = c["X_axis"], c["lam_um"]
    t["collimator"].update(kind="bcx_pair", f=v(col["f_pair_mm"]), tc=v(col["center_thickness_mm"]),
                           y=70.0, pair_gap=v(col["vertex_gap_mm"]))
    return S, t, txm


def traced_rays(L, x_min=None, tx_shift=0.0):
    """(transmitter rays, receiver rays), each a list of (s, X) polylines along the unfolded path: s = path
    coordinate (object plane 0, CAD local x before the folds), X = height above the spindle axis (CAD local z).

    Transmitter: from the source slit edges and centre (CAD slit width L.src_ap) to object points over the field,
    traced in reverse like sim/optics/transmitter.py, source placed at the layout's matched distance. tx_shift: the
    v3 head moves collimator and source together by this much away from the object.
    Receiver: object points from x_min (default: lower edge of the field; a part's top edge shadows the rest) to
    the upper edge of the field, through the stop edges and centre to the sensor.
    """
    S, t, txm = cfgs()
    from sim.optics import raytrace as rt
    T0 = txm.Transmitter(t)
    shift = T0.b["source_shift"] + (abs(L.s_src) - abs(float(T0.sys.surfaces[-1].origin[1])))
    TX = txm.Transmitter(t, source_shift=shift)
    i_src = len(TX.sys.surfaces) - 1
    lo, hi = L.field
    Xt = np.linspace(lo, hi, 31)
    P0 = np.stack([Xt, 0 * Xt, 0 * Xt], 1)
    tx = []
    for a in (-L.src_ap / 2, 0.0, L.src_ap / 2):
        D = TX.sys.aim(P0, np.tile([a, 0.0], (len(P0), 1)), i_src)
        _, h = TX.sys.trace(rt.Rays.make(P0, D), clip=False, history=True)
        H = np.stack(h, 1)                       # (N, surfaces+1, 3)
        for k in range(len(P0)):
            s, x = H[k, ::-1, 1].copy(), H[k, ::-1, 0].copy()
            if tx_shift:                         # the ray runs on straight from the object to the moved collimator
                x[:-1] += (x[-2] - x[-1]) / (s[-2] - s[-1]) * -tx_shift
                s[:-1] -= tx_shift
            tx.append((s, x))
    Xr = np.linspace(lo if x_min is None else x_min, hi, 25)
    P0 = np.stack([Xr, 0 * Xr, 0 * Xr], 1)
    sh = S.stop_half[0]
    D, PP = S.rays_through_stop(P0, np.array([[-sh, 0.0], [0.0, 0.0], [sh, 0.0]]))
    _, h = S.sys.trace(rt.Rays.make(PP, D.reshape(-1, 3)), clip=False, history=True)
    H = np.stack(h, 1)
    return tx, [(H[k, :, 1], H[k, :, 0]) for k in range(len(PP))]


def limits(rays, s):
    """Lowest and highest ray height at the path positions s."""
    Z = np.array([np.interp(s, ys, xs) for ys, xs in rays])
    return Z.min(0), Z.max(0)


def envelope(rays, s0, s1, step=0.1, margin=0.0):
    """Closed (s, X) outline of a bundle between s0 and s1: lowest and highest ray at each s, widened by margin."""
    from shapely.geometry import Polygon
    s = np.linspace(s0, s1, max(2, int(round((s1 - s0) / step)) + 1))
    lo, hi = limits(rays, s)
    pts = list(zip(s, lo - margin)) + list(zip(s[::-1], hi[::-1] + margin))
    return list(Polygon(pts).simplify(0.003).exterior.coords)[:-1]


def sheets(L, rays, half, color, opacity, margin=0.0, tx_shift=0.0, mitre=False):
    """The light as four flat prisms, 2 x half thick, one per straight section of the folded path.

    mitre: at each fold the line leg runs on to the mirror and ends on its 45 deg plane, and the arm starts
    where the leg's side is, so the light has neither a notch nor a double layer in the corner (issue #134).
    Without it both end square on the fold, clear of the mirror, as the beam checks need."""
    from sclib import Part
    tx, rx = rays
    s_img = L.s["sensor"] - 1.0                  # ends at the sensor board face
    out = []
    e = half if mitre else 0.0
    for name, r, s0, s1, origin, xdir in (
            ("tx_arm", tx, L.s_src - tx_shift, L.sf_tx - e, [L.sf_tx + half, L.sf_tx, 0], [0, -1, 0]),
            ("tx_line", tx, L.sf_tx - e, 0.0, [0, half, 0], [1, 0, 0]),
            ("rx_line", rx, 0.0, L.sf_rx + e, [0, half, 0], [1, 0, 0]),
            ("rx_arm", rx, L.sf_rx + e, s_img, [L.sf_rx - half, -L.sf_rx, 0], [0, 1, 0])):
        P = Part("beam_" + name, kind="beam", color=color, opacity=opacity, material="traced beam")
        P.prism(origin, xdir, [0, 0, 1], envelope(r, s0, s1, margin=margin), 2 * half)
        if mitre and name.endswith("line"):
            f, d = (L.sf_tx, -1.0) if name == "tx_line" else (L.sf_rx, 1.0)     # d: from the object to the fold
            g = half + 1.0                                          # everything behind the mirror plane y = d (x - f)
            tri = [(f - d * g, -g), (f + d * g, g), (f + d * g, -g)]
            z = [q for _, q in envelope(r, s0, s1, margin=margin)]
            P.prism([0, 0, min(z) - 1.0], [1, 0, 0], [0, 1, 0], tri, max(z) - min(z) + 2.0, op="cut")
        out.append(P)
    return out
