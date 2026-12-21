"""Stiffness of the TLS-2 head and its effect on the measured edge (issue #76).

    python3 cad/gen/stiffness.py                 # the current design, h = 2 mm voxels
    python3 cad/gen/stiffness.py --label t20 --set '{"BR_T": 20}' --out X.json --fields X.npz
                                                 # a variant; cad/gen/stiffness_figs.py draws the figures
Results of the study: cad/reports/stiffness/, report docs/cad/stiffness.md.

Model (prediction, not measurement):
  * geometry: the receiver module (tray + cover, bonded across the flange: the 13 cover screws
    are taken as a rigid joint, an assumption) and its saddle bracket, voxelised from the same
    prisms the CAD generator (tls2v2.py) sends to SolidCraft; holes, fillets and threads are
    left out;
  * material 6082-T6: E 70 GPa, nu 0.33, rho 2.70 g/cm3 (EN 755-2 class values, assumed);
  * the bracket base is clamped (the carriage saddle taken as rigid);
  * optics, carriers, board, window and gland are lumped masses at their seats;
  * loads: 1 g along each axis (carriage acceleration, vibration); the static sag under
    gravity is the same at calibration and at every scan, so it is calibrated out;
  * solver: own voxel hex8 elements (sim/mech/fe.py), about 13 % too stiff where a wall is two
    voxels thick (beam tests in sim/mech/tests/test_fe.py).
Each optic's rigid motion is fitted to the nodes of its seat; elements behind the fold are
unfolded through the moved mirror, then the shifts and tilts go into the real-ray receiver
model (sim.optics.designs.TracedReceiver) as a perturbation, and the change of the traced
image is turned into an object-space edge error dX (um per g) over the field.
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import time

import numpy as np
from matplotlib.path import Path

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, ROOT)

import dfm                       # noqa: E402
import tls2v2 as T               # noqa: E402
from sim.mech.fe import VoxelModel, rigid_fit   # noqa: E402

G = 9806.65                      # mm/s^2
RHO = {"al": 2.70e-9, "glass": 2.51e-9, "steel": 7.9e-9, "pcb": 1.9e-9, "nylon": 1.15e-9}


# ------------------------------------------------------------------ geometry
def capture(overrides=None):
    """Run the CAD generator's module code (no SolidCraft) and record every 2.5-D prism of the
    rx tray and cover: [(pts, z0, z1, op)] per part, plus the layout."""
    for k, v in (overrides or {}).items():
        setattr(T, k, v)
    log = {}
    orig = dfm.rprism_z

    def rec(P, pts, z0, z1, radii, op="join", **kw):
        log.setdefault(P.name, []).append((np.asarray(pts, float), float(z0), float(z1), op))
        return orig(P, pts, z0, z1, radii, op=op, **kw)

    orig_y = dfm.rprism_y

    def rec_y(P, pts, y0, y1, radii, op="join", **kw):
        log.setdefault(P.name, []).append((np.asarray(pts, float), float(y0), float(y1), "xz" + op))
        return orig_y(P, pts, y0, y1, radii, op=op, **kw)

    dfm.rprism_z = rec
    dfm.rprism_y = rec_y
    try:
        L = T.Lay2()
        out = T.modules(L)
    finally:
        dfm.rprism_z = orig
        dfm.rprism_y = orig_y
    return L, log, out


def bracket_boxes(L, s=1):
    """The saddle bracket of tls2v2.run() in module coordinates (tls2v2.bracket_shapes)."""
    return T.bracket_shapes(L, s)


def voxelise(log, parts, boxes, h):
    zl = [o for p in parts for o in log[p] if not o[3].startswith("xz")]
    allp = np.vstack([o[0] for o in zl])
    lo = np.r_[allp.min(0) - h, -165.0]
    hi = np.r_[allp.max(0) + h, max(max(o[2] for o in zl), 0) + h]
    for sh in boxes:
        if sh[0] == "box":
            b0, b1 = np.array(sh[1][:2]), np.array(sh[2][:2])
        else:
            q = np.array(sh[1])
            b0, b1 = np.array([q[:, 0].min(), sh[2]]), np.array([q[:, 0].max(), sh[3]])
        lo[:2] = np.minimum(lo[:2], b0 - h)
        hi[:2] = np.maximum(hi[:2], b1 + h)
    n = np.ceil((hi - lo) / h).astype(int)
    xs = lo[0] + (np.arange(n[0]) + 0.5) * h
    ys = lo[1] + (np.arange(n[1]) + 0.5) * h
    zs = lo[2] + (np.arange(n[2]) + 0.5) * h
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    pts = np.c_[X.ravel(), Y.ravel()]
    occ = np.zeros(n, bool)
    for p in parts:
        po = np.zeros(n, bool)
        for poly, z0, z1, op in log[p]:
            if op.startswith("xz"):        # x-z section from y0 = z0 to y1 = z1
                XZp = np.stack(np.meshgrid(xs, zs, indexing="ij"), -1).reshape(-1, 2)
                m = Path(poly).contains_points(XZp).reshape(n[0], n[2])
                my = (ys >= min(z0, z1)) & (ys < max(z0, z1))
                if op == "xzcut":
                    po[:, my, :] &= ~m[:, None, :]
                else:
                    po[:, my, :] |= m[:, None, :]
                continue
            m = Path(poly).contains_points(pts).reshape(n[0], n[1])
            zm = (zs >= min(z0, z1)) & (zs < max(z0, z1))
            if op == "cut":
                po[:, :, zm] &= ~m[:, :, None]
            else:
                po[:, :, zm] |= m[:, :, None]
        occ |= po
    body = int(occ.sum())
    XZ = np.stack(np.meshgrid(xs, zs, indexing="ij"), -1).reshape(-1, 2)
    for sh in boxes:
        if sh[0] == "box":
            b0, b1 = sh[1], sh[2]
            mx = (xs > b0[0]) & (xs < b1[0])
            my = (ys > b0[1]) & (ys < b1[1])
            mz = (zs > b0[2]) & (zs < b1[2])
            occ[np.ix_(mx, my, mz)] = True
        else:
            m = Path(sh[1]).contains_points(XZ).reshape(len(xs), len(zs))
            my = (ys > sh[2]) & (ys < sh[3])
            if sh[0] == "xzcut":
                occ[:, my, :] &= ~m[:, None, :]
            else:
                occ[:, my, :] |= m[:, None, :]
    return occ, lo, body


# ------------------------------------------------------------------ optics and masses
def rx_elements(L, out):
    """(name, centre, half-size box for the seat nodes, mass t) of every lumped item; the
    optical ones carry their CAD axes for the unfolding."""
    za, pc = L.za, L.pc
    vol = {}
    for n, P, M, g in out:
        vol[n] = P
    F, nrm, d = T.mirror_frame(L, "rx")
    sf, ys = L.sf_rx, L.y_stop
    E = []
    for k, el in enumerate(L.L1):
        a, b = T.box_x(el, pc)
        E.append(dict(name=f"L1_{'ab'[k]}", opt="L1" if k == 0 else "L1b", c=((a + b) / 2, 0.0, za),
                      box=((a - 1.5, -L.w75 / 2 - pc - 1.5, za - L.D75 / 2 - pc - 1.5), (b + 1.5, L.w75 / 2 + pc + 1.5, za + L.D75 / 2 + pc + 1.5)),
                      m=RHO["glass"] * L.D75 * L.w75 * abs(b - a) * 0.55, side="up"))
    for k, el in enumerate(L.L2):
        a, b = T.box_x(el, pc)
        a, b = a - sf, b - sf
        E.append(dict(name=f"L2_{'ab'[k]}", opt="L2" if k == 0 else "L2b", c=(sf, (a + b) / 2, za),
                      box=((sf - L.w40 / 2 - pc - 1.5, a - 1.5, za - L.D40 / 2 - pc - 1.5), (sf + L.w40 / 2 + pc + 1.5, b + 1.5, za + L.D40 / 2 + pc + 1.5)),
                      m=RHO["glass"] * L.D40 * L.w40 * abs(b - a) * 0.55, side="down"))
    hm, lm, tm = L.mir
    E.append(dict(name="mirror", opt="fold", c=(F[0], F[1], za), box=((F[0] - 25, F[1] - 25, za - hm / 2 - 6), (F[0] + 25, F[1] + 25, za + hm / 2 + 6)),
                  m=RHO["glass"] * hm * lm * tm + RHO["al"] * 10.4e3, side="fold", n=np.r_[nrm, 0.0]))
    E.append(dict(name="stop", opt="stop", c=(sf, ys, za), box=((sf - 23, ys - 7, za - 26), (sf + 23, ys + 8, za - 24)),
                  m=RHO["al"] * 12e3, side="down"))
    E.append(dict(name="sensor", opt="sensor", c=(sf, L.y_pix, za), box=((sf - 22, L.y_pix - 4, L.zt0 + 5), (sf + 22, L.y_pix + 40, L.zt0 + 7)),
                  m=RHO["al"] * 21.8e3 + RHO["pcb"] * 75 * 35 * 1.6, side="down"))
    E.append(dict(name="window", opt="window", c=(L.xw + 2.5, 0.0, za), box=((L.xw, -15, za - 40), (L.xw + 5, 15, za + 40)),
                  m=RHO["glass"] * 64 * 24 * 2 + RHO["steel"] * 3.0e3, side="up"))
    return E


def unfold_points(P, F, n, downstream):
    """CAD points -> unfolded optical world (X radial = z, Y path = x, Z = y); points behind the
    fold are reflected about the mirror plane (F, n) first."""
    P = np.asarray(P, float)
    if downstream:
        v = P - F
        P = P - 2 * (v @ n)[:, None] * n[None]
    return np.c_[P[:, 2], P[:, 0], P[:, 1]]


def pert_from(E, motions, L):
    """Optical perturbation dict from rigid motions {name: (c, t, w)} (CAD frame, mm and rad)."""
    F0 = np.array([*T.mirror_frame(L, "rx")[0], L.za], float)
    n0 = np.r_[T.mirror_frame(L, "rx")[1], 0.0]
    cm, tm, wm = motions["mirror"]
    F1 = F0 + tm + np.cross(wm, F0 - cm)
    n1 = n0 + np.cross(wm, n0)
    n1 /= np.linalg.norm(n1)
    pert = {}
    for e in E:
        if e["name"] == "mirror":
            continue
        c, t, w = motions[e["name"]]
        c = np.asarray(e["c"], float)
        Q = c + np.array([[0, 0, 0], [5, 0, 0], [0, 5, 0], [0, 0, 5]], float)
        Q1 = Q + t + np.cross(w, Q - motions[e["name"]][0])
        down = e["side"] == "down"
        A = unfold_points(Q, F0, n0, down)
        B = unfold_points(Q1, F1, n1, down) if down else unfold_points(Q1, F0, n0, False)
        _, to, wo = rigid_fit(A, B - A)
        # local frame of every element in the unfolded model: x = X, y = -Z, z = +Y
        X, Y, Z = to
        wx, wy, wz = wo
        key = {"L1": "L1", "L1b": "L1", "L2": "L2", "L2b": "L2"}.get(e["opt"], e["opt"])
        if e["opt"] in ("L1b", "L2b"):
            continue            # the strip pair moves as one seat line; use the first strip
        if key in ("L1", "L2"):
            pert[key] = dict(dx=X, dz=Z, dy=Y, tilt_x=wx, tilt_z=-wz)
        elif key == "stop":
            pert[key] = dict(dx=X, dz=Z, dy=Y)
        elif key == "sensor":
            pert[key] = dict(dx=-X, dy=Y, tilt_x=wx, tilt_y=-wz, rot=wy)
        elif key == "window":
            pert[key] = dict(tilt_x=wx, tilt_z=-wz)
    return pert


def edge_error(pert, field=None):
    from sim.optics.receiver import load_params
    from sim.optics import designs as dz
    from sim.optics.mc_builds import _cfg
    p = load_params()
    cfg = _cfg(p, True)
    if field is None:
        f = p["receiver"]["field_X_mm"]["value"]
        field = np.linspace(float(f[0]) + 0.1, float(f[1]) - 0.1, 23)
    base = dz.TracedReceiver(p, {}, cfg=cfg).map(field, 0 * field, transmission=False)
    S = dz.TracedReceiver(p, pert, cfg=cfg).map(field, 0 * field, transmission=False)
    m = np.asarray(base["magnification"], float)
    dX = (S["u_mm"] - base["u_mm"]) / m * 1e3
    return field, dX


# ------------------------------------------------------------------ the analysis
def _log(*a):
    print(f"[{time.strftime('%H:%M:%S')}]", *a, file=sys.stderr, flush=True)


def analyse(overrides=None, h=2.0, modes=3, label="current"):
    _log("capture", label)
    L, log, out = capture(overrides)
    parts = ["tls2v2_rx_tray", "tls2v2_rx_cover"]
    occ, lo, body = voxelise(log, parts, bracket_boxes(L, 1), h)
    # keep the part joined to the clamp by voxel faces (pieces that only touch at an edge or a
    # corner, or float, would be mechanisms)
    from scipy import ndimage
    lab, nlab = ndimage.label(occ)
    k0 = int(np.argmax(occ.any(axis=(0, 1))))                 # lowest layer: the bracket base
    base = np.unique(lab[:, :, k0][lab[:, :, k0] > 0])
    keep = np.isin(lab, base)
    dropped = int(occ.sum() - keep.sum())
    occ = keep
    mdl = VoxelModel(occ, lo, h, rho=RHO["al"])
    _log("voxels", int(occ.sum()), "nodes", mdl.nn, "dropped", dropped)
    E = rx_elements(L, out)
    seats = {}
    for e in E:
        b0, b1 = np.asarray(e["box"][0], float), np.asarray(e["box"][1], float)
        sel = mdl.nodes_in_box(b0 - 0.6 * h, b1 + 0.6 * h)
        if len(sel) < 6:
            raise RuntimeError(f"no seat nodes for {e['name']}")
        seats[e["name"]] = sel
        mdl.point_mass[sel] += e["m"] / len(sel)
    fixed = np.where(mdl.nodes[:, 2] < mdl.nodes[:, 2].min() + 1e-6)[0]
    struct_mass = occ.sum() * h ** 3 * RHO["al"] * 1e3          # kg
    res = dict(label=label, overrides=overrides or {}, h_mm=h, voxels=int(occ.sum()), nodes=int(mdl.nn), dropped_voxels=dropped,
               structure_kg=round(float(struct_mass), 3),
               body_kg=round(float(body * h ** 3 * RHO["al"] * 1e3), 3),
               lumped_kg=round(float(sum(e["m"] for e in E) * 1e3), 3))
    _log("modes")
    f, V = mdl.modes(fixed, k=modes)
    fields = dict(occ=occ, lo=np.asarray(lo, float), h=h, modes=V.astype(np.float32))
    _log("modes done", f)
    res["modes_hz"] = [round(float(x), 1) for x in f]
    res["load"] = {}
    for ax, nm in ((0, "x"), (1, "y"), (2, "z")):
        a = np.zeros(3)
        a[ax] = G
        _log("solve", nm)
        u = mdl.solve(mdl.body_force(a), fixed)
        _log("solved", nm)
        fields["u_" + nm] = u.astype(np.float32)
        mot = {}
        for e in E:
            c, t, w = rigid_fit(mdl.nodes[seats[e["name"]]], u[seats[e["name"]]])
            mot[e["name"]] = (c, t, w)
        pert = pert_from(E, mot, L)
        Xf, dX = edge_error(pert)
        res["load"][nm] = dict(
            seats={k: dict(t_um=[round(float(v) * 1e3, 3) for v in m_[1]], w_urad=[round(float(v) * 1e6, 2) for v in m_[2]])
                   for k, m_ in mot.items()},
            dX_um=[round(float(v), 4) for v in dX], field_mm=[round(float(v), 2) for v in Xf],
            dX_max_um=round(float(np.max(np.abs(dX))), 4),
            dX_span_um=round(float(np.ptp(dX)), 4),
            dD_max_um=round(float(np.max(np.abs(dX - dX[np.argmin(np.abs(Xf))]))) * 1.0, 4))
    res["_fields"] = fields
    return res


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--h", type=float, default=2.0)
    ap.add_argument("--out", default=os.path.join(ROOT, "cad", "reports", "stiffness", "proposed.json"))
    ap.add_argument("--set", default="{}", help='tls2v2 constants to override, JSON, e.g. {"BR_T": 20}')
    ap.add_argument("--label", default="current")
    ap.add_argument("--fields", default="", help="save the voxels, mode shapes and load displacements (.npz)")
    a = ap.parse_args(argv)
    r = analyse(json.loads(a.set), h=a.h, label=a.label)
    fields = r.pop("_fields")
    if a.fields:
        np.savez_compressed(a.fields, **fields)
    with open(a.out, "w") as f:
        json.dump(r, f, indent=1)
    print(json.dumps({k: v for k, v in r.items() if k != "load"}, indent=1))
    for k, v in r["load"].items():
        print(k, "dX max", v["dX_max_um"], "span", v["dX_span_um"])


if __name__ == "__main__":
    main()
