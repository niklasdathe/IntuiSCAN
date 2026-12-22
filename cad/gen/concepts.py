"""Housing concepts for the TLS-2e head, screened on the same requirements (issue #97).

    python3 cad/gen/concepts.py                     # geometry, masses, pour test, clearance
    python3 cad/gen/concepts.py --fe K1 K3          # + FE stiffness and edge error (~5 min each)

The optics are the TLS-2e layout of tls2v2.py (lenses, folds, stop, sensor, source); only the
housing changes. Each concept is built as 2.5-D prisms in the prism-log format of
stiffness.capture, so the same voxeliser, FE model (sim/mech/fe.py) and pour test (traps.py)
used for v2.5..v2.7 judge it.

Concepts (receiver and illuminator module each):
  K1  plain EN 755 rectangular tube 100 x 100 x 3, a flat optics plate inside it bolted
      through the tube floor to the saddle bracket, two flat end caps on face gaskets
      clamped by four tie rods;
  K3  the same tube with no plate: each optic sits in a small holder bolted through the tube
      floor from below (adjustments from below through sealed holes);
  K2  a flat optics plate as the floor, a U lid over it, two end plates (long seams).

Everything here is a prediction from the model; masses and stock prices are assumptions as
labelled in the output.
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
from matplotlib.path import Path

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, ROOT)

import tls2v2 as T          # noqa: E402
import stiffness as S       # noqa: E402
import traps                # noqa: E402

OUT = os.path.join(ROOT, "cad", "reports", "concepts")
RHO = S.RHO

# ------------------------------------------------------------------ shared layout
XW = 66.5          # window face |x|: the spindle housing (D125, r 62.5) and the D110 cartridge
#                    (lathe thread) are passed radially with 4 mm, so the module front is free
#                    along Z (v2.7: x 60 and the front held at Y -14.3 ahead of the housing)
TUBE = (100.0, 100.0, 2.0)    # EN 755-9 rectangular tube, w x h x t (listed sizes 100x100x2..5, 100x60x2/3)
TUBE_TX_W = 60.0              # K1/K2/K3 illuminator: 100 high x 60 wide (its optics need |x| 66.5..123);
#                               note: 100 x 60 is listed in 3 and 4 mm walls only (eBay size list, 2026-12-22)
TX_SMALL = (80.0, 80.0, 2.0)  # K1s illuminator: 80 x 80 x 2 (Lemu ARK5802, EN AW-6060/6063)
COL_CROP = 66.0               # K1s collimator strips cut to 66 mm along the field (the receiver's L1
#                               ray trace passes the full field down to a 60 mm aperture, sim/optics designs)
Z_BOT = -27.5                 # tube underside: lens Ø75 bottom at za - 37.5 = -14 above a 10 mm plate
TX_SHIFT = 3.5                # illuminator collimator moved out by 3.5 mm to clear the window;
#                               the slit moves 3.5 mm along the arm to keep its focus
CAP_T = 4.0                   # end caps: 4 mm plate, laser or waterjet cut, face gasket
ROD = 3.0                     # tie rod M3 (A2), four per module


def rect(x0, x1, y0, y1):
    return np.array([(x0, y0), (x1, y0), (x1, y1), (x0, y1)], float)


class Concept:
    """Prism log in module coordinates (y without the rest offset), as stiffness.capture."""

    def __init__(self, key, title):
        self.key, self.title = key, title
        self.log = {}
        self.lumped = []        # (name, mass kg, note)
        self.bom = []           # (part, qty, kind, note)
        self.ops = []           # machining operations (part, op)

    def z(self, part, pts, z0, z1, op="join"):
        self.log.setdefault(part, []).append((np.asarray(pts, float), float(z0), float(z1), op))

    def xz(self, part, pts, y0, y1, op="join"):
        self.log.setdefault(part, []).append((np.asarray(pts, float), float(y0), float(y1), "xz" + op))

    def box(self, part, lo, hi):
        self.z(part, rect(lo[0], hi[0], lo[1], hi[1]), lo[2], hi[2])


def layout():
    L = T.Lay2()
    L.zt0 = Z_BOT
    L.xw = XW
    return L


def tube(C, part, x0, x1, y0, y1, t=None, zb=None, hgt=None):
    t = TUBE[2] if t is None else t
    zb = Z_BOT if zb is None else zb
    zt = zb + (TUBE[1] if hgt is None else hgt)
    C.xz(part, rect(x0, x1, zb, zt), y0, y1)
    C.xz(part, rect(x0 + t, x1 - t, zb + t, zt - t), y0 - 1, y1 + 1, "cut")


def caps(C, mod, x0, x1, y0, y1, zb=None, hgt=None):
    zb = Z_BOT if zb is None else zb
    zt = zb + (TUBE[1] if hgt is None else hgt)
    for nm, a, b in ((f"{mod}_cap_front", y0 - CAP_T, y0), (f"{mod}_cap_rear", y1, y1 + CAP_T)):
        C.xz(nm, rect(x0, x1, zb, zt), a, b)


def rx_holders(C, L, part, zf, plate):
    """Receiver optics holders standing on the floor zf (plate top or tube floor).
    plate=False: each holder has its own 6 mm foot for the screws from below."""
    za, sf, ys = L.za, L.sf_rx, L.y_stop
    foot = 0.0 if plate else 6.0
    zf0 = zf - 2.0                   # holders sit 2 mm into the floor in the model (bonded joint)
    # L1 pair: lens bottoms at za - 37.5 sit on a saddle; two 5 mm cheeks clamp the strip faces
    a = min(T.box_x(e, L.pc)[0] for e in L.L1) - 4
    b = max(T.box_x(e, L.pc)[1] for e in L.L1) + 4
    zl = za - L.D75 / 2 - L.pc
    C.box(part + ":L1", (a, -L.w75 / 2 - 6, zf0), (b, L.w75 / 2 + 6, zl))
    for s in (-1, 1):
        y0, y1 = sorted((s * (L.w75 / 2 + L.pc), s * (L.w75 / 2 + 5)))
        C.box(part + ":L1", (a, y0, zl - 0.1), (b, y1, za))
    # mirror mount: 6 mm backer behind the mirror on a 45 deg block
    F, n, d = T.mirror_frame(L, "rx")
    hm, lm, tm = L.mir

    def poly(h, t0, t1):
        return [tuple(F + d * s_ + n * t_) for s_, t_ in ((h, t0), (-h, t0), (-h, t1), (h, t1))]
    C.z(part + ":mirror", poly(lm / 2 + 2, -tm - 6, -tm), zf0, za + hm / 2 + 2)
    C.z(part + ":mirror", poly(lm / 2 + 2, -tm - 6 - 8, -tm - 6 + 0.01), zf0, zf0 + 8)
    # stop carrier: 5 mm plate with a foot
    C.box(part + ":stop", (sf - 20, ys - 5.06, zf0), (sf + 20, ys - 0.06, za + 19))
    C.box(part + ":stop", (sf - 20, ys - 5.06, zf0), (sf + 20, ys + 7.6, zf0 + 4 + foot))
    # L2 pair: saddle up to the lens bottoms (za - 20), 4 mm cheeks
    l2 = [(e[0] - sf, e[1], e[2] - sf, e[3]) for e in L.L2]
    a2 = min(T.box_x(e, L.pc)[0] for e in l2) - 3
    b2 = max(T.box_x(e, L.pc)[1] for e in l2) + 3
    zl2 = za - L.D40 / 2 - L.pc
    C.box(part + ":L2", (sf - L.w40 / 2 - 5, a2, zf0), (sf + L.w40 / 2 + 5, b2, zl2))
    for s in (-1, 1):
        x0, x1 = sorted((sf + s * (L.w40 / 2 + L.pc), sf + s * (L.w40 / 2 + 4)))
        C.box(part + ":L2", (x0, a2, zl2 - 0.1), (x1, b2, za))
    # sensor carrier: upright + foot (as v2.7)
    yg = L.y_pix - 1.0
    yu = yg + 3.4 + 1.6 + 3.0
    C.box(part + ":sensor", (sf - 19, yu, zf0), (sf + 19, yu + 6, za + 38))
    C.box(part + ":sensor", (sf - 19, yu + 6 - 0.01, zf0), (sf + 19, yu + 28, zf0 + 6))
    # window bezel: inner frame 4 mm round the 64 x 24 window
    C.box(part + ":bezel", (XW + TUBE[2] + 2.0, -16, za - 36), (XW + TUBE[2] + 5.0, 16, za + 36))
    return yu + 28


def tx_holders(C, L, part, zf, plate, crop=None):
    za, xt = L.za, L.sf_tx
    ya = L.y_srcA + TX_SHIFT
    zf = zf - 2.0
    foot = 0.0 if plate else 6.0
    a = min(T.box_x(e, L.pc)[0] for e in L.COL) - TX_SHIFT - 4
    b = max(T.box_x(e, L.pc)[1] for e in L.COL) - TX_SHIFT + 4
    zl = za - (L.D75 if crop is None else crop) / 2 - L.pc
    C.box(part + ":col", (a, -L.w75 / 2 - 6, zf), (b, L.w75 / 2 + 6, zl))
    for s in (-1, 1):
        y0, y1 = sorted((s * (L.w75 / 2 + L.pc), s * (L.w75 / 2 + 5)))
        C.box(part + ":col", (a, y0, zl - 0.1), (b, y1, za))
    F, n, d = T.mirror_frame(L, "tx")
    hm, lm, tm = L.mir

    def poly(h, t0, t1):
        return [tuple(F + d * s_ + n * t_) for s_, t_ in ((h, t0), (-h, t0), (-h, t1), (h, t1))]
    C.z(part + ":mirror", poly(lm / 2 + 2, -tm - 6, -tm), zf, za + hm / 2 + 2)
    C.z(part + ":mirror", poly(lm / 2 + 2, -tm - 6 - 8, -tm - 6 + 0.01), zf, zf + 8)
    C.box(part + ":slit", (xt - 20.5, ya + 0.06, zf), (xt + 20.5, ya + 10.06, za + 24))
    C.box(part + ":slit", (xt - 20.5, ya - 22, zf), (xt + 20.5, ya + 0.06, zf + 6 + foot))
    C.box(part + ":bezel", (-(XW + TUBE[2] + 5.0), -16, za - 36), (-(XW + TUBE[2] + 2.0), 16, za + 36))
    return ya + 37.0


# optics and bought parts carried as lumped masses (kg); the receiver ones also go into the FE
def optics_mass(L, mod):
    g = RHO["glass"] * 1e3
    if mod == "rx":
        lens = sum(g * L.D75 * L.w75 * abs(np.subtract(*T.box_x(e, L.pc))) * 0.55 for e in L.L1) \
            + sum(g * L.D40 * L.w40 * abs(np.subtract(*T.box_x(e, L.pc))) * 0.55 for e in L.L2)
        return lens + g * 56 * 25 * 3 + g * 64 * 24 * 2 + RHO["pcb"] * 1e3 * 75 * 35 * 1.6
    lens = sum(g * L.D75 * L.w75 * abs(np.subtract(*T.box_x(e, L.pc))) * 0.55 for e in L.COL)
    return lens + g * 56 * 25 * 3 + g * 64 * 24 * 2 + 0.045       # LED star + 40x40x20 heatsink (assumed 45 g)


def build(key, L):
    za = L.za
    C = Concept(key, {"K1": "extrusion tube + optics plate", "K1s": "K1, illuminator in 80 x 80 x 2", "K3": "bare extrusion tube, bolt-in holders",
                      "K2": "flat plate + U lid"}[key])
    w, h, t = TUBE
    if key == "K3" and t < 3.0:
        t = 3.0                                # holders bolt through the floor: 3 mm wall
    x0r, x1r = XW, XW + w
    x0t, x1t = -XW - TUBE_TX_W, -XW
    y0 = -21.0
    C.zbot = {"rx": Z_BOT, "tx": Z_BOT}
    if key == "K1s":
        wt, ht, tt = TX_SMALL
        zbt = za - ht / 2
        C.zbot["tx"] = zbt
        x0t = -XW - wt
        zp1 = Z_BOT + t + 10.0
        yr = rx_holders(C, L, "rx_hold", zp1, True) + 3
        zpt = za - COL_CROP / 2 - L.pc                 # collimator bottoms; plate top here
        yt = tx_holders(C, L, "tx_hold", zpt, True, crop=COL_CROP) + 3
        tube(C, "rx_tube", x0r, x1r, y0, yr, t)
        tube(C, "tx_tube", x0t, x1t, y0, yt, tt, zb=zbt, hgt=ht)
        sf = L.sf_rx
        C.z("rx_plate", rect(x0r + t + 3, x1r - t - 3, y0, 22.0), Z_BOT + t, zp1)
        C.z("rx_plate", rect(sf - 25, sf + 25, 21.0, yr), Z_BOT + t, zp1)
        C.z("tx_plate", rect(x0t + tt + 1, x1t - tt - 1, y0, yt), zbt + tt, zpt)
        caps(C, "rx", x0r, x1r, y0, yr)
        caps(C, "tx", x0t, x1t, y0, yt, zb=zbt, hgt=ht)
    elif key == "K1":
        zp1 = Z_BOT + t + 10.0                 # plate top (lens bottoms at -14.15)
        yr = rx_holders(C, L, "rx_hold", zp1, True) + 3
        yt = tx_holders(C, L, "tx_hold", zp1, True) + 3
        tube(C, "rx_tube", x0r, x1r, y0, yr, t)
        tube(C, "tx_tube", x0t, x1t, y0, yt, t)
        # optics plate: full width over the front group, 50 mm wide along the arm
        sf, xt = L.sf_rx, L.sf_tx
        C.z("rx_plate", rect(x0r + t + 3, x1r - t - 3, y0, 22.0), Z_BOT + t, zp1)
        C.z("rx_plate", rect(sf - 25, sf + 25, 21.0, yr), Z_BOT + t, zp1)
        C.z("tx_plate", rect(x0t + t + 1, x1t - t - 1, y0, yt), Z_BOT + t, zp1)
        caps(C, "rx", x0r, x1r, y0, yr)
        caps(C, "tx", x0t, x1t, y0, yt)
    elif key == "K3":
        zf = Z_BOT + t
        yr = rx_holders(C, L, "rx_hold", zf, False) + 3
        yt = tx_holders(C, L, "tx_hold", zf, False) + 3
        tube(C, "rx_tube", x0r, x1r, y0, yr, t)
        tube(C, "tx_tube", x0t, x1t, y0, yt, t)
        caps(C, "rx", x0r, x1r, y0, yr)
        caps(C, "tx", x0t, x1t, y0, yt)
    else:   # K2: 12 mm plate is the floor, 3 mm U lid sits on it, 6 mm end plates
        zp1 = Z_BOT + 13.0
        yr = rx_holders(C, L, "rx_hold", zp1, True) + 3
        yt = tx_holders(C, L, "tx_hold", zp1, True) + 3
        for mod, a, b, ye in (("rx", x0r, x1r, yr), ("tx", x0t, x1t, yt)):
            C.z(f"{mod}_plate", rect(a, b, y0 - CAP_T, ye + CAP_T), Z_BOT, zp1)
            C.xz(f"{mod}_lid", rect(a, b, zp1, Z_BOT + h), y0, ye)
            C.xz(f"{mod}_lid", rect(a + t, b - t, zp1 - 1, Z_BOT + h - t), y0 - 1, ye + 1, "cut")
            for nm, p, q in ((f"{mod}_cap_front", y0 - CAP_T, y0), (f"{mod}_cap_rear", ye, ye + CAP_T)):
                C.xz(nm, rect(a, b, zp1, Z_BOT + h), p, q)
    C.y_end = {"rx": yr, "tx": yt}
    C.x_span = {"rx": (x0r, x1r), "tx": (x0t, x1t)}
    C.y0 = y0
    return C


PAD_DY = 0.0       # bracket moved along y (mm): -28 puts the pad at y 6..30, within 30 mm of the beam plane


def bracket(L, s):
    """tls2v2's saddle bracket with its flange top at the tube underside, moved by PAD_DY."""
    out = []
    for sh in T.bracket_shapes(L, s):
        if sh[0] == "box":
            lo, hi = list(sh[1]), list(sh[2])
            lo[1] += PAD_DY
            hi[1] += PAD_DY
            out.append(("box", tuple(lo), tuple(hi)))
        else:
            out.append((sh[0], sh[1], sh[2] + PAD_DY, sh[3] + PAD_DY))
    return out


def voxelise(log, parts, boxes, h):
    """stiffness.voxelise with bounds from x-z prisms too (a tube is only x-z prisms)."""
    lo, hi = np.full(3, np.inf), np.full(3, -np.inf)
    for p in parts:
        for pts, a, b, op in log[p]:
            if op.endswith("cut"):
                continue
            q = np.asarray(pts)
            if op.startswith("xz"):
                lo = np.minimum(lo, [q[:, 0].min(), min(a, b), q[:, 1].min()])
                hi = np.maximum(hi, [q[:, 0].max(), max(a, b), q[:, 1].max()])
            else:
                lo = np.minimum(lo, [q[:, 0].min(), q[:, 1].min(), min(a, b)])
                hi = np.maximum(hi, [q[:, 0].max(), q[:, 1].max(), max(a, b)])
    for sh in boxes:
        if sh[0] == "box":
            lo, hi = np.minimum(lo, sh[1]), np.maximum(hi, sh[2])
        else:
            q = np.asarray(sh[1])
            lo = np.minimum(lo, [q[:, 0].min(), sh[2], q[:, 1].min()])
            hi = np.maximum(hi, [q[:, 0].max(), sh[3], q[:, 1].max()])
    lo, hi = np.floor(lo / h) * h - 0.75 * h, np.ceil(hi / h) * h + h   # centres off the round model faces
    n = np.round((hi - lo) / h).astype(int)
    xs, ys, zs = (lo[i] + (np.arange(n[i]) + 0.5) * h for i in range(3))
    XY = np.stack(np.meshgrid(xs, ys, indexing="ij"), -1).reshape(-1, 2)
    XZ = np.stack(np.meshgrid(xs, zs, indexing="ij"), -1).reshape(-1, 2)
    occ = np.zeros(n, bool)
    body = 0

    def apply(po, pts, a, b, op):
        if op.startswith("xz"):
            m = Path(pts).contains_points(XZ).reshape(n[0], n[2])
            sl = (ys >= min(a, b)) & (ys < max(a, b))
            if op.endswith("cut"):
                po[:, sl, :] &= ~m[:, None, :]
            else:
                po[:, sl, :] |= m[:, None, :]
        else:
            m = Path(pts).contains_points(XY).reshape(n[0], n[1])
            sl = (zs >= min(a, b)) & (zs < max(a, b))
            if op.endswith("cut"):
                po[:, :, sl] &= ~m[:, :, None]
            else:
                po[:, :, sl] |= m[:, :, None]
    for p in parts:
        po = np.zeros(n, bool)
        for pts, a, b, op in log[p]:
            apply(po, pts, a, b, op)
        occ |= po
    body = int(occ.sum())
    for sh in boxes:
        if sh[0] == "box":
            apply(occ, rect(sh[1][0], sh[2][0], sh[1][1], sh[2][1]), sh[1][2], sh[2][2], "join")
        else:
            apply(occ, sh[1], sh[2], sh[3], "xzcut" if sh[0] == "xzcut" else "xz")
    return occ, lo, body


def parts_of(C, mod):
    return [p for p in C.log if p.startswith(mod + "_")]


def voxels(C, L, mod, h, with_bracket=True):
    z0 = L.zt0
    L.zt0 = getattr(C, "zbot", {}).get(mod, z0)      # bracket flange top at this module's tube underside
    br = bracket(L, 1 if mod == "rx" else -1) if with_bracket else []
    L.zt0 = z0
    return voxelise(C.log, parts_of(C, mod), br, h)


def masses(C, L, h=1.0):
    """Structure volume per part (cm3) by voxels, aluminium mass (g)."""
    out = {}
    for p in C.log:
        occ, lo, body = voxelise(C.log, [p], [], h)
        out[p] = round(body * h ** 3 / 1e3, 1)
    return out


def pour(C, L, mod, h=1.0, angles=(0.0, 30.0, 45.0, 60.0), sign=1):
    occ, lo, _ = voxels(C, L, mod, h)
    res = {}
    for a in angles:
        ar, d, _ = traps.top_traps(traps.tilted(occ, sign * a), h)
        res[f"{a:g}"] = dict(trap_area_mm2=round(ar, 1), trap_depth_max_mm=round(d, 2))
    return res


# ------------------------------------------------------------------ clearance
def lathe_shapes(L):
    """ModuLathe v2 envelope as local shapes: ('box', lo, hi, group) or ('cyl', r, y0, y1, group),
    in world coords (x, y_world, z); the plate/chuck/work as tls2.lathe."""
    rows = json.load(open(os.path.join(HERE, "lathe_envelope.json")))["instances"]
    import assemblies as asm
    out = []
    for r in rows:
        mn, mx = r["min"], r["max"]
        lo = [mn[0], mn[2], -mx[1]]
        hi = [mx[0], mx[2], -mn[1]]
        if r["label"] in asm.ROUND:
            out.append(("cyl", (mx[0] - mn[0]) / 2, mn[2], mx[2], r["group"], r["label"]))
        else:
            out.append(("box", lo, hi, r["group"], r["label"]))
    Dp, zf = T.V(L.q["ref_plate_mm"])
    out.append(("cyl", Dp / 2, -80.3, zf, "spindle", "ref_plate"))
    Db, Lb = T.V(L.p["chuck100"]["body_mm"])
    zj = T.V(L.p["chuck100"]["jaws_front_z_mm"]) + (zf + 80.3)
    out.append(("cyl", Db / 2, zf, zj, "spindle", "chuck100"))
    out.append(("cyl", 50.0, zj, zj + 200, "work", "work_d100"))
    return out


def surface_points(occ, lo, h):
    from scipy import ndimage
    s = occ & ~ndimage.binary_erosion(occ)
    idx = np.argwhere(s)
    return lo + (idx + 0.5) * h


def nearest(Pw, shapes, groups):
    """Least distance (mm) from world points Pw to the shapes of `groups`; negative = inside."""
    best, who = np.inf, None
    for sh in shapes:
        if sh[3 if sh[0] == "box" else 4] not in groups:
            continue
        if sh[0] == "box":
            lo, hi = np.array(sh[1]), np.array(sh[2])
            q = np.maximum(lo - Pw, Pw - hi)
            out = np.linalg.norm(np.maximum(q, 0), axis=1)
            ins = np.minimum(q.max(1), 0)
            dist = np.where(q.max(1) > 0, out, ins)
            nm = sh[4]
        else:
            r, y0, y1 = sh[1], sh[2], sh[3]
            rad = np.hypot(Pw[:, 0], Pw[:, 2]) - r
            ax = np.maximum(y0 - Pw[:, 1], Pw[:, 1] - y1)
            dist = np.where((rad > 0) | (ax > 0), np.hypot(np.maximum(rad, 0), np.maximum(ax, 0)), np.maximum(rad, ax))
            nm = sh[5]
        m = float(dist.min())
        if m < best:
            best, who = m, nm
    return best, who


def sweep(C, L, h=2.0, flip=False):
    """Least clearance of both modules + brackets to the static lathe over the Z sweep, and
    to the carriage-borne parts at rest. flip: arms folded back toward the headstock (y -> -y)."""
    zb = T.V(L.p["beam_plane_rest_z_mm"])
    sweep_z = sorted([float(z) for z in T.V(L.q["ring_scan_z_mm"])] + [T.V(L.q["chuck_scan_z_mm"])]
                     + [float(z) for z in range(0, int(T.V(L.q["sweep_z_max_mm"])) + 1, 40)])
    sh = lathe_shapes(L)
    P = []
    for mod in ("rx", "tx"):
        occ, lo, _ = voxels(C, L, mod, h)
        P.append(surface_points(occ, lo, h))
    P = np.vstack(P)
    if flip:
        P = P * np.array([1, -1, 1])
    res = {"carriage_rest": None, "sweep": {}}
    Pw = P + np.array([0, zb, 0])
    res["carriage_rest"] = nearest(Pw, sh, ("carriage_z", "cross_slide_x"))
    for zp in sweep_z:
        Pw = P + np.array([0, zp, 0])
        res["sweep"][f"{zp:g}"] = nearest(Pw, sh, ("static", "spindle", "work", "tailstock"))
    return res


# The lathe thread's single-plate layout (provisional, 2026-12-21; their frame: Z = 0 at the
# spindle nose face, +Z to the tailstock): (kind, name, data, Z0, Z1). Cylinders about the axis;
# prisms as (X, Y) polygons turned into the module frame (scanned radius at 60 deg from +X).
CARTRIDGE_LATHE = [
    ("cyl", "cartridge D110", 55.0, -152.0, -20.0),
    ("cyl", "master land D96", 48.0, -12.0, -4.0),
    ("cyl", "chuck D100", 50.0, 0.0, 84.0),
    ("poly", "belt guard", [(-45, -45), (45, -45), (45, 45), (-45, 45)], -215.0, -184.0),
    ("poly", "cradle", [(-75, -145), (75, -145), (32, -47), (-32, -47)], -158.0, -20.0),
]


def to_module(XY, deg=60.0):
    er = np.array([np.cos(np.radians(deg)), np.sin(np.radians(deg))])
    eb = np.array([er[1], -er[0]])
    XY = np.asarray(XY, float)
    return np.c_[XY @ eb, XY @ er]


def cartridge_sweep(C, L, flip=True, beams=(-8.0, 0.0, 30.0, 62.0, 84.0), h=2.0):
    """Least clearance of both modules (no brackets: the pad is the lathe thread's) to the
    lathe thread's headstock layout, beam plane at each of their Z values."""
    import shapely
    P = []
    for mod in ("rx", "tx"):
        occ, lo, _ = voxels(C, L, mod, h, with_bracket=False)
        P.append(surface_points(occ, lo, h))
    P = np.vstack(P)
    if flip:
        P = P * np.array([1, -1, 1])
    out = {}
    for zb in beams:
        Z = P[:, 1] + zb
        best = (np.inf, None)
        for k, nm, d, z0, z1 in CARTRIDGE_LATHE:
            ax = np.maximum(z0 - Z, Z - z1)
            if k == "cyl":
                rad = np.hypot(P[:, 0], P[:, 2]) - d
            else:
                poly = shapely.Polygon(to_module(d))
                rad = shapely.distance(poly, shapely.points(P[:, 0], P[:, 2]))
                inside = shapely.contains_xy(poly, P[:, 0], P[:, 2])
                rad = np.where(inside, -1.0, rad)
            dist = np.where((rad > 0) | (ax > 0), np.hypot(np.maximum(rad, 0), np.maximum(ax, 0)), np.maximum(rad, ax))
            m = float(dist.min())
            if m < best[0]:
                best = (round(m, 2), nm)
        out[f"{zb:g}"] = best
    return out


def envelope(C, L, flip=False):
    """Axis boxes of both modules (module frame: x across, y along Z from the beam plane, z up)."""
    out = {}
    for mod in ("rx", "tx"):
        occ, lo, _ = voxels(C, L, mod, 1.0, with_bracket=False)
        idx = np.argwhere(occ)
        a, b = lo + idx.min(0) * 1.0, lo + (idx.max(0) + 1) * 1.0
        if flip:
            a[1], b[1] = -b[1], -a[1]
        out[mod] = dict(x=[round(a[0], 1), round(b[0], 1)], y=[round(a[1], 1), round(b[1], 1)], z=[round(a[2], 1), round(b[2], 1)])
    return out


# ------------------------------------------------------------------ FE
def fe(C, L, h=2.0):
    """Receiver module FE as stiffness.analyse, with this concept's structure (holders bonded,
    tie rods and screws as rigid joints: an assumption)."""
    from scipy import ndimage
    from sim.mech.fe import VoxelModel, rigid_fit
    occ, lo, body = voxels(C, L, "rx", h)
    lab, _ = ndimage.label(occ)
    k0 = int(np.argmax(occ.any(axis=(0, 1))))
    base = np.unique(lab[:, :, k0][lab[:, :, k0] > 0])
    keep = np.isin(lab, base)
    dropped = int(occ.sum() - keep.sum())
    occ = keep
    mdl = VoxelModel(occ, lo, h, rho=RHO["al"])
    E = S.rx_elements(L, [])
    for e in E:                       # seat boxes at this concept's holder heights
        b0, b1 = map(np.asarray, e["box"])
        sel = mdl.nodes_in_box(b0 - 0.6 * h, b1 + 0.6 * h)
        if len(sel) < 6:
            raise RuntimeError(f"no seat nodes for {e['name']}")
        e["sel"] = sel
        mdl.point_mass[sel] += e["m"] / len(sel)
    fixed = np.where(mdl.nodes[:, 2] < mdl.nodes[:, 2].min() + 1e-6)[0]
    f, V = mdl.modes(fixed, k=3)
    res = dict(h_mm=h, voxels=int(occ.sum()), dropped_voxels=dropped,
               structure_kg=round(float(occ.sum() * h ** 3 * RHO["al"] * 1e3), 3),
               modes_hz=[round(float(x), 1) for x in f], load={})
    fields = dict(occ=occ, lo=np.asarray(lo, float), h=h, modes=V.astype(np.float32))
    for ax, nm in ((0, "x"), (1, "y"), (2, "z")):
        a = np.zeros(3)
        a[ax] = S.G
        u = mdl.solve(mdl.body_force(a), fixed)
        fields["u_" + nm] = u.astype(np.float32)
        mot = {e["name"]: rigid_fit(mdl.nodes[e["sel"]], u[e["sel"]]) for e in E}
        Xf, dX = S.edge_error(S.pert_from(E, mot, L))
        res["load"][nm] = dict(dX_max_um=round(float(np.max(np.abs(dX))), 4),
                               dD_max_um=round(float(np.max(np.abs(dX - dX[np.argmin(np.abs(Xf))]))), 4),
                               dX_um=[round(float(v), 4) for v in dX], field_mm=[round(float(v), 2) for v in Xf])
    return res, fields


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("keys", nargs="*", default=["K1", "K1s", "K3", "K2"])
    ap.add_argument("--fe", action="store_true")
    ap.add_argument("--wall", type=float, default=None, help="tube wall override (mm), label suffix tW")
    ap.add_argument("--pad-dy", type=float, default=0.0, help="move the bracket along y (label suffix padN)")
    ap.add_argument("--h", type=float, default=2.0, help="FE voxel size (mm)")
    a = ap.parse_args(argv)
    os.makedirs(OUT, exist_ok=True)
    global TUBE, PAD_DY
    PAD_DY = a.pad_dy
    if a.wall:
        TUBE = (TUBE[0], TUBE[1], a.wall)
    for key in a.keys:
        tag = key + (f"_t{a.wall:g}" if a.wall else "") + (f"_pad{a.pad_dy:g}" if a.pad_dy else "")
        L = layout()
        C = build(key, L)
        rep = dict(key=key, title=C.title, volumes_cm3=masses(C, L))
        rep["al_g"] = round(sum(rep["volumes_cm3"].values()) * 2.70, 0)
        rep["bracket_cm3"] = {}
        for m, s_ in (("rx", 1), ("tx", -1)):
            L.zt0 = C.zbot[m]
            rep["bracket_cm3"][m] = round(voxelise({}, [], bracket(L, s_), 1.0)[0].sum() / 1e3, 1)
        L.zt0 = Z_BOT
        rep["al_with_brackets_g"] = round(rep["al_g"] + sum(rep["bracket_cm3"].values()) * 2.70, 0)
        for mod in ("rx", "tx"):
            rep[f"pour_{mod}"] = pour(C, L, mod, sign=1)
        rep["envelope"] = envelope(C, L)
        rep["envelope_folded_back"] = envelope(C, L, flip=True)
        rep["sweep"] = sweep(C, L)
        rep["sweep_folded_back"] = sweep(C, L, flip=True)
        rep["cartridge_folded_back"] = cartridge_sweep(C, L, flip=True)
        if a.fe:
            r, fields = fe(C, L, a.h)
            rep["fe"] = r
            np.savez_compressed(os.path.join("/tmp", f"concept_{tag}_fields.npz"), **fields)
        rep["tube_wall_mm"] = TUBE[2] if not (key == "K3" and TUBE[2] < 3) else 3.0
        with open(os.path.join(OUT, f"{tag}.json"), "w") as f:
            json.dump(rep, f, indent=1)
        print(json.dumps({k: v for k, v in rep.items() if k not in ("volumes_cm3",)}, indent=None)[:3000])


if __name__ == "__main__":
    main()
