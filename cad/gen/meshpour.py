"""Pour test on the real solids (issue #85): tessellated bodies voxelised by ray parity.

The prism log that cad/gen/traps.py and the voxel FE use leaves out holes, counterbores,
fillets, slots cut with Part.box/cyl and every bought part. Here each body is exported from
SolidCraft as STL, voxelised on its own (a ray along z through every column centre; inside
between successive crossings, which holds for a closed mesh) and the bodies are OR-ed, so
overlapping or touching bodies don't cancel. traps.top_traps and traps.tilted then run on the
result as before.

    voxelise_stl(paths, h)      -> occ, lo
    pour(paths, h, angles)      -> {angle: {trap_area_mm2, trap_depth_max_mm}}
"""
from __future__ import annotations

import os
import struct

import numpy as np

import traps


def read_stl(path):
    """Triangles (n, 3, 3) of a binary or ASCII STL."""
    with open(path, "rb") as f:
        data = f.read()
    if data[:5] == b"solid" and b"facet" in data[:400]:
        v = [list(map(float, ln.split()[1:4])) for ln in data.decode("ascii", "replace").splitlines()
             if ln.strip().startswith("vertex")]
        return np.asarray(v, float).reshape(-1, 3, 3)
    n = struct.unpack("<I", data[80:84])[0]
    rec = np.frombuffer(data[84:84 + 50 * n], dtype=np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")]))
    return rec["v"].astype(float)


def write_x_cylinder(path, x0, x1, y, z, d, n=48):
    """Closed cylinder along x as binary STL (a body that only the pour test needs)."""
    x0, x1 = sorted((x0, x1))
    a = np.linspace(0, 2 * np.pi, n, endpoint=False) + 0.01
    r = np.stack([y + d / 2 * np.cos(a), z + d / 2 * np.sin(a)], 1)
    t = []
    for p, q in zip(r, np.roll(r, -1, 0)):
        A, B, C, D = [x0, *p], [x0, *q], [x1, *p], [x1, *q]
        t += [[A, B, C], [B, D, C], [[x0, y, z], B, A], [[x1, y, z], C, D]]
    rec = np.zeros(len(t), np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")]))
    rec["v"] = t
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wb") as f:
        f.write(b"\0" * 80 + struct.pack("<I", len(t)) + rec.tobytes())


def _grid(tris_list, h, pad=2):
    lo = np.min([t.reshape(-1, 3).min(0) for t in tris_list], axis=0)
    hi = np.max([t.reshape(-1, 3).max(0) for t in tris_list], axis=0)
    lo = np.floor(lo / h) * h - pad * h + 0.37 * h       # column centres off round coordinates
    shape = np.ceil((hi - lo) / h).astype(int) + pad
    return lo, shape


def _body(tris, lo, shape, h):
    """Occupancy of one closed mesh: crossings of the z ray through each column centre."""
    nx, ny, nz = shape
    occ = np.zeros(shape, bool)
    a, b, c = tris[:, 0], tris[:, 1], tris[:, 2]
    # signed xy area; skip triangles seen edge-on from z
    d = (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (c[:, 0] - a[:, 0]) * (b[:, 1] - a[:, 1])
    keep = np.abs(d) > 1e-12
    a, b, c, d = a[keep], b[keep], c[keep], d[keep]
    xs, ys = tris[keep][:, :, 0], tris[keep][:, :, 1]
    i0 = np.ceil((xs.min(1) - lo[0]) / h - 0.5).astype(int)
    i1 = np.floor((xs.max(1) - lo[0]) / h - 0.5).astype(int)
    j0 = np.ceil((ys.min(1) - lo[1]) / h - 0.5).astype(int)
    j1 = np.floor((ys.max(1) - lo[1]) / h - 0.5).astype(int)
    hits_i, hits_j, hits_z = [], [], []
    for t in np.where((i1 >= i0) & (j1 >= j0))[0]:
        I, J = np.meshgrid(np.arange(i0[t], i1[t] + 1), np.arange(j0[t], j1[t] + 1), indexing="ij")
        px, py = lo[0] + (I + 0.5) * h, lo[1] + (J + 0.5) * h
        w1 = ((b[t, 0] - px) * (c[t, 1] - py) - (c[t, 0] - px) * (b[t, 1] - py)) / d[t]
        w2 = ((c[t, 0] - px) * (a[t, 1] - py) - (a[t, 0] - px) * (c[t, 1] - py)) / d[t]
        w3 = 1.0 - w1 - w2
        m = (w1 >= 0) & (w2 >= 0) & (w3 >= 0)
        if not m.any():
            continue
        z = w1[m] * a[t, 2] + w2[m] * b[t, 2] + w3[m] * c[t, 2]
        hits_i.append(I[m])
        hits_j.append(J[m])
        hits_z.append(z)
    if not hits_i:
        return occ
    hi_, hj, hz = np.concatenate(hits_i), np.concatenate(hits_j), np.concatenate(hits_z)
    order = np.lexsort((hz, hj, hi_))
    hi_, hj, hz = hi_[order], hj[order], hz[order]
    key = hi_ * ny + hj
    starts = np.r_[0, np.where(np.diff(key))[0] + 1, len(key)]
    kc = (np.arange(nz) + 0.5) * h + lo[2]
    for s, e in zip(starts[:-1], starts[1:]):
        zz = hz[s:e]
        zz = zz[np.r_[True, np.diff(zz) > 1e-7]]       # a ray through a shared edge counts once
        if len(zz) % 2:
            zz = zz[:-1]
        col = np.zeros(nz, bool)
        for z0, z1 in zip(zz[0::2], zz[1::2]):
            col |= (kc > z0) & (kc < z1)
        occ[hi_[s], hj[s]] |= col
    return occ


def voxelise_stl(paths, h=0.5):
    tris = [read_stl(p) for p in paths]
    tris = [t for t in tris if len(t)]
    lo, shape = _grid(tris, h)
    occ = np.zeros(shape, bool)
    for t in tris:
        occ |= _body(t, lo, shape, h)
    return occ, lo


def pour(paths, h=0.5, angles=(0.0, 30.0, 45.0, 60.0), sign=1.0):
    occ, lo = voxelise_stl(paths, h)
    out = {}
    for a in angles:
        ar, d, _ = traps.top_traps(traps.tilted(occ, sign * a), h)
        out[f"{a:g}"] = dict(trap_area_mm2=round(ar, 1), trap_depth_max_mm=round(d, 2))
    return out, occ, lo


def export_cmds(bodies, folder):
    """SolidCraft commands that write one STL per body into folder (the folder's old STLs are
    removed first: a body that no longer exists must not stay in the pour test)."""
    os.makedirs(folder, exist_ok=True)
    for f in os.listdir(folder):
        if f.endswith(".stl"):
            os.remove(os.path.join(folder, f))
    return [{"command": "file.export", "params": {"format": "stl", "path": os.path.join(folder, b + ".stl"),
                                                  "bodies": [b], "quality": "fine"}} for b in bodies]
