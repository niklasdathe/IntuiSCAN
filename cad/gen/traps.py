"""Pour test: upward-facing basins on the outside of a part, where chips and coolant collect
(issue #79).

The part is voxelised from the CAD generator's prisms (stiffness.capture / voxelise). Water is
poured from above: every column without solid drains, and the water level in each solid column
is found by priority flood (Barnes, Lehman and Mulla, "Priority-flood: an optimal depression-
filling and watershed-labeling algorithm", Computers & Geosciences 62, 2014, algorithm 1, with
4-connected neighbours). A column whose water level is above its top surface holds water: a trap.
"""
import heapq

import numpy as np


def flood(top, drain):
    """Water level per column for a height map `top` (2-D); `drain` marks the columns where
    water runs off (they keep their own height). Priority flood, 4-neighbours."""
    top = np.asarray(top, float)
    nx, ny = top.shape
    level = top.copy()
    done = np.asarray(drain, bool).copy()
    pq = [(top[i, j], i, j) for i, j in np.argwhere(done)]
    heapq.heapify(pq)
    while pq:
        w, i, j = heapq.heappop(pq)
        for a, b in ((i + 1, j), (i - 1, j), (i, j + 1), (i, j - 1)):
            if 0 <= a < nx and 0 <= b < ny and not done[a, b]:
                done[a, b] = True
                level[a, b] = max(w, top[a, b])
                heapq.heappush(pq, (level[a, b], a, b))
    return level


def top_traps(occ, h, min_depth=None):
    """Basins on the faces seen from +z of a voxel part occ (nx, ny, nz): area (mm2), deepest
    (mm) and the depth map. Columns without solid drain; so does the grid border. Depths up to
    min_depth (default 1.5 voxels) are not counted: a sloped face is a staircase of voxels and
    each step holds up to one voxel of water."""
    if min_depth is None:
        min_depth = 1.5 * h
    occ = np.asarray(occ, bool)
    col = occ.any(axis=2)
    nz = occ.shape[2]
    top = np.where(col, (nz - np.argmax(occ[:, :, ::-1], axis=2)) * h, -h)
    drain = ~col
    drain[[0, -1], :] = True
    drain[:, [0, -1]] = True
    depth = flood(top, drain) - top
    trap = depth > min_depth
    return float(trap.sum() * h * h), float(depth.max()), depth


def tilted(occ, angle_deg):
    """The voxel part turned about the y axis (machine Z, the spindle axis) by angle_deg: on a
    slant bed the carriage, and with it the head, is tilted by the bed angle (x across the bed
    rises by the angle). Nearest-voxel resampling."""
    from scipy import ndimage
    if abs(angle_deg) < 1e-9:
        return np.asarray(occ, bool)
    return ndimage.rotate(np.asarray(occ, np.uint8), angle_deg, axes=(0, 2), order=0, reshape=True,
                          prefilter=False) > 0


def module_traps(log, mod, brackets=(), h=1.0, angles=(0.0,)):
    """Pour test of a closed module (tray + cover, and its bracket shapes) at each tilt angle."""
    import stiffness as S
    occ, _, _ = S.voxelise(log, [f"tls2v2_{mod}_tray", f"tls2v2_{mod}_cover"], list(brackets), h)
    out = {}
    for a in angles:
        ar, d, dep = top_traps(tilted(occ, a), h)
        out[f"{a:g}"] = dict(trap_area_mm2=round(ar, 1), trap_depth_max_mm=round(d, 2))
    return out


def cover_traps(log, parts, h=1.0):
    """Pour test of each part in `parts` (names in the prism log of stiffness.capture)."""
    import stiffness as S
    out = {}
    for nm in parts:
        occ, _, _ = S.voxelise(log, [nm], [], h)
        a, d, _ = top_traps(occ, h)
        out[nm] = dict(trap_area_mm2=round(a, 1), trap_depth_max_mm=round(d, 2))
    return out


def wet_local(occ, angle_deg, h):
    """Standing water of the part turned by angle_deg, as a voxel mask in the part's own grid."""
    from scipy import ndimage
    R = tilted(occ, angle_deg)
    _, _, dep = top_traps(R, h)
    col = R.any(2)
    nz = R.shape[2]
    top = np.where(col, nz - np.argmax(R[:, :, ::-1], axis=2), -1)
    lev = top + np.rint(dep / h).astype(int)
    k = np.arange(nz)[None, None, :]
    wet = (k >= top[:, :, None]) & (k < lev[:, :, None]) & (dep[:, :, None] > 1.5 * h)
    if abs(angle_deg) < 1e-9:
        return wet
    W = ndimage.rotate(wet.astype(np.uint8), -angle_deg, axes=(0, 2), order=0, reshape=True, prefilter=False) > 0
    sl = tuple(slice((n - m) // 2, (n - m) // 2 + m) for n, m in zip(W.shape, occ.shape))
    return W[sl]


DRAIN_MARGIN_DEG = 5.0


def drain_fills(T, angle_deg, h=1.0, rounds=4):
    """Fill the cover troughs that hold water at the bed tilt (issue #81): each pool becomes a
    chamfer along the riser foot, shaped as the pool itself (its x-z section, the hull of the wet
    voxels, run over the pool's length along y), so the corner's face lies at the water line.
    Repeats until the pour test at the tilt is dry. Sets T.COVER_FILLS; returns the log."""
    from scipy import ndimage
    import stiffness as S
    fills = {"rx": [], "tx": []}
    S.T.COVER_FILLS = fills        # the generator instance the capture runs (no nested pass)
    T.COVER_FILLS = fills
    log = []
    for _ in range(rounds):
        L, plog, _ = S.capture()
        wet_any = False
        for mod, s in (("rx", 1), ("tx", -1)):
            occ, lo, _ = S.voxelise(plog, [f"tls2v2_{mod}_tray", f"tls2v2_{mod}_cover"], T.bracket_shapes(L, s), h)
            W = wet_local(occ, angle_deg, h)
            lab, n = ndimage.label(W)
            for i in range(1, n + 1):
                idx = np.argwhere(lab == i)
                if len(idx) * h ** 3 < 500.0:
                    continue
                wet_any = True
                c = lo + (idx + 0.5) * h
                # the pool in a step corner is a right triangle in x-z: tread (bottom), riser (the
                # side where the water stands highest) and the water line; the fill is that
                # triangle, its legs run 0.5 mm into the tread and the riser so it joins them
                x0, x1 = c[:, 0].min() - h / 2, c[:, 0].max() + h / 2
                z0, z1 = c[:, 2].min() - h / 2, c[:, 2].max() + h / 2
                xr = x0 if c[np.argmax(c[:, 2]), 0] < (x0 + x1) / 2 else x1      # riser side
                xl = x1 if xr == x0 else x0
                sx = 1.0 if xl > xr else -1.0
                # face DRAIN_MARGIN_DEG steeper than the bed, so it still falls towards the lip
                # at the bed angle; it stops at the riser top (then the fill meets the level top)
                tn = np.tan(np.radians(abs(angle_deg) + DRAIN_MARGIN_DEG))
                ir = int(np.clip(np.floor((xr - sx * 2.0 - lo[0]) / h), 0, occ.shape[0] - 1))
                jy = idx[:, 1].min() + (idx[:, 1].max() - idx[:, 1].min()) // 2
                zr = lo[2] + (occ.shape[2] - np.argmax(occ[ir, jy, ::-1])) * h       # riser top
                ztop = min(z0 + abs(xl - xr) * tn, zr)
                xt = xl - sx * (ztop - z0) / tn
                tri = [(xr - sx * 0.5, z0 - 0.5), (xl, z0 - 0.5), (xl, z0), (xt, ztop), (xr - sx * 0.5, ztop)]
                if abs(xt - (xr - sx * 0.5)) < 0.2:
                    tri.pop(3)
                if sx < 0:
                    tri = tri[::-1]
                y0, y1 = float(c[:, 1].min() - h / 2 - 1.0), float(c[:, 1].max() + h / 2 + 1.0)   # into the end walls
                fills[mod].append(([tuple(map(float, p)) for p in tri], y0, y1))
                log.append(dict(mod=mod, volume_cm3=round(len(idx) * h ** 3 / 1000, 2), y=[round(y0, 1), round(y1, 1)]))
        if not wet_any:
            break
    return log
