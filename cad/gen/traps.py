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


def top_traps(occ, h, min_depth=0.5):
    """Basins on the faces seen from +z of a voxel part occ (nx, ny, nz): area (mm2), deepest
    (mm) and the depth map. Columns without solid drain; so does the grid border."""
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
