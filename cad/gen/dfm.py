"""Design-for-machining helpers for the TLS-2 v2.3 trays and covers (issue #64).

2-D outlines are built with Shapely (BSD-3-Clause; CAD generator only, never shipped) and
emitted as SolidCraft sketches whose corners are rounded with sketch.fillet, so every inside
corner of a pocket or outline is a true arc a cutter can follow. The result is checked with
SolidCraft's inspect.machinability (an independent implementation of the 3-axis rules:
inside radius vs cutter, L/D, thin walls, narrow gaps, undercuts).
"""
from __future__ import annotations

import math

import numpy as np

from sclib import Part, unit


def _sh():
    import shapely.geometry as g
    import shapely.ops as o
    return g, o


def polys(geom):
    """Polygons of a Shapely geometry (Polygon / MultiPolygon / collection), largest first."""
    if geom is None or geom.is_empty:
        return []
    if geom.geom_type == "Polygon":
        out = [geom]
    else:
        out = [g for g in getattr(geom, "geoms", []) if g.geom_type == "Polygon"]
    return sorted(out, key=lambda p: -p.area)


def ring_pts(poly, simplify=0.6):
    """Exterior of a polygon as CCW points without the closing point."""
    p = poly.simplify(simplify, preserve_topology=True) if simplify else poly
    c = list(p.exterior.coords)[:-1]
    a = 0.5 * sum(c[i][0] * c[(i + 1) % len(c)][1] - c[(i + 1) % len(c)][0] * c[i][1] for i in range(len(c)))
    if a < 0:
        c = c[::-1]
    return [(float(x), float(y)) for x, y in c]


def clean_ring(pts, min_edge=3.0):
    """Collapse edges shorter than min_edge (left by mitred closings) so every corner can take
    a cutter radius: the two neighbours are extended to meet, or the edge becomes its midpoint."""
    P = [np.asarray(p, float) for p in pts]
    while len(P) > 4:
        n = len(P)
        L_ = [np.linalg.norm(P[(i + 1) % n] - P[i]) for i in range(n)]
        i = int(np.argmin(L_))
        if L_[i] >= min_edge:
            break
        a, b, c, d = P[i - 1], P[i], P[(i + 1) % n], P[(i + 2) % n]
        t1, t2 = b - a, d - c
        A = np.array([t1, -t2]).T
        new = (b + c) / 2
        if abs(np.linalg.det(A)) > 1e-9:
            s_ = np.linalg.solve(A, c - a)
            q = a + t1 * s_[0]
            if np.linalg.norm(q - new) < 2 * min_edge:
                new = q
        j = (i + 1) % n
        P[i] = new
        del P[j]
    return [(float(x), float(y)) for x, y in P]


def closing(geom, r):
    """Morphological closing with mitred joins (fills notches narrower than 2r, keeps corners sharp)."""
    c = geom.buffer(r, join_style=2, mitre_limit=10.0).buffer(-r, join_style=2, mitre_limit=10.0)
    return c.union(geom)          # a mitred erosion can bite into convex corners: keep the original


def corner_radii(pts, r_convex, r_concave, frac=0.45):
    """Per-vertex fillet radius: target by turn direction, capped so the tangent length stays
    under frac x the shorter adjacent edge. Returns (radii, convex flags, turn angles deg)."""
    P = np.asarray(pts, float)
    n = len(P)
    rad, cvx, ang = [], [], []
    for i in range(n):
        a, b, c = P[i - 1], P[i], P[(i + 1) % n]
        u, v = b - a, c - b
        lu, lv = np.linalg.norm(u), np.linalg.norm(v)
        cr = u[0] * v[1] - u[1] * v[0]
        th = math.degrees(math.atan2(abs(cr), float(np.dot(u, v))))
        convex = cr > 0
        r = r_convex if convex else r_concave
        if th < 2.0:
            r = 0.0
        else:
            t_max = frac * min(lu, lv)
            r = min(r, t_max / math.tan(math.radians(th) / 2))
        rad.append(math.floor(r * 4) / 4)
        cvx.append(convex)
        ang.append(th)
    return rad, cvx, ang


def rprism(P: Part, pts, origin, xdir, ydir, depth, radii, op="join", construction=False):
    """Closed polyline on a plane, each corner rounded with its own radius (0 = sharp),
    extruded `depth` along x_dir x y_dir. Returns the sketch name."""
    name = P._sketch(origin, xdir, ydir)
    n = len(pts)
    P.raw("sketch.line", {"points": [list(map(float, p)) for p in pts], "closed": True})
    groups = {}
    for k, r in enumerate(radii):
        if r >= 0.25:
            ref = "l1.start" if k == 0 else f"l{k}.end"
            groups.setdefault(r, []).append(ref)
    for r, refs in sorted(groups.items()):
        P.raw("sketch.fillet", {"points": refs, "radius": r})
    P.raw("sketch.finish", {})
    P._extrude(name, depth, op)
    return name


def rprism_z(P: Part, pts, z0, z1, radii, op="join"):
    return rprism(P, pts, [0, 0, z0], [1, 0, 0], [0, 1, 0], z1 - z0, radii, op=op)


def rprism_y(P: Part, pts, y0, y1, radii, op="join"):
    """Prism of an x-z section pts from y0 to y1 (sketch on the plane y = y1, extruded to -y)."""
    return rprism(P, pts, [0, y1, 0], [1, 0, 0], [0, 0, 1], y1 - y0, radii, op=op)


def offset_poly(pts, d):
    """Offset a simple CCW polygon by d (outwards > 0): each edge moved along its outward
    normal, neighbours intersected (vertex count kept; edges must not vanish)."""
    P = np.asarray(pts, float)
    n = len(P)
    lines = []
    for i in range(n):
        a, b = P[i], P[(i + 1) % n]
        t = (b - a) / np.linalg.norm(b - a)
        lines.append((a + np.array([t[1], -t[0]]) * d, t))
    out = []
    for i in range(n):
        (p1, t1), (p2, t2) = lines[i - 1], lines[i]
        A = np.array([t1, -t2]).T
        if abs(np.linalg.det(A)) < 1e-12:
            out.append(tuple(map(float, p2)))
            continue
        s_ = np.linalg.solve(A, p2 - p1)
        out.append(tuple(map(float, p1 + t1 * s_[0])))
    return out


def band_z(P: Part, centre, z0, z1, width, radii, op="cut"):
    """Closed band (groove / cord) of `width` along a CCW centreline polygon whose corners
    have fillet `radii`: the two sides are the centreline offset by +-width/2 with concentric
    corner radii (r +- w/2), drawn as two loops of one sketch."""
    name = P._sketch([0, 0, z0], [1, 0, 0], [0, 1, 0])
    n = len(centre)
    _, cvx, _ = corner_radii(centre, 1, 1)
    base = 0
    for sgn in (1, -1):
        h = sgn * width / 2
        loop = offset_poly(centre, h)
        P.raw("sketch.line", {"points": [list(map(float, p)) for p in loop], "closed": True})
        groups = {}
        for k, r in enumerate(radii):
            if r < 0.25:
                continue
            rr = r + h if cvx[k] else r - h
            if rr < 0.1:
                continue
            ref = f"l{base + 1}.start" if k == 0 else f"l{base + k}.end"
            groups.setdefault(round(rr, 3), []).append(ref)
        for rr, refs in sorted(groups.items()):
            P.raw("sketch.fillet", {"points": refs, "radius": rr})
        base += n
    P.raw("sketch.finish", {})
    P._extrude(name, z1 - z0, op)
    return name


def dogbones(P: Part, floor_pts, d, style="t_bone"):
    """Corner reliefs with SolidCraft solid.dogbone (normal style: a round of the cutter
    diameter d on the bisector, through the sharp corner) at every inside corner along the
    normal of each pocket floor named by a point on it."""
    p = {"faces": [list(map(float, p)) for p in floor_pts], "diameter": d, "body": "@BODY@", "style": style}
    if style == "t_bone":
        p["side"] = "longer"
    P.raw("solid.dogbone", p)


def tooled_radius(r, tools):
    """Largest shop cutter whose radius fits an inside radius r (None if none)."""
    ok = [t for t in tools if t / 2 <= r + 1e-9]
    return max(ok) if ok else None
