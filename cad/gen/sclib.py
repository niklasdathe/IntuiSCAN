"""Small builder for SolidCraft command scripts (solidcraft-cli `run` JSON).

A `Part` is a list of SolidCraft commands that build one body in the part's own frame.
`emit(part, name, matrix)` gives the commands that build it as body `name` and move it
by a rigid 3x4 matrix, so one part can be placed many times in an assembly.

Command shapes follow `solidcraft-cli skill solidcraft-modeling reference.md` (v0.68.0):
solid.box (centre + length/width/height along world x/y/z), solid.cylinder (base, axis,
diameter, height), sketch.create on an explicit plane {origin, x_dir, y_dir}
(normal = x_dir x y_dir), solid.extrude, solid.revolve, solid.move {matrix}.
"""
from __future__ import annotations

import json
import math
import os
import shutil
import subprocess
from dataclasses import dataclass, field

import numpy as np

EPS = 0.5  # cutters run this far past the faces they open, to avoid coincident faces


def _r(v):
    """Round floats so scripts stay readable and stable between runs."""
    if isinstance(v, float):
        return round(v, 4)
    if isinstance(v, (list, tuple)):
        return [_r(x) for x in v]
    if isinstance(v, np.ndarray):
        return [_r(float(x)) for x in v]
    if isinstance(v, dict):
        return {k: _r(x) for k, x in v.items()}
    return v


def unit(v):
    v = np.asarray(v, float)
    return v / np.linalg.norm(v)


@dataclass
class Part:
    """One body, built in its own frame.

    kind: 'printed' (STL exported), 'bought' (catalogue item, modelled for fit only),
    'machined' (aluminium / cut extrusion, STEP only), 'beam' (optical envelope, never
    exported as a part).
    """
    name: str
    kind: str = "printed"
    color: str = "#3a3f47"
    opacity: float = 1.0
    material: str = "PETG"
    infill: str = ""
    orientation: str = ""          # print orientation, in words
    print_matrix: list | None = None  # rotation applied for the STL (part frame -> print frame)
    notes: str = ""
    qty_note: str = ""
    cmds: list = field(default_factory=list)
    _sk: int = 0
    _started: bool = False

    # -- low level ----------------------------------------------------------------
    def _op(self, op):
        """Return the operation fields for the next solid feature."""
        if not self._started:
            if op not in ("join", "new"):
                raise ValueError(f"{self.name}: first feature must add material, got {op}")
            self._started = True
            return {"operation": "new", "body_name": "@BODY@"}
        return {"operation": op, "targets": ["@BODY@"]}

    def raw(self, command, params):
        self.cmds.append({"command": command, "params": _r(params)})

    # -- primitives -----------------------------------------------------------------
    def box(self, lo, hi, op="join"):
        lo = np.asarray(lo, float)
        hi = np.asarray(hi, float)
        c = (lo + hi) / 2
        s = np.abs(hi - lo)
        p = {"length": s[0], "width": s[1], "height": s[2], "center": list(c)}
        p.update(self._op(op))
        self.raw("solid.box", p)

    def cyl(self, base, axis, d, h, op="join"):
        p = {"diameter": d, "height": h, "base": list(base), "axis": list(unit(axis))}
        p.update(self._op(op))
        self.raw("solid.cylinder", p)

    def cone(self, base, axis, d0, d1, h, op="join"):
        p = {"diameter": d0, "top_diameter": d1, "height": h, "base": list(base),
             "axis": list(unit(axis))}
        p.update(self._op(op))
        self.raw("solid.cone", p)

    def sphere(self, c, r, op="join"):
        p = {"radius": r, "center": list(c)}
        p.update(self._op(op))
        self.raw("solid.sphere", p)

    def hole(self, p0, direction, d, depth):
        """Round hole of diameter d from point p0 (on the entry face) along direction."""
        u = unit(direction)
        base = np.asarray(p0, float) - u * EPS
        self.cyl(base, u, d, depth + EPS, op="cut")

    def std_hole(self, p0, direction, thread=None, clearance=None, depth=None, fit="normal"):
        """SolidCraft standard hole (solid.hole): tapped (thread "M3": ISO 2306 drill, thread
        recorded) or ISO 273 clearance, from p0 on (or outside, moving along direction to) a face."""
        u = unit(direction)
        # start 0.5 mm in front of the face: the hole moves along u to the first face it meets
        p = {"position": list(map(float, np.asarray(p0, float) - u * 0.5)), "direction": list(u), "targets": ["@BODY@"]}
        if thread:
            p["thread"] = thread
        if clearance:
            p["clearance"] = clearance
            p["fit"] = fit
        if depth is not None:
            p["depth"] = depth
        self.raw("solid.hole", p)

    def thru(self, p0, direction, d, length):
        """Through hole from p0 (outside the body) along direction, over length."""
        self.cyl(p0, direction, d, length, op="cut")

    def rprism_any(self, origin, xdir, ydir, pts, depth, radii, op="cut"):
        """Filleted closed polyline on any plane (cad/gen/dfm.py), extruded along the normal."""
        import dfm
        dfm.rprism(self, pts, origin, xdir, ydir, depth, radii, op=op)

    def dogbone_at(self, floor_pt, d=4.0):
        """solid.dogbone on the pocket floor through floor_pt."""
        self.raw("solid.dogbone", {"faces": [list(map(float, floor_pt))], "diameter": d, "body": "@BODY@"})

    # -- sketch based -------------------------------------------------------------
    def _sketch(self, origin, xdir, ydir):
        self._sk += 1
        name = f"@BODY@_s{self._sk}"
        self.raw("sketch.create", {"plane": {"origin": list(origin), "x_dir": list(unit(xdir)),
                                             "y_dir": list(unit(ydir))}, "name": name})
        return name

    def _extrude(self, name, depth, op, symmetric=False):
        p = {"sketch": name, "distance": depth}
        if symmetric:
            p["direction"] = "symmetric"
        p.update(self._op(op))
        self.raw("solid.extrude", p)

    def prism(self, origin, xdir, ydir, pts, depth, op="join", symmetric=False):
        """Closed polyline pts (sketch x, y) on the plane, extruded along x_dir x y_dir."""
        name = self._sketch(origin, xdir, ydir)
        self.raw("sketch.line", {"points": [list(map(float, p)) for p in pts], "closed": True})
        self.raw("sketch.finish", {})
        self._extrude(name, depth, op, symmetric)

    def slot(self, origin, xdir, ydir, p0, p1, w, depth, op="cut", symmetric=False):
        """Obround slot whose overall ends are p0, p1 (sketch coordinates)."""
        if math.dist(p0, p1) <= w + 1e-6:
            # degenerate slot: a round hole
            c = ((p0[0] + p1[0]) / 2, (p0[1] + p1[1]) / 2)
            o = np.asarray(origin, float) + c[0] * unit(xdir) + c[1] * unit(ydir)
            n = np.cross(unit(xdir), unit(ydir))
            if symmetric:
                self.cyl(o - n * depth / 2, n, w, depth, op=op)
            else:
                self.cyl(o, n, w, depth, op=op)
            return
        name = self._sketch(origin, xdir, ydir)
        self.raw("sketch.slot.overall", {"p0": list(map(float, p0)), "p1": list(map(float, p1)),
                                         "width": w})
        self.raw("sketch.finish", {})
        self._extrude(name, depth, op, symmetric)

    def hexagon(self, origin, xdir, ydir, af, depth, op="cut"):
        """Hexagon (across flats af) centred on origin, for nut traps."""
        r = af / math.sqrt(3)
        pts = [(r * math.cos(math.radians(30 + 60 * k)), r * math.sin(math.radians(30 + 60 * k)))
               for k in range(6)]
        self.prism(origin, xdir, ydir, pts, depth, op=op)

    def revolve(self, origin, xdir, ydir, segments, axis_origin, axis_dir, op="join"):
        """Profile from `segments`: ('line', [pts]) and ('arc', start, through, end)."""
        name = self._sketch(origin, xdir, ydir)
        for seg in segments:
            if seg[0] == "line":
                self.raw("sketch.line", {"points": [list(map(float, p)) for p in seg[1]]})
            else:
                self.raw("sketch.arc.three_point", {"start": list(seg[1]), "through": list(seg[2]),
                                                    "end": list(seg[3])})
        self.raw("sketch.finish", {})
        p = {"sketch": name, "axis": {"origin": list(axis_origin), "dir": list(unit(axis_dir))}}
        p.update(self._op(op))
        self.raw("solid.revolve", p)


# -- placement -------------------------------------------------------------------------
def mat(R=None, t=(0, 0, 0)):
    R = np.eye(3) if R is None else np.asarray(R, float)
    M = np.zeros((3, 4))
    M[:, :3] = R
    M[:, 3] = t
    return M


def rotz(deg):
    a = math.radians(deg)
    return np.array([[math.cos(a), -math.sin(a), 0], [math.sin(a), math.cos(a), 0], [0, 0, 1]])


def roty(deg):
    a = math.radians(deg)
    return np.array([[math.cos(a), 0, math.sin(a)], [0, 1, 0], [-math.sin(a), 0, math.cos(a)]])


def rotx(deg):
    a = math.radians(deg)
    return np.array([[1, 0, 0], [0, math.cos(a), -math.sin(a)], [0, math.sin(a), math.cos(a)]])


def frame(xl, yl, zl):
    """Rotation whose columns are the world images of the part's x, y, z axes."""
    R = np.column_stack([unit(xl), unit(yl), unit(zl)])
    if abs(np.linalg.det(R) - 1) > 1e-6:
        raise ValueError("frame is not a proper rotation")
    return R


def compose(A, B):
    """A after B, both 3x4."""
    RA, tA = np.asarray(A)[:, :3], np.asarray(A)[:, 3]
    RB, tB = np.asarray(B)[:, :3], np.asarray(B)[:, 3]
    return mat(RA @ RB, RA @ tB + tA)


def _subst(obj, name):
    if isinstance(obj, str):
        return obj.replace("@BODY@", name)
    if isinstance(obj, list):
        return [_subst(x, name) for x in obj]
    if isinstance(obj, dict):
        return {k: _subst(v, name) for k, v in obj.items()}
    return obj


def emit(part: Part, name: str, M=None, color=None, opacity=None):
    """Commands that build `part` as body `name`, then place it by M (3x4)."""
    out = _subst(part.cmds, name)
    if M is not None and not np.allclose(np.asarray(M), mat()):
        out.append({"command": "solid.move", "params": {"bodies": [name], "matrix": [[round(float(x), 15) for x in row] for row in np.asarray(M, float)]}})
        # 15 decimals: SolidCraft's rigidity check (|R^T R - I| <= 1e-9) refuses 4-decimal rotations (#92)
    col = color or part.color
    op = part.opacity if opacity is None else opacity
    ap = {"bodies": [name], "color": col}
    if op < 1:
        ap["opacity"] = op
    out.append({"command": "appearance.assign", "params": ap})
    return out


# -- running the CLI --------------------------------------------------------------------
def cli():
    exe = os.environ.get("SOLIDCRAFT_CLI") or shutil.which("solidcraft-cli")
    if not exe:
        raise SystemExit("solidcraft-cli not found: set SOLIDCRAFT_CLI or put it on PATH (see docs/cad/README.md)")
    return exe


CHECK_BUDGET_S = 1800.0     # SolidCraft stops a fit check after 240 s and leaves the rest of the pairs out


def incomplete(results):
    """Fit checks among the results that did not look at every pair (time budget used up)."""
    rs = results if isinstance(results, list) else []
    return [i for i, r in enumerate(rs) if isinstance(r, dict)
            and (r.get("budget_exceeded") or r.get("pairs_not_checked") or (r.get("truncated") and "pairs_candidate" in r))]


def run_script(cmds, script_path, outs=(), save=None, results=False, allow_errors=False):
    os.makedirs(os.path.dirname(script_path), exist_ok=True)
    cmds = [dict(c, params={"budget_s": CHECK_BUDGET_S, **c.get("params", {})}) if c.get("command") == "inspect.interference" else c
            for c in cmds]
    with open(script_path, "w") as f:
        json.dump({"commands": cmds}, f, indent=1)
    args = [cli(), "run", script_path]
    for o in outs:
        args += ["--out", o]
    if save:
        args += ["--save", save]
    if results:
        args += ["--results"]
    if allow_errors:
        args += ["--allow-errors"]
    r = subprocess.run(args, capture_output=True, text=True)
    if r.returncode != 0 and not allow_errors:
        raise RuntimeError(f"solidcraft-cli failed on {script_path}:\n{r.stderr[-4000:]}")
    try:
        res = json.loads(r.stdout)
        bad = incomplete(res)
        if bad:
            raise RuntimeError(f"{script_path}: fit check {bad} ran out of time, pairs were left out")
        return res
    except json.JSONDecodeError:
        return {"raw": r.stdout[-2000:], "stderr": r.stderr[-2000:]}


def snapshot(design, out, width=1600, height=1000, view=None, camera=None, bodies=None,
             no_grid=True, extra=()):
    args = [cli(), "snapshot", design, "--out", out, "--width", str(width), "--height", str(height),
            "--quality", "fine"]
    if view:
        args += ["--view", view]
    if camera:
        args += ["--camera", json.dumps(camera)]
    if no_grid:
        args += ["--no-grid", "--no-axes"]
    for b, spec in (bodies or {}).items():
        args += ["--body", f"{b}:{spec}"]
    args += list(extra)
    r = subprocess.run(args, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"snapshot failed for {out}:\n{r.stderr[-3000:]}")
    return out
