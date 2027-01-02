"""Can a bench set the receiver by itself? Closed loop on the simulated receiver (issue #222).

python -m sim.optics.studies.bench_align [--n 120] [--jobs 4]

A toleranced receiver of TLS-2e is put together with the errors of hand assembly. Motors hold its
adjustable parts, the scanner's own live signal says where an edge lies on the sensor, and a
controller that knows only the design moves the motors until the signals are those of the design.

Motors: mirror (two angles), stop (X, Z and along the beam), sensor (focus). The sensor board's own
X slots stay in the middle: the mirror does the same job.

Signals. The lower edge is that of a 10 mm pin whose centre is 2 mm above the spindle axis (X -3 to 7:
at X -5, the edge of a pin on the axis, lenses that enlarge too much put it beside the sensor). The upper
edge is the other side of this pin, or that of a second pin near the far end of the field. The second pin
comes in after two corrections with the first one, which bring both edges onto the sensor:
  place      where the middle of the field lands on the sensor, carried over from both edges with the
             distance between them, because the lenses change the scale by some percent -> mirror
  parallel   how far each edge moves when the pin moves +-5 mm along the beam -> stop X (both edges
             alike) and stop along the beam (edges against each other)
  focus      how far the upper edge moves when the stop moves +-0.3 mm in X: a blurred edge moves,
             a sharp one stays (the split-aperture principle of phase-detection autofocus)
  height     which Z the pixel row looks at, found with the end face of the pin -> mirror tip
  light      middle of the stop's Z travel over which the light is constant     -> stop Z

Everything is a prediction of the ray-trace model. The assembly errors, the noise of the signals and
the errors of the motors are assumed (below).
"""
from __future__ import annotations

import argparse
import copy
from functools import lru_cache
from multiprocessing import Pool

import numpy as np

from .common import C, plt, save_json, savefig
from .. import designs as dz
from .. import mc_builds as mcb
from ..receiver import load_params, pv, sample_perturbation
from . import compact as cp
from . import short_path as sp

MOTORS = ["mirror", "mirror tip", "stop X", "stop Z", "stop along beam", "focus"]
UNIT = ["mrad", "mrad", "mm", "mm", "mm", "mm"]
SIGNALS = ["place", "parallel, upper edge", "parallel, lower edge", "focus", "height", "light"]
X_LOW, DY, D_STOP = -3.0, 5.0, 0.3
ONE_PIN, TWO_PINS = 7.0, 45.0          # X of the upper edge
# Travel of the slots and screws of the head: mirror +-1 deg, stop +-1 mm across (foot), +-1.75 mm up and down (foil) and
# +-6 mm along the beam, focus +-5 mm (cad/gen/tls2v3.py, params receiver.adjust).
RANGE = np.array([17.45, 17.45, 1.0, 1.75, 6.0, 5.0])
STOP_Y = 4
# Errors before the bench starts (sigma, assumed): parts screwed on by hand against the drawing
START = np.array([5.0, 5.0, 0.5, 0.5, 0.2, 1.0])
# One motor move ends within this of the wanted place (sigma, assumed), plus 2 % of the way
MOTOR_ERR, MOTOR_GAIN = np.array([0.05, 0.05, 0.005, 0.005, 0.005, 0.005]), 0.02
# Noise of a signal (sigma, assumed): edge 0.02 px (average of some 50 frames), end face of the pin
# 0.02 mm, middle of the light plateau 0.03 mm of stop travel
EDGE_PX, HEIGHT_MM, LIGHT_MM = 0.02, 0.02, 0.03
STEPS = 6
FIRST_SEED = 1001      # the procedure was worked out on the receivers 1 to 120; the result is for others


def config():
    """TLS-2e with its fold, every part where the drawing puts it: nothing follows the real focal lengths."""
    p = load_params()
    c = dz._cfg_from_params(p, None)
    c["align"] = {"stop_to_focus": False, "L2_to_stop": False}
    end = max(s.origin[1] for s in dz.TracedReceiver(None, cfg=c).sys.surfaces if s.name.startswith("L1"))
    c["folds"] = [dict(after="L1", gap=float(pv(p, "receiver", "fold_rx_y_mm")) - end, angle_deg=45.0)]
    return c


class Bench:
    """One receiver on the bench. `q` are the motor positions, 0 = as drawn; `pert` its parts' errors."""

    def __init__(self, cfg, pert=None):
        self.cfg, self.pert = cfg, copy.deepcopy(pert or {})
        self.drawn = dz.TracedReceiver(None, cfg=cfg)
        self.gap = self.drawn.b["info"]["img_gap_nominal"]

    def receiver(self, q):
        p = copy.deepcopy(self.pert)

        def put(el, **kw):
            for k, v in kw.items():
                p.setdefault(el, {})
                p[el][k] = p[el].get(k, 0.0) + v
        put("fold", tilt_z=q[0] * 1e-3, tilt_x=q[1] * 1e-3)
        put("stop", dx=q[2], dz=q[3], dy=q[4])
        put("sensor", dy=q[5])
        # the model puts the sensor at the focus of this very lens; the bench does not know that place
        own = dz.TracedReceiver(None, p, cfg=self.cfg).b["info"]["img_gap_nominal"]
        put("sensor", dy=self.gap - own)
        return dz.TracedReceiver(None, p, cfg=self.cfg)

    @staticmethod
    def edges(S, X, Y):
        P, _ = S._obj(np.asarray(X, float), np.asarray(Y, float), 0.0)
        D = S.chief(P)
        q, _, _ = S._to_sensor(P, D)
        ax = S.sys.surfaces[0].R
        return -q[:, 0] / S.pitch, q[:, 1], -(D @ ax[:, 1]) / (D @ ax[:, 2])

    def measure(self, q, up_x, rng=None):
        """The six signals with the upper edge at `up_x`; NaN when their edge is off the sensor."""
        lo0, up0, mid0 = self.edges(self.drawn, [X_LOW, up_x, self.drawn.Xa], [0, 0, 0])[0]
        reach = (mid0 - up0) / (up0 - lo0)         # from the upper edge to mid-field, in distances of the edges
        S = self.receiver(q)
        u, z, cz = self.edges(S, [up_x] * 3 + [X_LOW] * 3 + [S.Xa], [0, DY, -DY] * 2 + [0])
        a, b = (self.edges(self.receiver(np.asarray(q) + [0, 0, s * D_STOP, 0, 0, 0]), [up_x], [0])[0][0] for s in (1, -1))
        n = rng.normal(0, 1, 10) if rng is not None else np.zeros(10)
        n[:8] *= EDGE_PX
        half = S.npx / 2 - 8
        up, lo = np.all(np.abs(u[:3]) < half), np.all(np.abs(u[3:6]) < half)
        m = abs(mag(self.cfg))
        width = u[0] - u[3] + n[0] - n[3] if up and lo else up0 - lo0
        return np.array([u[0] + n[0] + reach * width if up else np.nan, u[1] - u[2] + n[1] - n[2] if up else np.nan,
                         u[4] - u[5] + n[4] - n[5] if lo else np.nan, a - b + n[6] - n[7] if up else np.nan,
                         z[6] / m + n[8] * HEIGHT_MM, (cz[6] * S.b["info"]["efl1"]) + n[9] * LIGHT_MM])


def mag(cfg):
    p = load_params()
    return float(pv(p, "receiver", "magnification"))


@lru_cache
def design(up_x):
    """Signals of the design and how they answer to the motors (central differences)."""
    B = Bench(config())
    h = np.array([0.5, 0.5, 0.1, 0.1, 0.5, 0.2])
    J = np.stack([(B.measure(e * h, up_x) - B.measure(-e * h, up_x)) / (2 * hh) for e, hh in zip(np.eye(6), h)], 1)
    return B.measure(np.zeros(6), up_x), J


def align(B, q0, rng, motors, upper):
    """Measure, solve with the design's J, move, once per entry of `upper` (X of the upper edge); returns all positions."""
    q, path = np.array(q0, float), [np.array(q0, float)]
    for up_x in upper:
        target, J = design(up_x)
        s = B.measure(q, up_x, rng)
        ok = np.isfinite(s)
        if not ok.any():
            break
        # rows in units of their noise, so that the solution of an incomplete set is a sensible one
        w = 1 / np.array([EDGE_PX] + [EDGE_PX * 2 ** 0.5] * 3 + [HEIGHT_MM, LIGHT_MM])
        A = (w[:, None] * J * RANGE)[np.ix_(ok, motors)]
        d = np.zeros(6)
        d[motors] = np.linalg.lstsq(A, (w * (target - s))[ok], rcond=1e-6)[0] * RANGE[motors]
        real = d * (1 + rng.normal(0, MOTOR_GAIN, 6)) + rng.normal(0, MOTOR_ERR)
        real[[i for i in range(6) if i not in motors]] = 0.0
        q = np.clip(q + real, -RANGE, RANGE)
        path.append(q.copy())
    return path


def quality(S, seed, accuracy=True):
    """What the module is worth: field, slant of the light, blur, and the error on D after calibration."""
    X = np.linspace(-3.5, 50.5, 19)
    o = S.map(X, 0 * X, transmission=False)
    half = S.npx * S.pitch / 2
    r = dict(field_ok=bool(np.all(np.abs(o["u_mm"][[0, -1]]) <= half)),
             chief_mrad=float(np.max(np.abs(o["chief_angle_rad"])) * 1e3),
             blur_waves=float(np.max(np.abs(o["defocus_waves"]))))
    if accuracy and r["field_ok"]:
        A = dict(mcb.ASSUMPTIONS, cal_refs=cp.CAL_SETS[sp.CAL_B])
        rng = np.random.default_rng(10_000_000 + seed)
        f = mcb.build_field(S)
        g, _ = mcb.calibrate(S, rng, f, A=A)
        ev = mcb.evaluate(S, g, rng, (max(f[0], -3.5), min(f[1], 50.5)), A=A)
        r["dD_um"] = float(2 * np.max(np.abs(ev["eps_um"])))
    return r


def build(seed):
    """Errors of the parts (receiver.TOLERANCE_SETS['cheap_k9']) and of the assembly."""
    p = sample_perturbation(seed)
    for k in ("dx", "dz", "dy"):          # these are the motors' own axes, drawn from START instead
        p["stop"][k] = 0.0
    p["sensor"]["dy"] = 0.0
    return p, np.random.default_rng(500_000 + seed).normal(0, START)


VARIANTS = {"stop fixed along the beam, one pin": ([0, 1, 2, 3, 5], [ONE_PIN] * STEPS),
            "stop also moves along the beam, one pin": (list(range(6)), [ONE_PIN] * STEPS),
            "stop also moves along the beam, two pins": (list(range(6)), [ONE_PIN] * 2 + [TWO_PINS] * (STEPS - 2))}
LOCK = np.array([0.5, 0.5, 0.05, 0.05, 0.05, 0.05])      # shift while the glue cures (sigma, assumed: large)


def _job(seed):
    pert, q0 = build(seed)
    B = Bench(config(), pert)
    out = dict(seed=seed, start=quality(B.receiver(q0), seed, accuracy=False))
    for name, (motors, upper) in VARIANTS.items():
        rng = np.random.default_rng(900_000 + seed)
        path = align(B, q0, rng, motors, upper)
        steps = [quality(B.receiver(q), seed, accuracy=False) for q in path]
        q = path[-1]
        out[name] = dict(steps=steps, q=q, end=quality(B.receiver(q), seed),
                         locked=quality(B.receiver(q + rng.normal(0, LOCK)), seed))
    return out


def summary(rows):
    s = lambda v, p: float(np.percentile(v, p))
    d = [r["dD_um"] for r in rows if "dD_um" in r]
    c, b = [r["chief_mrad"] for r in rows], [r["blur_waves"] for r in rows]
    return dict(field_ok=float(np.mean([r["field_ok"] for r in rows])), chief_p50=s(c, 50), chief_p95=s(c, 95),
                blur_p50=s(b, 50), blur_p95=s(b, 95),
                **(dict(dD_p50=s(d, 50), dD_p95=s(d, 95), n_dD=len(d)) if d else {}))


def figure(rows):
    f, ax = plt.subplots(1, 3, figsize=(11.5, 3.7))
    col = dict(zip(VARIANTS, (C["orange"], C["sky"], C["blue"])))
    for a, key, lab in ((ax[0], "chief_mrad", "largest slant of the light in the field (mrad)"),
                        (ax[1], "blur_waves", "largest blur in the field (waves)")):
        for name in VARIANTS:
            v = np.array([[s[key] for s in r[name]["steps"]] for r in rows])
            k = np.arange(v.shape[1])
            a.fill_between(k, np.percentile(v, 5, 0), np.percentile(v, 95, 0), color=col[name], alpha=0.2, lw=0)
            a.plot(k, np.median(v, 0), "o-", color=col[name], ms=4, label=name)
        a.set_yscale("log")
        a.set_xlabel("corrections made by the bench")
        a.set_ylabel(lab)
    ax[1].axhline(0.25, color=C["grey"], ls="--", lw=0.8)
    ax[1].text(STEPS, 0.27, "Rayleigh limit", fontsize=7, ha="right", color=C["grey"])
    ax[0].legend(fontsize=7)
    for name in VARIANTS:
        d = np.sort([r[name]["end"].get("dD_um", np.inf) for r in rows])
        ax[2].plot(d, (np.arange(len(d)) + 1) / len(d) * 100, color=col[name], lw=2, label=name)
        d = np.sort([r[name]["locked"].get("dD_um", np.inf) for r in rows])
        ax[2].plot(d, (np.arange(len(d)) + 1) / len(d) * 100, color=col[name], lw=1, ls=":")
    ax[2].set_xlim(0, 5)
    ax[2].axvline(3.0, color=C["grey"], ls="--", lw=0.8)
    ax[2].set_xlabel("worst error on D after calibration (um)\ndotted: glue moved the parts")
    ax[2].set_ylabel("receivers at or below (%)")
    f.suptitle(f"{len(rows)} simulated receivers set by the bench (line: median, band: 5 to 95 %)", fontsize=10)
    f.tight_layout()
    return savefig(f, "bench_align.png")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=120)
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args(argv)
    with Pool(a.jobs) as p:
        rows = p.map(_job, range(FIRST_SEED, FIRST_SEED + a.n), chunksize=2)
    target, J = design(TWO_PINS)
    res = dict(label="prediction", n=a.n, motors=MOTORS, unit=UNIT, signals=SIGNALS, design_signals=target, response=J,
               start=summary([r["start"] for r in rows]), variants={})
    for name in VARIANTS:
        q = np.abs([r[name]["q"] for r in rows])
        res["variants"][name] = dict(end=summary([r[name]["end"] for r in rows]), locked=summary([r[name]["locked"] for r in rows]),
                                     travel_p95=np.percentile(q, 95, 0), travel_max=q.max(0),
                                     at_end_of_travel=np.mean(q >= RANGE - 1e-9, 0))
    print({k: v for k, v in res["start"].items()})
    for k, v in res["variants"].items():
        print(k, *(f"\n  {i}: {np.round(x, 3) if not isinstance(x, dict) else x}" for i, x in v.items()))
    print(np.round(J, 3))
    figure(rows)
    save_json(res, "bench_align.json")
    return res


if __name__ == "__main__":
    main()
