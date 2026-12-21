"""Adapter to the optics workstream's receiver model (sim/optics/receiver.py).

Uses `build_system(params, seed=..., model=...)`.map(X, Y) when it is importable; falls
back to a parametric stand-in with the same signature otherwise.  The adapter adds the
inverse map X(u) at a given depth Y (needed to render pixel-integrated frames).
"""
from __future__ import annotations

import dataclasses

import numpy as np

try:  # optics workstream
    from sim.optics import receiver as _rx  # type: ignore
    HAVE_OPTICS = True
except Exception:  # pragma: no cover - depends on the other workstream
    try:
        import importlib
        _rx = importlib.import_module("optics.receiver")
        HAVE_OPTICS = True
    except Exception:
        _rx = None
        HAVE_OPTICS = False


class StandInSystem:
    """Parametric stand-in: u_px = c + (|m|/p)(X - Xa)(1 + k3 ((X-Xa)/H)^2) + Y*tele(X)."""

    model = "standin"

    def __init__(self, params, seed=None):
        from . import params as P
        r = np.random.default_rng(seed)
        self.Xa = P.v(params, "receiver.optical_axis_X_mm")
        self.m = abs(P.v(params, "receiver.magnification"))
        self.p = P.v(params, "sensor.pitch_um") * 1e-3
        self.n = P.v(params, "sensor.pixels_active")
        j = seed is not None
        self.m *= 1 + (r.normal(0, 0.007) if j else 0)
        self.c = (self.n - 1) / 2 + (r.normal(0, 15) if j else 0)
        self.k3 = r.normal(0, 2e-4) if j else 0.0
        self.tele0 = r.normal(0, 1e-3) if j else 0.0
        self.tele1 = r.normal(0, 2e-5) if j else 0.0

    def map(self, x_obj_mm, y_obj_mm=0.0, z_obj_mm=0.0):
        x, y = np.broadcast_arrays(np.asarray(x_obj_mm, float), np.asarray(y_obj_mm, float))
        h = x - self.Xa
        tele = self.tele0 + self.tele1 * h
        X = h * (1 + self.k3 * (h / 29.2) ** 2) + y * tele
        u_mm = self.m * X
        return dict(u_mm=u_mm, u_px=u_mm / self.p + (self.n - 1) / 2 + (self.c - (self.n - 1) / 2),
                    chief_angle_rad=tele + 0 * u_mm, defocus_obj_mm=y + 0 * u_mm,
                    magnification=np.full_like(u_mm, -self.m), transmission=np.ones_like(u_mm),
                    valid=np.abs(u_mm) < self.n * self.p / 2)

    def perturb_thermal(self, dT_uniform=0.0, dT_gradient=0.0):
        return self


@dataclasses.dataclass
class Receiver:
    """Optics build + inverse mapping."""

    system: object
    x_grid: np.ndarray
    model: str

    @classmethod
    def build(cls, params, seed=None, model="paraxial", dT=0.0, dTgrad=0.0):
        if HAVE_OPTICS and model != "standin":
            try:
                S = _rx.build_system(params, seed=seed, model=model)
            except Exception:
                S = _rx.build_system(params, seed=seed, model="paraxial")
                model = "paraxial"
        else:
            S = StandInSystem(params, seed)
            model = "standin"
        if dT or dTgrad:
            S = S.perturb_thermal(dT_uniform=dT, dT_gradient=dTgrad)
        from . import params as P
        fx = P.v(params, "receiver.field_X_mm")
        if fx[1] - fx[0] > 50:          # TLS-1: grid as before
            grid = np.linspace(-8.0, 58.0, 1321)
        else:
            # beyond ~field + 4 mm the chief rays miss the lens clear aperture and the
            # traced u(X) folds back; the inverse map must only see the monotonic part
            grid = np.arange(fx[0] - 3.5, fx[1] + 3.5 + 1e-9, 0.05)
        return cls(S, grid, model)

    def thermal(self, dT, dTgrad=0.0):
        cache = self.__dict__.setdefault("_th", {})
        key = (round(dT, 4), round(dTgrad, 4))
        if key not in cache:
            cache[key] = self._thermal(dT, dTgrad)
        return cache[key]

    def _thermal(self, dT, dTgrad=0.0):
        return Receiver(self.system.perturb_thermal(dT_uniform=dT, dT_gradient=dTgrad),
                        self.x_grid, self.model)

    def u_px(self, X, Y=0.0):
        return np.asarray(self.system.map(X, Y)["u_px"], float)

    def info(self, X, Y=0.0):
        return self.system.map(X, Y)

    def X_of_u(self, Y=0.0):
        """Return a vectorised inverse u_px -> X at depth Y (monotonic interpolation)."""
        cache = self.__dict__.setdefault("_inv", {})
        key = round(float(Y), 6)
        if key not in cache:
            cache[key] = self._X_of_u(Y)
        return cache[key]

    def _X_of_u(self, Y=0.0):
        u = self.u_px(self.x_grid, Y + 0 * self.x_grid)
        if u[0] > u[-1]:
            return lambda uu: np.interp(uu, u[::-1], self.x_grid[::-1])
        return lambda uu: np.interp(uu, u, self.x_grid)
