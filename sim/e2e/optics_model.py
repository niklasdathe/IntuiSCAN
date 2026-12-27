"""Adapter to the optics workstream's receiver model (sim/optics/receiver.py).

Uses `build_system(params, seed=..., model=...)`.map(X, Y).  The adapter adds the
inverse map X(u) at a given depth Y (needed to render pixel-integrated frames).
"""
from __future__ import annotations

import dataclasses

import numpy as np

from sim.optics import receiver as _rx


@dataclasses.dataclass
class Receiver:
    """Optics build + inverse mapping."""

    system: object
    x_grid: np.ndarray
    model: str

    @classmethod
    def build(cls, params, seed=None, model="paraxial", dT=0.0, dTgrad=0.0):
        S = _rx.build_system(params, seed=seed, model=model)
        if dT or dTgrad:
            S = S.perturb_thermal(dT_uniform=dT, dT_gradient=dTgrad)
        return cls(S, np.linspace(-8.0, 58.0, 1321), model)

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
