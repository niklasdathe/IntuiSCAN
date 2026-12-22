"""A wide pin with both edges in view is as wide as it is (scenes.edge_profile)."""
import numpy as np

from sim.e2e import params as P
from sim.e2e import scenes as S


def test_strip_width_():
    # Reference: geometric optics, a shadow is a diameter wide. The tolerance (60 um) is
    # about the width of the diffraction blur, 0.61 lambda / NA = 98 um from peak to zero.
    b = S.Build(P.load())
    X = np.arange(-6, 54, 0.002)
    for D in (3.0, 8.9, 9.1, 50.0):
        I = S.edge_profile(b.optics, X, [("strip", 24 - D / 2, 24 + D / 2)])
        dark = X[I < 0.25]          # partially coherent edge: a quarter of the open beam
        assert I[np.abs(X - 24) < D / 2 - 0.5].max() < 0.05
        assert abs(dark[-1] - dark[0] - D) < 0.06, D
