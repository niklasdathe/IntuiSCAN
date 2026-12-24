"""Field of every simulated build once its sensor is centred (issue #148)."""
import copy
import json
import os

import numpy as np
import pytest

from sim.optics.receiver import TOLERANCE_SETS, sample_perturbation
from sim.optics.studies import cheap_lenses as ch
from sim.optics.studies import field_fit as ff

HERE = os.path.dirname(os.path.abspath(__file__))


def test_a_smaller_l2_gap_widens_the_field():
    # Reference: afocal relay |m| = f2 / f1 and the pair formula f = fa fb / (fa + fb - t) (Hecht, Optics, 5th ed., sec. 6.1-6.2):
    # the field is the sensor row over |m|, so it grows with the ratio of the two focal lengths of L2
    pert = {"sensor": {}}
    w = {}
    for g in (None, 15.0):
        _, f, _ = ff.centred(ff.cfg(g), pert)
        w[g] = f[1] - f[0]
    assert w[15.0] / w[None] == pytest.approx(ch.efl(ch.L2_TODAY, 17.0) / ch.efl(ch.L2_TODAY, 15.0), rel=2e-3)


def test_the_narrowest_build_sees_a_d100_part():
    # Reference: geometry, the edge of a D100 part lies at 50 mm. Seed 139 is the narrowest of the committed run
    pert = sample_perturbation(139, copy.deepcopy(TOLERANCE_SETS["cheap_k9"]))
    _, f, way = ff.centred(ff.cfg(), pert)
    assert ff.covers(f, ff.LEAST) and not ff.covers(f, ff.NEED)
    assert f[1] > 50.5 and abs(way) < ff.SLOT_MM


def test_committed_result():
    # No outside reference: regression on the committed run
    r = json.load(open(os.path.join(HERE, "..", "out", "field_fit.json")))
    assert r["n"] == 240 and r["centred_ok_least"] == 1.0 and len(r["still_short"]) == 5
    assert max(s["dD_centred_um"] for s in r["still_short"]) < 3.0
    assert np.all([s["gap2"] in (15.0, 16.0) for s in r["still_short"]])
