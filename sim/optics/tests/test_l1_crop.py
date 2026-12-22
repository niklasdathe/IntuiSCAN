"""L1 and collimator strips cut along the field (issue #99): the used aperture."""
import copy

import numpy as np


def test_l1_aperture_needed_is_the_telecentric_field_span():
    # Reference: closed form. In a telecentric object space every chief ray runs parallel to the
    # axis, so the bundle at L1 is as tall as the field plus the small cone of NA x distance
    # (NA 0.0033 over about 80 mm: about 0.3 mm a side). An aperture 2 mm wider than the field
    # span passes every field point; one 2 mm narrower than the span cuts off both field edges.
    from sim.optics.receiver import load_params
    from sim.optics import designs as dz
    from sim.optics.mc_builds import _cfg
    p = load_params()
    cfg = _cfg(p, True)
    f0, f1 = (float(v) for v in p["receiver"]["field_X_mm"]["value"])
    span = f1 - f0
    field = np.array([f0, 0.5 * (f0 + f1), f1])
    out = {}
    for ca in (span + 2.0, span - 2.0):
        c = copy.deepcopy(cfg)
        c["L1"]["CA"] = ca
        r = dz.TracedReceiver(p, {}, cfg=c).map(field, 0 * field, transmission=True)
        out[ca] = np.asarray(r["transmission"], float)
    assert np.all(out[span + 2.0] > 0.99)
    assert out[span - 2.0][0] < 0.5 and out[span - 2.0][2] < 0.5 and out[span - 2.0][1] > 0.99
