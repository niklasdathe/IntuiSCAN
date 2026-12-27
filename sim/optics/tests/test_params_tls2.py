"""params/tls2.yaml, the build design (TLS-2e): checks against closed-form optics."""
import numpy as np
import pytest

from sim.e2e import params as P
from sim.optics import designs as dz
from sim.optics import materials as mat
from sim.optics.receiver import build_system, load_params

LAM = 0.527


def rv(p, k):
    return p["receiver"][k]["value"]


@pytest.fixture(scope="module")
def p():
    return load_params()


def test_default_is_tls2(p):
    # Reference: none outside (owner decision 2026-12-21: TLS-2 is the build design);
    # regression test that every default loader reads the same file.
    assert p["design"]["value"] == "TLS-2e"
    assert P.PARAMS_PATH.name == "tls2.yaml"


def test_l1_efl_matches_gullstrand(p):
    # Reference: thick lens 1/f = (n-1)(2/R - (n-1)t/(n R^2)) of an equiconvex lens, its rear
    # principal plane f (n-1) t / (n R) before the rear vertex, and Gullstrand 1/F = 1/fa + 1/fb
    # - e/(fa fb) (Hecht, Optics, 5th ed., sec. 6.1, 6.2). The second lens has its curved side
    # first, so its front principal plane is on that vertex. Radii from the d-line focal length.
    g = mat.MATERIALS["K9"]
    n, nd = float(g.n(LAM)), float(g.n(dz.LAM_D))
    (sa, f_a, t), (sb, f_b, _) = rv(p, "L1_elements")
    assert (sa, sb) == ("bcx", "cx")
    R = 2 * f_a * (nd - 1)
    fa = 1 / ((n - 1) * (2 / R - (n - 1) * t / (n * R ** 2)))
    fb = f_b * (nd - 1) / (n - 1)
    e = rv(p, "L1_pair_gap_mm") + fa * (n - 1) * t / (n * R)
    F = 1 / (1 / fa + 1 / fb - e / (fa * fb))
    assert rv(p, "L1_efl_mm") == pytest.approx(F, rel=3e-3)


def test_l2_efl_matches_gullstrand(p):
    # Reference: Gullstrand as above; facing PCX pair: both principal planes on the curved
    # vertices, so e = gap.
    g = mat.MATERIALS["K9"]
    n = float(g.n(LAM))
    f = 2 * rv(p, "L2_focal_mm") * (float(g.n(dz.LAM_D)) - 1) / (n - 1)
    e = rv(p, "L2_pair_gap_mm")
    F = 1 / (2 / f - e / f ** 2)
    assert rv(p, "L2_efl_mm") == pytest.approx(F, rel=3e-3)


def test_magnification_is_minus_f2_over_f1(p):
    # Reference: afocal (bi-telecentric) relay m = -f2/f1 (Hecht sec. 6.2).
    assert rv(p, "magnification") == pytest.approx(-rv(p, "L2_efl_mm") / rv(p, "L1_efl_mm"), rel=0.01)


def test_traced_receiver_matches_the_parameter_file(p):
    # Reference: m = -f2/f1 for the traced axis magnification; object at the L1 front
    # focal plane (front focal distance, closed-form paraxial); field covers the owner's
    # required -4..51 mm (owner spec 2026-12-21).
    c = dz._cfg_from_params(p, "bitelecentric")
    S = dz.TracedReceiver(None, cfg=c)
    X = np.array([c["X_axis"] - 0.5, c["X_axis"] + 0.5])
    u = S.map(X, 0 * X, transmission=False)["u_mm"]
    m = (u[1] - u[0]) / 1.0
    assert abs(m) == pytest.approx(rv(p, "L2_efl_mm") / rv(p, "L1_efl_mm"), rel=0.01)
    ffl = dz.ffl_of(dz.lens_surfaces(c["L1"], 20.0, None, "L1"), c["lam_um"])
    assert rv(p, "L1_y_mm") == pytest.approx(ffl, abs=0.02)
    lo, hi = rv(p, "field_X_mm")
    req = p["object"]["required_field_X_mm"]["value"]
    assert lo <= req[0] and hi >= req[1]


def test_receiver_is_option_2_of_the_lens_study(p):
    # Reference: the study's own ray trace, which places stop and sensor from scratch
    # (sim/optics/studies/cheap_lenses.py, docs/optics/cheap-lenses.md; issue #167). Its stop is
    # 0.596 mm wide and its L2 sits 0.02 mm further, the parameter file rounds to 0.60.
    from sim.optics.studies import cheap_lenses as cl
    from sim.optics.studies import short_path as sp
    a = sp.surfaces(cl.option_cfg(cl.OPTIONS["2 L1 double-convex f200 + plano f150"])[0])
    b = sp.surfaces(dz._cfg_from_params(p, "bitelecentric"))
    assert list(a) == list(b)
    assert np.allclose(list(a.values()), list(b.values()), atol=0.04)
    for k, names in (("L1_y_mm", "L1.1"), ("stop_y_mm", "stop"), ("sensor_y_mm", "sensor")):
        assert rv(p, k) == pytest.approx(b[names], abs=0.02)
    assert rv(p, "L2_y_mm") == pytest.approx([b["L2.1"], b["L2.4"]], abs=0.02)


def test_na_and_source_fill(p):
    # Reference: closed form. Object-space NA of a stop at the L1 back focus = half stop / EFL1;
    # source fill sigma = slit image on the stop / stop = slit * EFL1 / (EFL_c * stop)
    # (Hopkins partial coherence, Born & Wolf 7th ed. sec. 10.5).
    na = rv(p, "stop_x_mm") / (2 * rv(p, "L1_efl_mm"))
    assert rv(p, "NA_object") == pytest.approx(na, rel=0.02)
    sig = p["source"]["aperture_x_mm"]["value"] * rv(p, "L1_efl_mm") / (
        p["collimator"]["focal_mm"]["value"] * rv(p, "stop_x_mm"))
    assert P.sigma_ill(P.load()) == pytest.approx(sig, rel=0.02)


def test_slit_fills_the_stop(p):
    # Reference: law of refraction at every surface (Hecht, Optics, 5th ed., sec. 4.4; the ray
    # tracer is checked in test_raytrace.py). A source fills the stop when every ray the
    # receiver accepts, followed back through the collimator, starts on the source (Born &
    # Wolf, 7th ed., sec. 10.5). Allowed: the slit 0.45 mm off centre in X and in Z.
    from sim.optics import transmitter as txm
    from sim.optics.studies import compact as cp
    c = dz._cfg_from_params(p, "bitelecentric")
    S = dz.TracedReceiver(None, cfg=c)
    X = np.linspace(*p["object"]["required_field_X_mm"]["value"], 23)
    rays = cp.stop_rays(S, X)
    t = cp.tx_config(c, "bcx_pair", 100.0, p["collimator"]["center_thickness_mm"]["value"])
    bfl = txm.Transmitter(t, source_shift=0.0).sys.surfaces[-1].origin[1]
    T = txm.Transmitter(t, source_shift=abs(p["source"]["aperture_y_mm"]["value"]) - abs(bfl))
    hx, hz = cp.slit_need(T, rays, len(X))
    assert p["source"]["aperture_x_mm"]["value"] / 2 >= hx.max() + 0.45
    assert p["source"]["aperture_z_mm"]["value"] / 2 >= hz.max() + 0.45
    # On the axis nothing is bent: the source is the image of the stop, stop * EFL_c / EFL1.
    mid = np.argmin(np.abs(X - c["X_axis"]))
    assert hx[mid] == pytest.approx(rv(p, "stop_x_mm") / 2 * p["collimator"]["focal_mm"]["value"]
                                    / rv(p, "L1_efl_mm"), rel=0.06)


def test_mirrored_collimator_misses_by_twice_the_chief_angle():
    # Reference: mirror symmetry (reciprocity), closed form: a collimator identical to L1 and
    # mirrored about the object plane sends light along -theta_R, so it misses the chief ray
    # by 2 theta_R (docs/optics/design.md sec. 5). compact.transmitter_metrics called that
    # case a perfect match before issue #129.
    from sim.optics import transmitter as txm
    from sim.optics.studies import compact as cp
    c = cp.make_cfg(cp.CANDIDATES["TLS-1 (baseline)"])
    S = dz.TracedReceiver(None, cfg=c)
    X = np.linspace(-4, 51, 12)
    th = S.map(X, 0 * X, transmission=False)["chief_angle_rad"]
    y1 = c["L1"]["y"]
    t = cp.tx_config(c, "pcx", 150.0, 12.7)
    t["collimator"]["y"] = y1
    stop_y = [s.origin[1] for s in S.sys.surfaces if s.name == "stop"][0]
    y0 = abs(txm.Transmitter(t, source_shift=0.0).sys.surfaces[-1].origin[1])
    a, _ = txm.Transmitter(t, source_shift=stop_y - y0).beam_slope(X)
    assert np.max(np.abs(a + th)) < 0.05e-3
    assert np.max(np.abs(a - th)) == pytest.approx(2 * np.max(np.abs(th)), rel=0.05)


def test_cad_layout_uses_the_parameter_file(p):
    # Reference: none outside; regression test of issue #129 (two different slits).
    import json
    from pathlib import Path
    lay = json.loads((Path(__file__).resolve().parents[3] / "cad/reports/tls2_layout.json").read_text())
    assert lay["source_aperture_x_mm"] == p["source"]["aperture_x_mm"]["value"]
    assert lay["source_aperture_z_mm"] == p["source"]["aperture_z_mm"]["value"]
    assert -lay["source_y"] == pytest.approx(-p["source"]["aperture_y_mm"]["value"], abs=0.1)
    # needed: 3.1002 mm since issue #167; rounded to the foil's cutting tolerance
    assert lay["slit_needed_mm"][0] + 0.9 <= lay["source_aperture_x_mm"] + p["source"]["aperture_tol_um"]["value"] * 1e-3


@pytest.mark.parametrize("model", ["paraxial", "trace"])
@pytest.mark.parametrize("key", ["receiver.L1_focal_mm", "receiver.L2_focal_mm", "receiver.stop_x_mm", "sensor.pitch_um"])
def test_a_missing_parameter_is_an_error(model, key):
    # Reference: CLAUDE.md, one parameter set drives the optics. A renamed key of tls2.yaml must
    # not bring back the 150 mm and 75 mm lenses of TLS-1.
    p = load_params()
    section, name = key.split(".")
    del p[section][name]
    with pytest.raises(KeyError, match=name):
        build_system(p, model=model)
