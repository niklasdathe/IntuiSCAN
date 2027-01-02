"""Sensor, scene and datum checks against outside references."""
import sys

import numpy as np
import pytest

from sim.e2e import params as P
from sim.e2e import scenes as S
from sim.e2e.sensor import TCD1304


def test_photon_transfer_gain():
    # Reference: EMVA 1288 Release 4.0 eq. 15 (photon transfer): sigma_y^2 = K^2 sigma_d^2
    # + K (mu_y - mu_dark); K = system gain in counts per electron.  Poisson statistics
    # of photo-electrons (shot noise variance = mean).
    s = TCD1304(cg_uV_per_e=5.0, adc_bits=16, analog_gain=-4.0, dark_level_counts=372,  # x16 at 16 bit
                read_noise_mV=0.3, prnu_rms=0.0, dsnu_mV=0.0, seed=1)
    rng = np.random.default_rng(0)
    K = 5.0e-6 * 4.0 / (3.3 / 2 ** 16)
    assert s.dn_per_e == pytest.approx(K, rel=1e-12)
    mus, vs = [], []
    for e in (0.0, 2e4, 6e4):
        fr = np.array([s.expose(np.full(s.active_count, e), 1e-4, rng) for _ in range(40)], float)
        a = fr[:, s.active]
        d = (a[0::2] - a[1::2])
        mus.append(a.mean())
        vs.append((d ** 2).mean() / 2)
    slope = (vs[2] - vs[0]) / (mus[2] - mus[0])     # counts rise with light
    assert slope == pytest.approx(K, rel=0.05)


def test_kinematic_roughness():
    # Reference: kinematic roughness of turning, Ra = f^2 / (32 r_eps) (e.g. Shaw, Metal
    # Cutting Principles 2nd ed. §20; Sandvik Coromant Technical Guide, turning, surface
    # finish formula Ra ~ f^2/(32 r) ... unverified edition) — f = 0.2 mm, r = 0.8 mm -> 1.5625 µm.
    assert S.turned_Ra_um(0.2, 0.8) == pytest.approx(1.5625, rel=1e-12)
    assert S.feed_for_Ra(1.5625, 0.8) == pytest.approx(0.2, rel=1e-12)


def test_turned_profile_mean_line_depth():
    # Reference: closed form of the kinematic profile of turning (Shaw, Metal Cutting
    # Principles 2nd ed. §20: circular valleys of the nose radius, sharp peaks, peak to
    # valley f^2/(8 r)).  Height above the valley u^2/(2r) + u^4/(8 r^3), averaged over the
    # feed: f^2/(24 r) + f^4/(640 r^3); the mean line lies Rt minus that below the peaks.
    f, r = 0.1, 0.4
    part = S.Part("t", D=10.0, surface="turned", feed_mm=f, nose_r_mm=r)
    z = np.linspace(0, f, 200001)[:-1]
    dep = 5.0 - part.r_profile(z)
    Rt = r - np.sqrt(r ** 2 - f ** 2 / 4)
    assert dep.min() == pytest.approx(0, abs=1e-12) and dep.max() == pytest.approx(Rt, rel=1e-9)
    assert dep[0] < 1e-12 and dep[len(z) // 2] == pytest.approx(Rt, rel=1e-6)   # valley mid-feed
    assert dep.mean() == pytest.approx(Rt - f ** 2 / (24 * r) - f ** 4 / (640 * r ** 3), rel=1e-4)
    # Sharp peaks give a positive skewness Rsk (ISO 21920-2); of a parabola h t^2 over
    # t in [-1, 1] it is (16/945)/(4/45)^1.5.
    h = -(dep - dep.mean())
    assert (h ** 3).mean() / (h ** 2).mean() ** 1.5 == pytest.approx((16 / 945) / (4 / 45) ** 1.5, rel=0.01)


def test_odd_lobe_constant_width():
    # Reference: ISO 12181-1:2011 (roundness) notes that two-point (diametral) measurement
    # cannot detect odd-lobed form; a small-amplitude 3-lobe support function
    # h(t) = R + a cos 3t has constant width h(t) + h(t + pi) = 2R.
    part = S.Part("lobe", D=20.0, lobes=3, lobe_amp_mm=0.003)
    th = np.linspace(0, 2 * np.pi, 73)
    w = part.support(th, 0.0, +1) + part.support(th, 0.0, -1)
    assert np.ptp(w) < 2e-5                    # mm; numerical support function on 2048 points
    assert np.ptp(part.support(th, 0.0, +1)) == pytest.approx(0.006, rel=0.02)


def test_sigma_from_source_aperture():
    # Reference: Hopkins partial-coherence fill factor sigma = NA_ill / NA_obj with
    # NA_ill = (a/2)/f_T for a uniform source of width a in the collimator focal plane
    # (Born & Wolf 7th ed. §10.5.2).  params 0.2.0: a = 3.2 mm, f_T = 150, NA 0.003.
    p = P.load()
    a = P.v(p, "source.aperture_x_mm")
    expected = (a / 2 / P.v(p, "collimator.focal_mm")) / P.v(p, "receiver.NA_object")
    assert P.sigma_ill(p) == pytest.approx(expected, rel=1e-12)


def test_rust_estimator_on_capture_closed_form_scale(tmp_path):
    # Reference: paraxial magnification of the nominal 4f receiver, |m| = f2/f1 (paraxial
    # ABCD, Hecht §6.2): two pins of diameter D1, D2 centred on the axis give top edges
    # (D2 - D1)/2 apart in object space = (D2 - D1)/2 * |m| / pitch pixels apart.  The
    # diffraction offset of the 50 % point is the same for both edges (same ESF), so it
    # cancels in the difference.  No calibration involved; checks the whole chain
    # scenes -> raw-v1 -> Rust replay.
    from sim.e2e import pipeline as PL
    p = P.load()
    b = S.Build(p, seed=None, optics_model="paraxial", sensor_kw=dict(prnu_rms=0.01))
    m = S.Machine(rpm=0, runout_sync_um=0, runout_async_um=0, vib_um=0, headstock_drift_um=0,
                  straight_um_per_300=0)
    rng = np.random.default_rng(3)
    S.write_dark_flat(b, tmp_path, rng, n=16)
    us = []
    for D in (20.0, 40.0):
        S.capture(b, m, S.Part("pin", D=D), S.Shot(n=10), tmp_path / f"p{D:g}", rng)
        e = PL.edges(tmp_path / f"p{D:g}", "fit")
        _, top, _ = PL.per_frame(e, use="u_px")
        us.append(np.nanmean(top))
    mag = abs(b.rx.system.f2 / b.rx.system.f1) if hasattr(b.rx.system, "f2") else 0.5
    expected = 10.0 * mag / 8e-3
    assert us[1] - us[0] == pytest.approx(expected, rel=2e-4)


def quiet(**kw):
    """A sensor without noise worth speaking of (many electrons, fine ADC)."""
    base = dict(cg_uV_per_e=1e-4, adc_bits=16, analog_gain=-4.0, dark_level_counts=372, read_noise_mV=0.0,
                prnu_rms=0.0, dsnu_mV=0.0, dark_mV_per_10ms=0.0)
    return TCD1304(**{**base, **kw})


@pytest.mark.parametrize("params", ["tls2", "tls1"])
def test_counts_are_those_of_the_sensor_board(params):
    # Reference: closed form of the circuit. Inverting amplifier, V = V_trim (1 + Rf/Ri) - V_OS Rf/Ri,
    # with the resistors of the board's parts list (electronics/sensor_board/design.py); the CCD's OS falls by
    # at most 0.6 V (Toshiba TCD1304DG datasheet rev. 1.5 p. 3). A follower gives V = V_OS: the TLS-1 record.
    sys.path.insert(0, str(P.REPO / "electronics" / "sensor_board"))
    import bringup as B
    import design as D
    p = P.load(P.REPO / "params" / f"{params}.yaml")
    s = TCD1304.from_params(p, prnu_rms=0.0, dsnu_mV=0.0, read_noise_mV=0.0, dark_mV_per_10ms=0.0, tte=1.0,
                            imbalance=0.0, lag_mV=0.0)
    os_dark = 2.5
    for fill in (0.0, 0.5, 1.5):
        os_ = os_dark - 0.6 * min(fill, 1.0)
        v = D.os_gain(os_, D.trim_for(os_dark, B.V_DARK_OUT)) if params == "tls2" else os_
        y = s.expose(np.full(s.active_count, fill * s.full_well_e), 1e-4, np.random.default_rng(0))[s.active]
        assert y.mean() == pytest.approx(v / 3.3 * 4096, abs=1.0)
    assert s.polarity == ("normal" if params == "tls2" else "inverted")


def test_total_transfer_efficiency():
    # Reference: Toshiba TCD1304DG datasheet rev. 1.5 (2026-05-20) p. 3, total transfer
    # efficiency 95 % typ = the part of the last packet that arrives in its own element;
    # two registers (block diagram p. 2), so the rest comes two elements later. Charge is
    # conserved (Janesick, Scientific Charge-Coupled Devices, 2001, ch. 5).
    s = quiet(tte=0.95)
    e = np.zeros(s.elements)
    last = s.elements - 1
    e[last] = 1e5
    assert s.transfer(e)[last] == pytest.approx(0.95e5, rel=1e-12)
    e[:] = 0
    e[1801] = 1e5                                # half way: half the transfers
    o = s.transfer(e)
    assert o[1801] == pytest.approx(1e5 * 0.95 ** (901 / 1847), rel=1e-12)
    assert o.sum() == pytest.approx(1e5, rel=1e-9)
    assert o[1802] == 0 and o[1803] > 0.99 * (1e5 - o[1801] - o[1805])


def test_transfer_loss_moves_an_edge_by_two_elements_per_transfer_lost():
    # Reference: closed form. Deferral by j packets is Poisson(L), so its mean is L packets =
    # 2 L elements, and an edge (the integral of its line spread) moves by that mean whatever
    # its shape. At the end of the line 2 * -ln(0.95) = 0.103 elements.
    s = quiet(tte=0.95)
    k = np.arange(s.elements)
    u0 = 3000.0
    e = 1e5 / (1 + np.exp((k - u0) / 1.5))       # bright before, dark after the edge
    d = s.transfer(e) - e
    d[:2980] = 0                                 # charge that crossed into the edge from the plateau
    L = -np.log(0.95) * (u0 / 2 + 1) / 1847
    assert d.sum() / 1e5 == pytest.approx(2 * L, rel=0.01)


def test_register_imbalance():
    # Reference: Toshiba TCD1304DG datasheet rev. 1.5 p. 3, note 3: |mean of the odd elements
    # - mean of the even| / mean of all, <= 3 %.
    s = quiet(imbalance=0.03)
    sig = s.counts_to_e(s.expose(np.full(s.active_count, 0.5 * s.full_well_e), 1e-4, np.random.default_rng(0)))[s.active]
    assert abs(sig[0::2].mean() - sig[1::2].mean()) / sig.mean() == pytest.approx(0.03, rel=0.02)


def test_shutter_lag_limits():
    # Reference: Toshiba TCD1304DG datasheet rev. 1.5 p. 3: at most 10 mV of image lag. A dark
    # frame after a saturated one shows that, in both models of the lag.
    for trap in (False, True):
        s = quiet(lag_mV=10.0, lag_trap=trap)
        full = np.full(s.active_count, s.full_well_e)
        sig = s.counts_to_e(s.expose(0 * full, 1e-4, np.random.default_rng(0), before_e_active=full))[s.active]
        assert sig.mean() * s.cg_uV_per_e * 1e-3 == pytest.approx(10.0, rel=0.01)


def test_light_loss_of_the_glass_surfaces():
    # Reference: Fresnel equations at normal incidence, R = ((n - 1)/(n + 1))^2 (Hecht, Optics,
    # 5th ed., sec. 4.6.3), n of K9 at 527 nm (Sellmeier, sim/optics/materials.py). 6 lenses =
    # 12 surfaces, 2 windows = 4; two aluminium mirrors at 0.90 (assumed).
    from sim.optics import materials as mat
    p = P.load()
    n = float(mat.MATERIALS["K9"].n(P.v(p, "source.wavelength_nm") * 1e-3))
    T = 1 - ((n - 1) / (n + 1)) ** 2
    ph = P.sim(p)["photometry"]
    assert ph["optics_transmission"] == pytest.approx(T ** 12 * 0.90 ** 2, abs=0.005)
    assert ph["window_transmission"] == pytest.approx(T ** 4, abs=0.005)
