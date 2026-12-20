"""Zusatzgrößen und Ereignis-Bewertung (Berichte B und C)."""
import numpy as np
import pytest

from bm45745.timeutil import calendar_to_jd
from conftest import needs_ephemeris


@pytest.fixture(scope="module")
def eclipse_1999():
    from bm45745 import solar
    jd0 = calendar_to_jd(1999, 8, 11)
    jd, ph = solar.lunar_phases(jd0 - 20, jd0 + 2)
    jc = jd[ph == 0][-1]
    g = solar.global_eclipse(jc)
    return dict(eclipse_id="T", jd_conj=jc, jd_greatest=g.jd_greatest, gamma=g.gamma, type=g.kind,
                jd_full_prev=jd[(ph == 2) & (jd < jc)][-1])


@needs_ephemeris
def test_sunrise_quantities_consistent(eclipse_1999):
    from bm45745.solar import local_circumstances
    lam = np.arange(0, 360, 0.5)
    loc = local_circumstances(eclipse_1999["jd_greatest"], lam)
    m = loc["sunrise_in_eclipse"]
    assert m.any()
    assert np.all(loc["jd_c1"][m] < loc["jd_sunrise"][m])
    assert np.all(loc["jd_sunrise"][m] < loc["jd_c4"][m])
    assert np.all(loc["mag_at_sunrise"][m] <= loc["mag_max"][m] + 1e-9)
    assert np.all(loc["us_c4_after_sunrise"][m] > 0)
    pa = loc["pa_moon_c1"][np.isfinite(loc["pa_moon_c1"])]
    assert np.all((pa >= 0) & (pa < 360))


@needs_ephemeris
def test_position_angle_north():
    """Liegt der Mond in Deklination nördlich der Sonne, muss PA nahe 0° sein (γ > 0)."""
    from bm45745.solar import local_circumstances
    from bm45745.geometry import lambda_eff
    jd = calendar_to_jd(1999, 8, 11.46)       # Mond nördlich der Sonnenmitte (γ = +0.51)
    loc = local_circumstances(jd, np.array([lambda_eff(64.0, 0.0)]), lat_deg=0.0, height_m=0)
    pa = loc["pa_moon_max"][0]
    assert min(pa, 360 - pa) < 60


@needs_ephemeris
def test_planet_altitude_helper_matches_skyfield():
    from skyfield.api import wgs84
    from bm45745 import config
    from bm45745.ephemeris import ephemeris, timescale
    from bm45745.events import _alt, _planet_radec
    from bm45745.geometry import lambda_eff
    ts, eph = timescale(), ephemeris()
    t_e = 2451545.0
    radec, g0 = _planet_radec(t_e, ("venus", "jupiter"))
    site = eph["earth"] + wgs84.latlon(config.BABYLON_LAT_DEG, config.BABYLON_LON_DEG, config.BABYLON_HEIGHT_M)
    for dtd in (0.0, 0.08):                    # bis ~2 h: Sternzeit-Extrapolation
        t = ts.tt_jd(t_e + dtd)
        lam = lambda_eff(float(t.delta_t))
        for pl, key in (("venus", "venus barycenter"), ("jupiter", "jupiter barycenter")):
            alt_sky = site.at(t).observe(eph[key]).apparent().altaz()[0].degrees
            alt_me = _alt(radec[pl], g0, t_e, np.array([t_e + dtd]), np.array([lam]))[0]
            assert alt_me == pytest.approx(alt_sky, abs=0.15), (pl, dtd)


@needs_ephemeris
def test_evaluators_run(eclipse_1999):
    from bm45745.events import EVALUATORS
    for name, fn in EVALUATORS.items():
        row, models = fn(eclipse_1999)
        assert "J_nominal" in row and len(models) == 8, name


@pytest.fixture(scope="module")
def lunar_2000():
    """Totale Mondfinsternis 2000-01-21 (Mitte ≈ 04:44 UT)."""
    from bm45745 import solar
    from bm45745.lunar import lunar_eclipse
    jd0 = calendar_to_jd(2000, 1, 21)
    jd, ph = solar.lunar_phases(jd0 - 5, jd0 + 5)
    return lunar_eclipse(jd[ph == 2][0])


@needs_ephemeris
def test_lunar_contact_pa_east_limb(lunar_2000):
    """Der Mond läuft von Westen in den Schatten: U1 am Ostrand (PA 0–180°), U4 am Westrand."""
    from bm45745.events import lunar_contact_pa
    assert 0 < lunar_contact_pa(lunar_2000["jd_u1"]) < 180
    assert 180 < lunar_contact_pa(lunar_2000["jd_u4"]) < 360


@needs_ephemeris
def test_lunar_six_matches_skyfield_almanac(lunar_2000):
    """Sonnenuntergang/-aufgang und Mondauf-/-untergang gegen Skyfield-Almanach (Babylon, ΔT 2000)."""
    from skyfield import almanac
    from skyfield.api import wgs84
    from bm45745 import config
    from bm45745.ephemeris import ephemeris, timescale
    from bm45745.events import lunar_six_and_timing
    from bm45745.geometry import lambda_eff
    ts, eph = timescale(), ephemeris()
    t_mid = ts.tt_jd(lunar_2000["jd_mid"])
    lam = np.array([lambda_eff(float(t_mid.delta_t))])
    six = lunar_six_and_timing(lunar_2000, lam)
    obs = eph["earth"] + wgs84.latlon(config.BABYLON_LAT_DEG, config.BABYLON_LON_DEG, config.BABYLON_HEIGHT_M)
    t0, t1 = ts.tt_jd(lunar_2000["jd_mid"] - 0.9), ts.tt_jd(lunar_2000["jd_mid"] + 0.9)

    def events(body, rising):
        f = almanac.find_risings if rising else almanac.find_settings
        t, ok = f(obs, eph[body], t0, t1)
        return t.tt[ok]

    ss = max(x for x in events("sun", False) if x <= lunar_2000["jd_mid"])
    sr = min(x for x in events("sun", True) if x > ss)
    mr = min(events("moon", True), key=lambda x: abs(x - ss))
    ms = min(events("moon", False), key=lambda x: abs(x - sr))
    tol_min = 1.5
    assert six["jd_sunset"][0] == pytest.approx(ss, abs=tol_min / 1440)
    assert six["jd_sunrise"][0] == pytest.approx(sr, abs=tol_min / 1440)
    assert six["me_us"][0] == pytest.approx((ss - mr) * 360, abs=tol_min / 4 * 2)
    assert six["na_us"][0] == pytest.approx((ms - sr) * 360, abs=tol_min / 4 * 2)


@needs_ephemeris
def test_sirius_invisible_in_june_visible_in_winter():
    """Sirius ist in Babylon um Ende Juni unsichtbar, im Januar sichtbar (Bogensicht 8.5°)."""
    from bm45745.events import sirius_visible
    assert sirius_visible(calendar_to_jd(2000, 6, 30), 8.5) == (False, False)
    assert any(sirius_visible(calendar_to_jd(2000, 1, 15), 8.5))
    assert sirius_visible(calendar_to_jd(2000, 8, 25), 8.5)[0]      # heliakischer Aufgang erfolgt


@needs_ephemeris
def test_c1_before_sunset_plus_after_sunrise_is_day_arc(eclipse_1999):
    """Zeit seit Aufgang + Zeit bis Untergang am 1. Kontakt = Tagbogen 2·H0."""
    from bm45745.solar import local_circumstances
    from bm45745.geometry import sunrise_hour_angle
    from bm45745.ephemeris import apparent_radec, tt
    lam = np.arange(0, 360, 0.5)
    loc = local_circumstances(eclipse_1999["jd_greatest"], lam)
    m = np.isfinite(loc["us_c1_after_sunrise"]) & (loc["us_c1_after_sunrise"] > 0) & np.isfinite(loc["us_c1_before_sunset"])
    assert m.any()
    _, dec, _ = apparent_radec("sun", tt(np.array([eclipse_1999["jd_greatest"]])))
    arc = 2 * float(sunrise_hour_angle(float(np.atleast_1d(dec)[0])))
    s = loc["us_c1_after_sunrise"][m] + loc["us_c1_before_sunset"][m]
    assert np.all(np.abs(s - arc) < 0.5)
