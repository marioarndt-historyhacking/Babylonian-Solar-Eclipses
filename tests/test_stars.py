"""Sternörter: Katalog, Eigenbewegung, Präzession."""
import numpy as np
import pytest

from conftest import needs_ephemeris


@needs_ephemeris
def test_aldebaran_j2000_icrs():
    from bm45745.ephemeris import ephemeris, timescale
    from bm45745.stars import star
    t = timescale().tt_jd(2451545.0)
    ra, dec, _ = ephemeris()["earth"].at(t).observe(star("alpha_Tau")).radec()
    # SIMBAD (ICRS, J2000): 04 35 55.239 +16 30 33.49
    assert ra.hours * 15 == pytest.approx((4 + 35 / 60 + 55.239 / 3600) * 15, abs=1.0 / 3600)
    assert dec.degrees == pytest.approx(16 + 30 / 60 + 33.49 / 3600, abs=1.0 / 3600)


@needs_ephemeris
def test_proper_motion_over_3000_years():
    from bm45745.ephemeris import ephemeris, timescale
    from bm45745.stars import catalogue, star
    ts = timescale()
    e = ephemeris()["earth"]
    t1, t2 = ts.tt_jd(2451545.0 - 3000 * 365.25), ts.tt_jd(2451545.0)
    for name, hip in (("alpha_Tau", 21421), ("gamma_Vir", 61941)):
        p1 = e.at(t1).observe(star(name)).position.au
        p2 = e.at(t2).observe(star(name)).position.au
        ang = np.degrees(np.arccos(np.dot(p1, p2) / np.linalg.norm(p1) / np.linalg.norm(p2))) * 3600
        r = catalogue()[hip]
        mu = np.hypot(r["pmRA"], r["pmDE"]) / 1000.0
        # astrometrisch (ICRS) – Jahresparallaxe/Aberration < 0.1″ bzw. nicht enthalten
        assert ang == pytest.approx(mu * 3000, rel=0.01), name


@needs_ephemeris
def test_precession_in_longitude():
    from bm45745.ephemeris import apparent_ecliptic, tt
    from bm45745.stars import star
    lon, _, _ = apparent_ecliptic(star("beta_Tau"), tt(np.array([2451545.0 - 3000 * 365.25, 2451545.0])))
    # allgemeine Präzession ≈ 50.3″/a ⇒ ≈ 41.9° in 3000 Jahren
    assert lon[1] - lon[0] == pytest.approx(41.9, abs=0.3)
