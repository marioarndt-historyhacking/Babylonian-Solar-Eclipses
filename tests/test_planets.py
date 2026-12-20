"""Planetenkriterien: Stillstände und Sichtbarkeitsmodell."""
import numpy as np
import pytest

from bm45745.timeutil import calendar_to_jd
from conftest import needs_ephemeris


@needs_ephemeris
def test_stations_have_zero_rate():
    from bm45745.planets import ecl, stations
    jd0 = calendar_to_jd(1990, 1, 1)
    st = stations("venus", jd0, half_window_d=300)
    assert len(st) >= 2
    for jd, kind in st:
        lon, _ = ecl("venus", np.array([jd - 0.5, jd + 0.5]))
        assert abs((lon[1] - lon[0] + 180) % 360 - 180) < 0.02
        assert kind in ("S1", "S2")


@needs_ephemeris
def test_arcus_visionis_conjunction_vs_opposition():
    from bm45745.planets import elongation, visible_by_arcus_visionis
    jd = calendar_to_jd(1995, 1, 1) + np.arange(0, 800, 1.0)
    el = elongation("jupiter", jd)
    m, e = visible_by_arcus_visionis("jupiter", jd)
    vis = m | e
    assert not vis[np.abs(el) < 3].any()           # an der Konjunktion unsichtbar
    assert vis[np.abs(el) > 150].all()             # nahe Opposition sichtbar
