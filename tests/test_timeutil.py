"""Kalender und astronomische Jahreszählung."""
import numpy as np
import pytest

from bm45745.timeutil import (astronomical_to_historical, calendar_to_jd, decimal_year,
                              format_jd, jd_to_calendar)


def test_reference_epochs():
    assert calendar_to_jd(2000, 1, 1.5) == pytest.approx(2451545.0)
    assert calendar_to_jd(-4712, 1, 1.5) == pytest.approx(0.0)       # julianisch
    assert calendar_to_jd(1582, 10, 15) == pytest.approx(2299160.5)  # gregorianisch
    assert calendar_to_jd(1582, 10, 4) == pytest.approx(2299159.5)   # julianisch


def test_meeus_examples():
    # Meeus, Astronomical Algorithms, Beispiel 7.a/7.b
    assert calendar_to_jd(1957, 10, 4.81) == pytest.approx(2436116.31)
    assert calendar_to_jd(333, 1, 27.5) == pytest.approx(1842713.0)
    assert calendar_to_jd(-1000, 7, 12.5) == pytest.approx(1356001.0)


@pytest.mark.parametrize("jd", np.linspace(1355000.3, 2453000.7, 257))
def test_roundtrip(jd):
    y, m, d, f = jd_to_calendar(jd)
    assert calendar_to_jd(y, m, d + f) == pytest.approx(jd, abs=1e-6)


def test_year_zero_convention():
    assert astronomical_to_historical(0) == "1 v. Chr."
    assert astronomical_to_historical(-1) == "2 v. Chr."
    assert astronomical_to_historical(1) == "1 n. Chr."
    assert format_jd(calendar_to_jd(0, 3, 1), False) == "+0000-03-01"


def test_decimal_year():
    assert decimal_year(2451545.0) == pytest.approx(2000.0)
