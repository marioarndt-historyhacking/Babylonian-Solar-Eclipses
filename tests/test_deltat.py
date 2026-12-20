"""ΔT-Modelle gegen Literaturwerte."""
import numpy as np
import pytest

from bm45745 import deltat as D


def test_ms2004_parabola():
    assert D.ms2004_parabola(1820) == pytest.approx(-20)
    assert D.ms2004_parabola(1720) == pytest.approx(12)


def test_smh2016_parabola():
    assert D.smh2016_parabola(1825) == pytest.approx(-320)


def test_em2006_branches():
    assert D.em2006(0.0) == pytest.approx(10583.6)
    assert D.em2006(1000.0) == pytest.approx(1574.2)
    assert D.em2006(2000.0) == pytest.approx(63.86)
    # nahezu stetig an den Übergängen (NASA: Fehler < einige s)
    for y in (-500, 500, 1600, 1700, 1800, 1860, 1900, 1920, 1941, 1961, 1986, 2005):
        assert abs(D.em2006(y - 1e-6) - D.em2006(y + 1e-6)) < 5.0


def test_em2006_reproduces_ms2004_table():
    for y, dt, s in D.MS2004_TABLE:
        if -500 < y < 1600:
            assert abs(D.em2006(y) - dt) < 10, y


def test_sigma():
    assert D.sigma_tidal(-500) == pytest.approx(430)
    assert D.sigma_tidal(-1000) == pytest.approx(0.8 * ((-1000 - 1820) / 100) ** 2)
    assert D.sigma_tidal(1000) == pytest.approx(55)


def test_smhz2021_plausible():
    assert D.smhz2021(2000.0) == pytest.approx(63.8, abs=1.0)
    for y, dt, s in D.MS2004_TABLE:
        if y <= 1600:
            # SMHZ 2021 und MS 2004 sind unabhängige Bearbeitungen; sie weichen
            # im Mittelalter um bis zu ~190 s voneinander ab (1300: 681 vs. 490 s).
            # Das ist ein realer Modellunterschied, hier nur Plausibilitätsgrenze:
            assert abs(D.smhz2021(y) - dt) < 260, y


def test_low_drift_parameters():
    p = D.low_drift_parameters()
    assert 0 < p["dt_1700"] < 20
    assert p["dt_min_1700_2000"] < 0 < p["dt_max_1700_2000"] < 70
    assert 0.1 < p["rate_mean"] < 0.3
    assert 0.5 < p["rate_max"] < 2.0
    lo, hi = D.MODELS["LowDrift_const"].interval(-500)
    assert lo == pytest.approx(p["dt_min_1700_2000"]) and hi == pytest.approx(p["dt_max_1700_2000"])


def test_model_intervals_are_ordered():
    for m in D.MODELS.values():
        lo, hi = m.interval(-300.0, 2.0)
        assert float(lo) <= float(m.value(-300.0)) <= float(hi)
