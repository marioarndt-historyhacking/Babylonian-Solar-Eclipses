"""ΔT ↔ effektive Länge und Beobachtergeometrie."""
import numpy as np
import pytest

from bm45745 import config
from bm45745.geometry import (dt_from_lambda, lambda_eff, observer_constants, runs_to_intervals,
                              sunrise_hour_angle)


@pytest.mark.parametrize("dt", [-15000.0, 0.0, 64.0, 5000.0, 12000.0, 30000.0])
def test_roundtrip(dt):
    assert dt_from_lambda(lambda_eff(dt)) == pytest.approx(dt, abs=1e-6)


def test_one_hour_is_15_degrees():
    assert (config.BABYLON_LON_DEG - lambda_eff(3600.0)) % 360 == pytest.approx(15.041, abs=1e-3)


def test_sidereal_period():
    # Periode der Erdrotationswinkel-Rate (Sterntag bzgl. CIO, 86164.0989 s)
    assert config.SIDEREAL_PERIOD_S == pytest.approx(86164.0989, abs=1e-3)
    assert lambda_eff(1000.0) == pytest.approx(lambda_eff(1000.0 + config.SIDEREAL_PERIOD_S))


def test_observer_constants_equator_pole():
    rc, rs = observer_constants(0.0, 0.0)
    assert rc == pytest.approx(config.EARTH_A_KM) and rs == pytest.approx(0.0, abs=1e-9)
    rc, rs = observer_constants(90.0, 0.0)
    assert rc == pytest.approx(0.0, abs=1e-9)
    assert rs == pytest.approx(config.EARTH_A_KM * (1 - config.EARTH_F))


def test_sunrise_equinox():
    # Tagundnachtgleiche: H0 ≈ 90° + Korrektur für −0.833°
    assert sunrise_hour_angle(0.0, 32.55) == pytest.approx(90.0 + 0.833 / np.cos(np.radians(32.55)), abs=0.01)


def test_runs_to_intervals():
    x = np.arange(10.0)
    m = np.array([0, 1, 1, 0, 0, 1, 0, 0, 0, 1], bool)
    assert runs_to_intervals(x, m, 1.0) == [(0.5, 2.5), (4.5, 5.5), (8.5, 9.5)]
