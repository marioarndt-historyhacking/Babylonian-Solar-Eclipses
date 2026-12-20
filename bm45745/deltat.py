"""ΔT-Modelle (ΔT = TT − UT1) und ihre Unsicherheiten.

Kein Modell wird an die Tafel angepasst. Alle Modelle werden unabhängig von
der Fragestellung aus der Literatur übernommen und *gleichberechtigt*
ausgewertet. Zusätzlich wird ΔT als freier Parameter abgetastet
(„modellfreie" Auswertung, siehe :mod:`bm45745.solar`).

Modelle
-------
``SMHZ2021``
    Kubische Splines von Morrison, Stephenson, Hohenkerk & Zawilski (2021,
    Addendum zu Stephenson et al. 2016, Proc. R. Soc. A 472: 20160404),
    gültig −720 … +2015, außerhalb Anschluss an die Langzeitparabel von
    SMH 2016 – so wie in *Skyfield* implementiert (``Timescale.delta_t``).
``SMH2016_parabola``
    Langzeitparabel ΔT = −320 + 32.5·u², u = (y − 1825)/100
    (Stephenson, Morrison & Hohenkerk 2016).
``MS2004_parabola``
    Langzeitparabel ΔT = −20 + 32·u², u = (y − 1820)/100
    (Morrison & Stephenson 2004).
``EM2006``
    Polynome von Espenak & Meeus (2006, *Five Millennium Canon*), wörtlich
    nach https://eclipse.gsfc.nasa.gov/SEcat5/deltatpoly.html (Kopie in
    ``data/validation/nasa_deltatpoly.html``). Optional mit der dort
    angegebenen ṅ-Korrektur c = −0.000012932·(y − 1955)².
``LowDrift_const``
    Variante „ΔT ändert sich praktisch nicht": ΔT liegt zu allen Epochen im
    Bereich der Werte 1700–2000 (Min/Max des SMHZ-Splines in diesem
    Zeitraum).
``LowDrift_mean`` / ``LowDrift_max``
    Variante „ΔT ändert sich nur so langsam wie seit 1700": ausgehend von
    ΔT(1700) wird eine Änderungsrate |dΔT/dt| ≤ r zugelassen, r = mittlere
    bzw. maximale Rate 1700–2000 aus dem SMHZ-Spline. Das ergibt ein Band
    ΔT(1700) ± r·|y − 1700|.

Unsicherheiten
--------------
Für die gezeitenbasierten Modelle wird die Standardabweichung aus
Morrison & Stephenson (2004), Tabelle 1 (Kopie in
``data/validation/nasa_deltat.html``) linear interpoliert; vor −500 wird die
dazu passende Faustregel σ ≈ 0.8·u² s (u wie MS2004) verwendet
(bei −500 ergibt 0.8·u² = 431 s, Tabelle: 430 s). Das ist eine dokumentierte
*Annahme*: SMH2016 geben eigene, etwas andere Fehlerbänder an, die hier nicht
aus der Originalpublikation übernommen werden konnten.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from typing import Callable

import numpy as np

# Morrison & Stephenson (2004), Tabelle 1: Jahr, ΔT, σ (s)
MS2004_TABLE = np.array([
    (-500, 17190, 430), (-400, 15530, 390), (-300, 14080, 360),
    (-200, 12790, 330), (-100, 11640, 290), (0, 10580, 260),
    (100, 9600, 240), (200, 8640, 210), (300, 7680, 180), (400, 6700, 160),
    (500, 5710, 140), (600, 4740, 120), (700, 3810, 100), (800, 2960, 80),
    (900, 2200, 70), (1000, 1570, 55), (1100, 1090, 40), (1200, 740, 30),
    (1300, 490, 20), (1400, 320, 20), (1500, 200, 20), (1600, 120, 20),
    (1700, 9, 5), (1750, 13, 2), (1800, 14, 1), (1850, 7, 1), (1900, -3, 1),
    (1950, 29, 1),
], dtype=float)


def sigma_tidal(year):
    """1σ-Unsicherheit (s) der gezeitenbasierten Modelle (s. Modulkommentar)."""
    y = np.asarray(year, dtype=float)
    sig = np.interp(y, MS2004_TABLE[:, 0], MS2004_TABLE[:, 2])
    u = (y - 1820.0) / 100.0
    sig = np.where(y < -500, 0.8 * u * u, sig)
    sig = np.where(y > 1950, 1.0, sig)
    return sig


def ms2004_parabola(year):
    u = (np.asarray(year, dtype=float) - 1820.0) / 100.0
    return -20.0 + 32.0 * u * u


def smh2016_parabola(year):
    u = (np.asarray(year, dtype=float) - 1825.0) / 100.0
    return -320.0 + 32.5 * u * u


def _em2006_scalar(y: float, ndot_correction: bool) -> float:
    if y < -500:
        u = (y - 1820) / 100
        dt = -20 + 32 * u * u
    elif y < 500:
        u = y / 100
        dt = (10583.6 - 1014.41 * u + 33.78311 * u**2 - 5.952053 * u**3
              - 0.1798452 * u**4 + 0.022174192 * u**5 + 0.0090316521 * u**6)
    elif y < 1600:
        u = (y - 1000) / 100
        dt = (1574.2 - 556.01 * u + 71.23472 * u**2 + 0.319781 * u**3
              - 0.8503463 * u**4 - 0.005050998 * u**5 + 0.0083572073 * u**6)
    elif y < 1700:
        t = y - 1600
        dt = 120 - 0.9808 * t - 0.01532 * t**2 + t**3 / 7129
    elif y < 1800:
        t = y - 1700
        dt = 8.83 + 0.1603 * t - 0.0059285 * t**2 + 0.00013336 * t**3 - t**4 / 1174000
    elif y < 1860:
        t = y - 1800
        dt = (13.72 - 0.332447 * t + 0.0068612 * t**2 + 0.0041116 * t**3
              - 0.00037436 * t**4 + 0.0000121272 * t**5 - 0.0000001699 * t**6
              + 0.000000000875 * t**7)
    elif y < 1900:
        t = y - 1860
        dt = (7.62 + 0.5737 * t - 0.251754 * t**2 + 0.01680668 * t**3
              - 0.0004473624 * t**4 + t**5 / 233174)
    elif y < 1920:
        t = y - 1900
        dt = -2.79 + 1.494119 * t - 0.0598939 * t**2 + 0.0061966 * t**3 - 0.000197 * t**4
    elif y < 1941:
        t = y - 1920
        dt = 21.20 + 0.84493 * t - 0.076100 * t**2 + 0.0020936 * t**3
    elif y < 1961:
        t = y - 1950
        dt = 29.07 + 0.407 * t - t**2 / 233 + t**3 / 2547
    elif y < 1986:
        t = y - 1975
        dt = 45.45 + 1.067 * t - t**2 / 260 - t**3 / 718
    elif y < 2005:
        t = y - 2000
        dt = (63.86 + 0.3345 * t - 0.060374 * t**2 + 0.0017275 * t**3
              + 0.000651814 * t**4 + 0.00002373599 * t**5)
    elif y < 2050:
        t = y - 2000
        dt = 62.92 + 0.32217 * t + 0.005589 * t**2
    elif y < 2150:
        dt = -20 + 32 * ((y - 1820) / 100) ** 2 - 0.5628 * (2150 - y)
    else:
        u = (y - 1820) / 100
        dt = -20 + 32 * u * u
    if ndot_correction and not (1955 <= y <= 2005):
        dt += -0.000012932 * (y - 1955) ** 2
    return dt


def em2006(year, ndot_correction: bool = False):
    """Espenak & Meeus (2006); ``ndot_correction`` siehe Modulkommentar."""
    y = np.atleast_1d(np.asarray(year, dtype=float))
    out = np.array([_em2006_scalar(v, ndot_correction) for v in y])
    return out if np.ndim(year) else float(out[0])


@lru_cache(maxsize=1)
def _skyfield_timescale():
    from skyfield.api import load
    return load.timescale(builtin=True)


def smhz2021(year):
    """SMHZ-2021-Spline wie in Skyfield (Eingabe: Dezimaljahr)."""
    ts = _skyfield_timescale()
    y = np.asarray(year, dtype=float)
    jd = 2451545.0 + (y - 2000.0) * 365.25
    return np.asarray(ts.tt_jd(jd).delta_t, dtype=float)


@lru_cache(maxsize=1)
def low_drift_parameters() -> dict:
    """Parameter der Low-Drift-Varianten aus dem SMHZ-Spline 1700–2000."""
    yrs = np.arange(1700.0, 2000.01, 0.25)
    dt = smhz2021(yrs)
    rate = np.gradient(dt, yrs)
    return {
        "dt_1700": float(dt[0]),
        "dt_min_1700_2000": float(dt.min()),
        "dt_max_1700_2000": float(dt.max()),
        "rate_mean": float(abs(dt[-1] - dt[0]) / (yrs[-1] - yrs[0])),
        "rate_max": float(np.max(np.abs(rate))),
    }


@dataclass(frozen=True)
class DeltaTModel:
    """Ein ΔT-Modell: Zentralwert und zulässiges Intervall je Epoche.

    ``interval(year, k)`` liefert (lo, hi) in Sekunden. Für die
    gezeitenbasierten Modelle ist das ΔT ± k·σ, für die Low-Drift-Varianten
    das definierte Band (unabhängig von k).
    """
    name: str
    description: str
    central: Callable
    kind: str  # "tidal" | "band"
    band: Callable | None = None

    def value(self, year):
        return self.central(year)

    def interval(self, year, k: float = 2.0):
        if self.kind == "band":
            return self.band(year)
        c = np.asarray(self.central(year), dtype=float)
        s = sigma_tidal(year)
        return c - k * s, c + k * s


def _band_const(year):
    p = low_drift_parameters()
    y = np.asarray(year, dtype=float)
    return (np.full_like(y, p["dt_min_1700_2000"]), np.full_like(y, p["dt_max_1700_2000"]))


def _band_rate(key):
    def band(year):
        p = low_drift_parameters()
        y = np.asarray(year, dtype=float)
        half = p[key] * np.abs(y - 1700.0)
        return p["dt_1700"] - half, p["dt_1700"] + half
    return band


def _center_from_band(band):
    def central(year):
        lo, hi = band(year)
        return 0.5 * (np.asarray(lo) + np.asarray(hi))
    return central


MODELS: dict[str, DeltaTModel] = {
    "SMHZ2021": DeltaTModel("SMHZ2021", "Morrison/Stephenson/Hohenkerk/Zawilski 2021 Spline (Skyfield)",
                            smhz2021, "tidal"),
    "SMH2016_parabola": DeltaTModel("SMH2016_parabola", "Stephenson/Morrison/Hohenkerk 2016 Langzeitparabel",
                                    smh2016_parabola, "tidal"),
    "MS2004_parabola": DeltaTModel("MS2004_parabola", "Morrison & Stephenson 2004 Langzeitparabel",
                                   ms2004_parabola, "tidal"),
    "EM2006": DeltaTModel("EM2006", "Espenak & Meeus 2006 Polynome (NASA 5MCSE)", em2006, "tidal"),
    "EM2006_ndot": DeltaTModel("EM2006_ndot", "Espenak & Meeus 2006 mit ṅ-Korrektur (−25.858\"/cy²)",
                               lambda y: em2006(y, True), "tidal"),
    "LowDrift_const": DeltaTModel("LowDrift_const", "ΔT konstant im Bereich 1700–2000",
                                  _center_from_band(_band_const), "band", _band_const),
    "LowDrift_mean": DeltaTModel("LowDrift_mean", "ΔT(1700) ± mittlere Rate 1700–2000 · |y−1700|",
                                 _center_from_band(_band_rate("rate_mean")), "band", _band_rate("rate_mean")),
    "LowDrift_max": DeltaTModel("LowDrift_max", "ΔT(1700) ± maximale Rate 1700–2000 · |y−1700|",
                                _center_from_band(_band_rate("rate_max")), "band", _band_rate("rate_max")),
}

TIDAL_MODELS = [m for m in MODELS.values() if m.kind == "tidal"]
LOW_DRIFT_MODELS = [m for m in MODELS.values() if m.kind == "band"]
