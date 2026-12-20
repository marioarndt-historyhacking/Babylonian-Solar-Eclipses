"""Zeitskalen und Kalender.

Konventionen
------------
* Alle Ephemeridenrechnungen laufen in TT (Terrestrische Zeit). DE441 ist in
  TDB tabelliert; TDB − TT < 2 ms und wird von Skyfield berücksichtigt.
* ΔT = TT − UT1. UT1 ≈ mittlere Sonnenzeit Greenwich.
* Jahreszählung: **astronomisch mit Jahr 0** (Jahr 0 = 1 v. Chr.,
  Jahr −499 = 500 v. Chr.).
* Kalender: julianisch bis 1582-10-04, gregorianisch ab 1582-10-15
  (wie in den NASA-Katalogen). JD werden immer mitgeführt.
"""
from __future__ import annotations

import math

import numpy as np

GREGORIAN_START_JD = 2299160.5  # 1582-10-15 00:00


def jd_to_calendar(jd: float) -> tuple[int, int, int, float]:
    """JD → (Jahr astronomisch, Monat, Tag, Tagesbruchteil).

    Algorithmus nach Meeus, *Astronomical Algorithms*, Kap. 7; julianischer
    Kalender vor 1582-10-15, danach gregorianisch.
    """
    z = math.floor(jd + 0.5)
    f = jd + 0.5 - z
    if z < 2299161:
        a = z
    else:
        alpha = math.floor((z - 1867216.25) / 36524.25)
        a = z + 1 + alpha - math.floor(alpha / 4)
    b = a + 1524
    c = math.floor((b - 122.1) / 365.25)
    d = math.floor(365.25 * c)
    e = math.floor((b - d) / 30.6001)
    day = b - d - math.floor(30.6001 * e)
    month = e - 1 if e < 14 else e - 13
    year = c - 4716 if month > 2 else c - 4715
    return int(year), int(month), int(day), f


def calendar_to_jd(year: int, month: int, day: float) -> float:
    """(Jahr astronomisch, Monat, Tag) → JD (Kalenderwahl wie oben)."""
    y, m = year, month
    if m <= 2:
        y -= 1
        m += 12
    jd_julian = (math.floor(365.25 * (y + 4716)) + math.floor(30.6001 * (m + 1))
                 + day - 1524.5)
    if jd_julian >= GREGORIAN_START_JD:
        a = math.floor(y / 100)
        b = 2 - a + math.floor(a / 4)
        return jd_julian + b
    return jd_julian


def format_jd(jd: float, with_time: bool = True) -> str:
    """JD → ``'-0499-03-01 03:12'`` (astronomisches Jahr, Kalender s.o.)."""
    y, m, d, f = jd_to_calendar(jd)
    if not with_time:
        return f"{y:+05d}-{m:02d}-{d:02d}"
    minutes = int(round(f * 1440.0))
    if minutes == 1440:  # Rundung an Tagesgrenze
        return format_jd(math.floor(jd + 0.5) + 0.5 + 1e-9, True)
    return f"{y:+05d}-{m:02d}-{d:02d} {minutes // 60:02d}:{minutes % 60:02d}"


def astronomical_to_historical(year: int) -> str:
    """Astronomisches Jahr → historische Schreibweise (v. Chr./n. Chr.)."""
    if year <= 0:
        return f"{1 - year} v. Chr."
    return f"{year} n. Chr."


def decimal_year(jd):
    """JD → Dezimaljahr (julianische Jahre ab J2000), für ΔT-Modelle.

    Die Abweichung zum kalendarischen Dezimaljahr (< 0.04 a) ist für ΔT
    vernachlässigbar (dΔT/dy ≲ 17 s/a im Suchzeitraum → < 0.7 s).
    """
    return 2000.0 + (np.asarray(jd, dtype=float) - 2451545.0) / 365.25
