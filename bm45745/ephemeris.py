"""Zugriff auf die JPL-Ephemeride DE441 über Skyfield.

Die Datei ``data/ephemeris/de441_excerpt_m1002_p2003.bsp`` ist ein
segmentgenauer Auszug der offiziellen ``de441.bsp`` (JPL, 2020-12-22,
Park et al. 2021, AJ 161:105). DE441 besteht aus zwei Teilen (bis bzw. ab
1969); beide Segmente sind im Auszug enthalten. Skyfield wählt pro Zeitpunkt
das passende Segment (geprüft in ``tests/test_ephemeris.py`` gegen die
offiziellen JPL-Testpunkte ``testpo.441``).

Alle Positionen sind *scheinbar* (Lichtlaufzeit, Aberration, Lichtablenkung)
und geozentrisch, bezogen auf den wahren Äquator und das wahre Äquinoktium
des Datums (Präzession IAU 2006 / Nutation IAU 2000A in Skyfield).
"""
from __future__ import annotations

from functools import lru_cache

import numpy as np

from . import config

BODY_KEYS = {
    "sun": "sun",
    "moon": "moon",
    "mercury": "mercury barycenter",
    "venus": "venus barycenter",
    "mars": "mars barycenter",
    "jupiter": "jupiter barycenter",
    "saturn": "saturn barycenter",
}


@lru_cache(maxsize=1)
def timescale():
    """Skyfield-Zeitskala mit eingebauten Daten; julianischer Kalender vor 1582."""
    from skyfield.api import GREGORIAN_START, load
    ts = load.timescale(builtin=True)
    ts.julian_calendar_cutoff = GREGORIAN_START
    return ts


@lru_cache(maxsize=1)
def ephemeris(path: str | None = None):
    from skyfield.api import load_file
    p = str(path or config.EPHEMERIS_FILE)
    if not config.EPHEMERIS_FILE.exists() and path is None:
        raise FileNotFoundError(
            f"Ephemeride fehlt: {p}. Bitte 'python scripts/download_data.py' ausführen.")
    return load_file(p)


def tt(jd_tt):
    """Skyfield-Time aus JD(TT) (Skalar oder Array)."""
    return timescale().tt_jd(np.asarray(jd_tt, dtype=float))


def apparent_tod(body: str, t):
    """Scheinbarer geozentrischer Ortsvektor (km) im wahren Äquatorsystem des Datums.

    Rückgabe: Array der Form (3, N).
    """
    from skyfield.framelib import true_equator_and_equinox_of_date as tod
    eph = ephemeris()
    earth = eph["earth"]
    pos = earth.at(t).observe(eph[BODY_KEYS[body]]).apparent()
    return pos.frame_xyz(tod).km


def apparent_ecliptic(body_or_star, t):
    """Scheinbare ekliptikale Länge/Breite des Datums (Grad) und Distanz (AU).

    ``body_or_star`` ist ein Körpername aus :data:`BODY_KEYS` oder ein
    Skyfield-``Star``.
    """
    from skyfield.framelib import ecliptic_frame
    eph = ephemeris()
    earth = eph["earth"]
    target = eph[BODY_KEYS[body_or_star]] if isinstance(body_or_star, str) else body_or_star
    pos = earth.at(t).observe(target).apparent()
    lat, lon, dist = pos.frame_latlon(ecliptic_frame)
    return lon.degrees, lat.degrees, dist.au


def apparent_radec(body_or_star, t):
    """Scheinbare Rektaszension/Deklination des Datums (Grad)."""
    eph = ephemeris()
    target = eph[BODY_KEYS[body_or_star]] if isinstance(body_or_star, str) else body_or_star
    pos = eph["earth"].at(t).observe(target).apparent()
    ra, dec, dist = pos.radec(epoch="date")
    return ra.degrees, dec.degrees, dist.au


def gast0_deg(t):
    """Greenwich wahre Sternzeit (Grad) für ΔT = 0, d. h. UT1 := TT.

    Skyfield berechnet GAST mit seinem eigenen ΔT_sky. Da die Erdrotation
    linear in UT1 ist, gilt GAST(ΔT) = GAST(ΔT_sky) − ω·(ΔT − ΔT_sky).
    Hier wird auf ΔT = 0 umgerechnet; jedes andere ΔT ist dann eine reine
    Längenverschiebung (siehe :func:`bm45745.geometry.lambda_eff`).
    """
    return (np.asarray(t.gast) * 15.0 + config.EARTH_ROT_DEG_PER_S * np.asarray(t.delta_t)) % 360.0


def metadata() -> dict:
    """Beschreibung der verwendeten Ephemeride für Berichte."""
    from jplephem.spk import SPK
    import hashlib
    info = {"file": str(config.EPHEMERIS_FILE.relative_to(config.ROOT))}
    with open(config.EPHEMERIS_FILE, "rb") as f:
        h = hashlib.sha256()
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    info["sha256"] = h.hexdigest()
    spk = SPK.open(str(config.EPHEMERIS_FILE))
    segs = []
    for s in spk.segments:
        segs.append(f"{s.center}->{s.target} JD {s.start_jd:.1f}-{s.end_jd:.1f}")
    spk.close()
    info["segments"] = segs
    return info
