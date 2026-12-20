"""Beobachtergeometrie und die Abbildung ΔT ↔ effektive Länge.

Kernidee
--------
Sonne, Mond und Planeten werden in TT gerechnet und hängen *nicht* von ΔT
ab. ΔT bestimmt nur, wie weit sich die Erde zum Zeitpunkt TT gedreht hat:

    LST = GAST(UT1 = TT) + λ − ω·ΔT ,   ω = 360°·1.0027378…/86400 s

Ein Beobachter in Babylon bei ΔT ist also geometrisch identisch mit einem
Beobachter bei ΔT = 0 an der *effektiven Länge*

    λ_eff = λ_Babylon − ω·ΔT .

Damit lassen sich für jede Finsternis alle ΔT-Werte gleichzeitig prüfen,
indem man λ_eff über den ganzen Breitenkreis von Babylon variiert
(„modellfreie" Auswertung). Die Vernachlässigung des ΔT-Einflusses auf
Präzession/Nutation (Argument TT statt UT) ist < 0.01″.
"""
from __future__ import annotations

import numpy as np

from . import config

DEG = np.pi / 180.0


def observer_constants(lat_deg: float = config.BABYLON_LAT_DEG,
                       height_m: float = config.BABYLON_HEIGHT_M) -> tuple[float, float]:
    """(ρ·cosφ', ρ·sinφ') in km für eine geodätische Breite (WGS84)."""
    phi = lat_deg * DEG
    a, e2 = config.EARTH_A_KM, config.EARTH_E2
    n = a / np.sqrt(1.0 - e2 * np.sin(phi) ** 2)
    h = height_m / 1000.0
    return (n + h) * np.cos(phi), (n * (1.0 - e2) + h) * np.sin(phi)


def observer_tod(lst_deg, lat_deg: float = config.BABYLON_LAT_DEG,
                 height_m: float = config.BABYLON_HEIGHT_M):
    """Beobachtervektor (km) im wahren Äquatorsystem; Komponenten x, y, z."""
    rc, rs = observer_constants(lat_deg, height_m)
    lst = np.asarray(lst_deg) * DEG
    return rc * np.cos(lst), rc * np.sin(lst), np.full(np.shape(lst), rs)


def up_tod(lst_deg, lat_deg: float = config.BABYLON_LAT_DEG):
    """Lokale Zenitrichtung (geodätische Normale) im wahren Äquatorsystem."""
    phi = lat_deg * DEG
    lst = np.asarray(lst_deg) * DEG
    return np.cos(phi) * np.cos(lst), np.cos(phi) * np.sin(lst), np.full(np.shape(lst), np.sin(phi))


def lambda_eff(dt_s, lon_deg: float = config.BABYLON_LON_DEG):
    """Effektive Länge (Grad, 0…360) für ein gegebenes ΔT (s)."""
    return (lon_deg - config.EARTH_ROT_DEG_PER_S * np.asarray(dt_s, dtype=float)) % 360.0


def dt_from_lambda(lam_deg, branch_start_s: float = -20000.0,
                   lon_deg: float = config.BABYLON_LON_DEG):
    """ΔT (s) zu einer effektiven Länge, im Zweig [branch_start, branch_start + P).

    P = 86164.09 s (ein Sterntag): ΔT und ΔT + P ergeben dieselbe
    Erdorientierung. Der voreingestellte Zweig −20000 … +66164 s enthält alle
    physikalisch diskutierten ΔT-Werte für −1000 … +2000.
    """
    dt = (lon_deg - np.asarray(lam_deg, dtype=float)) / config.EARTH_ROT_DEG_PER_S
    p = config.SIDEREAL_PERIOD_S
    return (dt - branch_start_s) % p + branch_start_s


def wrap180(x):
    return (np.asarray(x) + 180.0) % 360.0 - 180.0


def radec_from_vec(x, y, z):
    """Rektaszension (0…360) und Deklination (Grad) eines Vektors."""
    ra = np.degrees(np.arctan2(y, x)) % 360.0
    dec = np.degrees(np.arctan2(z, np.hypot(x, y)))
    return ra, dec


def sunrise_hour_angle(dec_deg, lat_deg: float = config.BABYLON_LAT_DEG,
                       h0_deg: float = config.SUNRISE_ALT_DEG):
    """Stundenwinkel H0 (Grad) des Auf-/Untergangs; NaN bei Zirkumpolarität."""
    phi, dec, h0 = lat_deg * DEG, np.asarray(dec_deg) * DEG, h0_deg * DEG
    c = (np.sin(h0) - np.sin(phi) * np.sin(dec)) / (np.cos(phi) * np.cos(dec))
    return np.where(np.abs(c) <= 1.0, np.degrees(np.arccos(np.clip(c, -1, 1))), np.nan)


def altitude_from_radec(ra_deg, dec_deg, lst_deg, lat_deg: float = config.BABYLON_LAT_DEG):
    """Geometrische Höhe (Grad) aus RA/Dec und lokaler Sternzeit (ohne Parallaxe)."""
    phi = lat_deg * DEG
    h = (np.asarray(lst_deg) - np.asarray(ra_deg)) * DEG
    dec = np.asarray(dec_deg) * DEG
    s = np.sin(phi) * np.sin(dec) + np.cos(phi) * np.cos(dec) * np.cos(h)
    return np.degrees(np.arcsin(np.clip(s, -1, 1)))


def runs_to_intervals(x, mask, step):
    """Zusammenhängende True-Bereiche einer (sortierten) Achse → [(a, b), …].

    Die Ränder werden um eine halbe Schrittweite erweitert (Auflösung ±step/2).
    """
    x = np.asarray(x)
    m = np.asarray(mask, dtype=bool)
    out = []
    if not m.any():
        return out
    idx = np.flatnonzero(np.diff(np.concatenate([[0], m.astype(int), [0]])))
    for a, b in zip(idx[0::2], idx[1::2]):
        out.append((float(x[a] - step / 2), float(x[b - 1] + step / 2)))
    return out
