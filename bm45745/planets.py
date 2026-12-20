"""Planetenkriterien: Abstand zu Normalsternen, Stillstände, Sichtbarkeit.

Alle Größen hängen nur vom Datum (TT) ab, nicht von ΔT: ein Fehler von
einigen Stunden verschiebt Planeten um < 0.5° (Merkur) bzw. viel weniger.

Sichtbarkeitsmodell (vereinfachte Bogensicht, *arcus visionis*)
--------------------------------------------------------------
Ein Planet gilt an einem Tag als sichtbar, wenn er zu irgendeinem Zeitpunkt
über dem scheinbaren Horizont steht (geometrisch −0.57°), während die Sonne
mindestens ``AV`` Grad unter dem Horizont steht. An den heliakischen
Grenzdaten ist das genau die klassische Bogensicht (Planet im Horizont, Sonne
AV unter dem Horizont). Sonst befindet sich der Planet in seiner
Unsichtbarkeitsperiode (nahe der Konjunktion mit der Sonne).
Werte nach Ptolemaios (Phaseis/Almagest; zitiert in der Sekundärliteratur):
Saturn 11°, Jupiter 10°, Mars 11.5°, Venus 5°, Merkur 10°. Diese Werte
sind Näherungen; in der Sensitivitätsanalyse werden ±2° variiert.
"""
from __future__ import annotations

import numpy as np

from . import config
from .ephemeris import apparent_ecliptic, apparent_radec, tt
from .geometry import DEG, altitude_from_radec, wrap180
from .stars import star

ARCUS_VISIONIS = {"saturn": 11.0, "jupiter": 10.0, "mars": 11.5, "venus": 5.0, "mercury": 10.0}
PLANET_HORIZON_ALT = -0.57


def ecl(target, jd):
    """Scheinbare ekliptikale Länge/Breite des Datums (Grad).

    ``target``: Körpername ('sun', 'mercury', …) oder Skyfield-``Star``.
    """
    lon, lat, _ = apparent_ecliptic(target, tt(jd))
    return np.asarray(lon), np.asarray(lat)


def planet_star_offsets(planet: str, star_name: str, jd):
    """Δλ (Planet − Stern, −180…180) und Δβ in Grad sowie Winkelabstand."""
    pl, pb = ecl(planet, jd)
    sl, sb = ecl(star(star_name), jd)
    dl = wrap180(pl - sl)
    db = pb - sb
    cs = (np.sin(pb * DEG) * np.sin(sb * DEG)
          + np.cos(pb * DEG) * np.cos(sb * DEG) * np.cos((pl - sl) * DEG))
    sep = np.degrees(np.arccos(np.clip(cs, -1, 1)))
    return dl, db, sep


def elongation(planet: str, jd):
    """Elongation von der Sonne in Länge (Grad, + = östlich/Abendstern)."""
    pl, _ = ecl(planet, jd)
    sl, _ = ecl("sun", jd)
    return wrap180(pl - sl)


def visible_by_arcus_visionis(planet: str, jd, av: float | None = None,
                              lat_deg: float = config.BABYLON_LAT_DEG, n_steps: int = 288):
    """(sichtbar_morgens/östlich, sichtbar_abends/westlich) nach dem Bogensicht-Modell.

    Für das Datum werden RA/Dec von Planet und Sonne festgehalten und die
    lokale Sternzeit über einen ganzen Tag (5-min-Schritte) variiert. Der
    Planet gilt als sichtbar, wenn es einen Zeitpunkt gibt, zu dem er über dem
    scheinbaren Horizont steht (geometrisch > −0.57°) und die Sonne
    mindestens ``av`` Grad unter dem Horizont steht. „Morgens" bzw. „abends"
    bezeichnet einen negativen bzw. positiven Stundenwinkel des Planeten.
    """
    av = ARCUS_VISIONIS[planet] if av is None else av
    t = tt(jd)
    pra, pdec, _ = apparent_radec(planet, t)
    sra, sdec, _ = apparent_radec("sun", t)
    pra, pdec, sra, sdec = (np.atleast_1d(x)[:, None] for x in (pra, pdec, sra, sdec))
    lst = np.linspace(0.0, 360.0, n_steps, endpoint=False)[None, :]
    alt_p = altitude_from_radec(pra, pdec, lst, lat_deg)
    alt_s = altitude_from_radec(sra, sdec, lst, lat_deg)
    ok = (alt_p > PLANET_HORIZON_ALT) & (alt_s <= -av)
    ha = wrap180(lst - pra)
    morning = (ok & (ha < 0)).any(axis=1)
    evening = (ok & (ha >= 0)).any(axis=1)
    if np.ndim(jd) == 0:
        return bool(morning[0]), bool(evening[0])
    return morning, evening


def stations(planet: str, jd_center: float, half_window_d: float = 60.0, step_d: float = 0.5):
    """Stillstände (dλ/dt = 0) im Fenster. Rückgabe: Liste (jd, Typ).

    Typ 'S1' = Beginn der Rückläufigkeit, 'S2' = Ende der Rückläufigkeit.
    """
    jd = jd_center + np.arange(-half_window_d, half_window_d + step_d / 2, step_d)
    lon, _ = ecl(planet, jd)
    v = wrap180(np.diff(np.unwrap(lon * DEG) / DEG))
    out = []
    for i in range(len(v) - 1):
        if v[i] > 0 >= v[i + 1] or v[i] < 0 <= v[i + 1]:
            fr = v[i] / (v[i] - v[i + 1])
            jds = jd[i] + step_d * (0.5 + fr)
            out.append((float(jds), "S1" if v[i] > 0 else "S2"))
    return out
