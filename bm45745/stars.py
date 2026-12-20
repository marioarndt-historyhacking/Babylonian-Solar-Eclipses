"""Normalsterne mit Eigenbewegung und Präzession für beliebige Epochen.

Quelle: Hipparcos New Reduction (van Leeuwen 2007, CDS I/311), Positionen
ICRS zur Epoche J1991.25, Eigenbewegungen μα* (= μα·cos δ) und μδ, Parallaxe.
Radialgeschwindigkeiten sind in I/311 nicht enthalten und werden zu 0
gesetzt; der Effekt (Perspektivbeschleunigung) liegt für die verwendeten
Sterne über 3000 Jahre unter ~1″ bis wenige ″ und ist hier irrelevant.

Die Propagation (lineare Raumbewegung) und die Transformation in das
Ekliptiksystem des Datums (Präzession IAU 2006, Nutation IAU 2000A,
Aberration) erfolgen mit Skyfield. Planet und Stern werden stets im selben
System des Datums verglichen, so dass Modellfehler der Präzession für die
Abstände praktisch herausfallen.
"""
from __future__ import annotations

import csv
from functools import lru_cache

from . import config

#: Kurzname → (HIP, Bezeichnung). Die Zuordnung der babylonischen
#: Normalstern-Namen zu diesen Sternen folgt den Übersetzungen (Sachs & Hunger);
#: die akkadischen Namen selbst werden hier bewusst nicht wiedergegeben, da
#: sie im Projekt nicht an der Edition geprüft werden konnten.
STARS = {
    "alpha_Tau": (21421, "α Tau (Aldebaran)"),
    "beta_Tau": (25428, "β Tau (Elnath)"),
    "delta_Sco": (78401, "δ Sco (Dschubba)"),
    "alpha_Lib": (72622, "α² Lib (Zubenelgenubi)"),
    "beta_Lib": (74785, "β Lib (Zubeneschamali)"),
    "gamma_Vir": (61941, "γ Vir (Porrima)"),
}


@lru_cache(maxsize=1)
def catalogue() -> dict[int, dict]:
    rows = {}
    with open(config.STAR_FILE) as f:
        lines = [ln for ln in f if ln.strip() and not ln.startswith("#")]
    header = lines[0].rstrip("\n").split("\t")
    for ln in lines[3:]:  # Kopf, Einheiten, Trennlinie
        parts = [p.strip() for p in ln.rstrip("\n").split("\t")]
        if len(parts) != len(header) or not parts[0].isdigit():
            continue
        rec = dict(zip(header, parts))
        rows[int(rec["HIP"])] = {k: float(v) for k, v in rec.items() if v not in ("",)}
    return rows


@lru_cache(maxsize=None)
def star(name: str):
    """Skyfield-``Star`` für einen Kurznamen aus :data:`STARS`."""
    from skyfield.api import Star
    from .ephemeris import timescale
    hip = STARS[name][0]
    r = catalogue()[hip]
    return Star(ra_hours=r["RArad"] / 15.0, dec_degrees=r["DErad"],
                ra_mas_per_year=r["pmRA"], dec_mas_per_year=r["pmDE"],
                parallax_mas=r["Plx"], radial_km_per_s=0.0,
                epoch=timescale().J(1991.25), names=(name,))


def write_star_table(path, jd_list) -> None:
    """Schreibt scheinbare ekliptikale Sternörter für die gegebenen Epochen."""
    from .ephemeris import apparent_ecliptic, apparent_radec, tt
    from .timeutil import format_jd
    import numpy as np
    jd = np.asarray(jd_list, dtype=float)
    t = tt(jd)
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["jd_tt", "date", "star", "hip", "ecl_lon_of_date_deg", "ecl_lat_of_date_deg",
                    "ra_of_date_deg", "dec_of_date_deg"])
        for name, (hip, label) in STARS.items():
            lon, lat, _ = apparent_ecliptic(star(name), t)
            ra, dec, _ = apparent_radec(star(name), t)
            for k in range(len(jd)):
                w.writerow([f"{jd[k]:.5f}", format_jd(jd[k], False), name, hip,
                            f"{np.atleast_1d(lon)[k]:.4f}", f"{np.atleast_1d(lat)[k]:.4f}",
                            f"{np.atleast_1d(ra)[k]:.4f}", f"{np.atleast_1d(dec)[k]:.4f}"])
