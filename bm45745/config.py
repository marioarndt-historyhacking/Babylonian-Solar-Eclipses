"""Zentrale Konstanten und Pfade.

Alle physikalischen Konstanten sind hier mit Quelle dokumentiert, damit die
Rechnung nachvollziehbar und leicht variierbar ist.
"""
from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RESULTS = ROOT / "results"
EPHEMERIS_FILE = DATA / "ephemeris" / "de441_excerpt_m1002_p2003.bsp"
STAR_FILE = DATA / "catalogs" / "hip2_selected.tsv"
OBSERVATION_FILE = DATA / "observations_bm45745_bm34034.csv"

# ---------------------------------------------------------------------------
# Beobachtungsort Babylon
# Stephenson (1997, Historical Eclipses and Earth's Rotation) verwendet
# 32.55° N, 44.42° E. Die Ruinenstätte erstreckt sich über einige km; der
# Einfluss von ±0.05° wird in den Tests/Sensitivitäten geprüft.
# ---------------------------------------------------------------------------
BABYLON_LAT_DEG = 32.55
BABYLON_LON_DEG = 44.42
BABYLON_HEIGHT_M = 35.0

# ---------------------------------------------------------------------------
# Erde (WGS84) – Polbewegung wird für historische Epochen vernachlässigt.
# ---------------------------------------------------------------------------
EARTH_A_KM = 6378.137
EARTH_F = 1.0 / 298.257223563
EARTH_E2 = EARTH_F * (2.0 - EARTH_F)

# Erdrotation: ERA-Rate in Umdrehungen pro UT1-Tag (IERS Conventions 2010)
ERA_RATE = 1.00273781191135448
#: Drehwinkel der Erde pro Sekunde UT1, in Grad
EARTH_ROT_DEG_PER_S = 360.0 * ERA_RATE / 86400.0
#: Periode, nach der sich ein ΔT-Versatz auf dieselbe Erdorientierung abbildet
SIDEREAL_PERIOD_S = 360.0 / EARTH_ROT_DEG_PER_S  # ≈ 86164.09 s

# ---------------------------------------------------------------------------
# Sonne und Mond (Konventionen der Finsternisrechnung)
# ---------------------------------------------------------------------------
AU_KM = 149597870.700
#: Sonnenhalbmesser bei 1 AE (Auwers 959.63"), Standard der Finsterniskanons
SUN_SEMIDIAMETER_1AU_ARCSEC = 959.63
#: Mondradius in Erdäquatorradien für Teilphasen (IAU 1982, k = 0.2725076)
K_MOON_PENUMBRAL = 0.2725076
#: Mondradius für Totalität (berücksichtigt Mondtäler, k = 0.272281)
K_MOON_UMBRAL = 0.272281
#: Vergrößerung des Erdschattens nach Danjon (1/85 des Erdradius)
DANJON_ENLARGEMENT = 1.0 + 1.0 / 85.0
#: Mittlerer Erdradius relativ zum Äquatorradius für die Schattenrechnung
EARTH_SHADOW_RADIUS_FACTOR = 0.998340

# Horizontkonvention: Sonnenaufgang = Zentrum bei -0.833° (Refraktion 34'
# + Halbmesser 16'), Standard des Astronomical Almanac.
SUNRISE_ALT_DEG = -0.833

# ---------------------------------------------------------------------------
# Suchbereich (astronomische Jahreszählung mit Jahr 0)
# ---------------------------------------------------------------------------
YEAR_START = -1000   # = 1001 v. Chr.
YEAR_END = 2000      # = 2000 n. Chr.
