"""Hilfsfunktionen zur Validierung gegen unabhängige Referenzen.

* JPL ``testpo.441``: offizielle Testpunkte der DE441-Integration.
* NASA/GSFC-Kataloge (Espenak) der Sonnen- und Mondfinsternisse 1901–2100
  (moderne Epoche, keinerlei historische Information).
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np

from . import config
from .timeutil import calendar_to_jd

MONTHS = {m: i + 1 for i, m in enumerate(
    ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"])}
VALIDATION = config.DATA / "validation"


def _catalog_lines(path: Path):
    txt = re.sub(r"<[^>]*>", "", Path(path).read_text(errors="replace"))
    for ln in txt.splitlines():
        if re.match(r"^\s*\d{5}\s+-?\d{1,4}\s+[A-Z][a-z]{2}\s+\d{2}\s+\d{2}:\d{2}:\d{2}", ln):
            yield ln.split()


def _jd(parts):
    y, mo, d = int(parts[1]), MONTHS[parts[2]], int(parts[3])
    hh, mm, ss = (int(x) for x in parts[4].split(":"))
    return calendar_to_jd(y, mo, d + (hh + mm / 60 + ss / 3600) / 24.0)


def nasa_solar(paths=None):
    """Liste von dicts: jd_td, type, gamma, magnitude."""
    paths = paths or [VALIDATION / "SE1901-2000.html", VALIDATION / "SE2001-2100.html"]
    out = []
    for p in paths:
        for parts in _catalog_lines(p):
            out.append({"jd_td": _jd(parts), "dt": float(parts[5]), "type": parts[8],
                        "gamma": float(parts[10]), "magnitude": float(parts[11])})
    return out


def nasa_lunar(paths=None):
    """Liste von dicts: jd_td, type, gamma, pen_mag, um_mag."""
    paths = paths or [VALIDATION / "LE1901-2000.html", VALIDATION / "LE2001-2100.html"]
    out = []
    for p in paths:
        for parts in _catalog_lines(p):
            out.append({"jd_td": _jd(parts), "type": parts[8], "gamma": float(parts[10]),
                        "pen_mag": float(parts[11]), "um_mag": float(parts[12])})
    return out


# ---------------------------------------------------------------------------
# JPL testpo
# ---------------------------------------------------------------------------
def read_testpo(path=None, jd_min=None, jd_max=None):
    """Zeilen (jd, target, center, coord, value) aus ``testpo.441``."""
    path = path or VALIDATION / "testpo.441"
    rows = []
    started = False
    with open(path) as f:
        for ln in f:
            if not started:
                started = ln.strip() == "EOT"
                continue
            p = ln.split()
            if len(p) != 7:
                continue
            jd = float(p[2])
            if (jd_min is not None and jd < jd_min) or (jd_max is not None and jd > jd_max):
                continue
            rows.append((jd, int(p[3]), int(p[4]), int(p[5]), float(p[6])))
    return rows


def testpo_state(spk, code: int, jd: float):
    """Zustandsvektor (km, km/d) eines testpo-Körpercodes relativ zum SSB.

    testpo-Codes: 1–9 Planeten (Baryzentren), 10 Mond, 11 Sonne,
    12 Baryzentrum, 13 Erde-Mond-Baryzentrum, 3 Erde. Andere → None.
    """
    def seg(c, t):
        for s in spk.segments:
            if s.center == c and s.target == t and s.start_jd <= jd <= s.end_jd:
                p, v = s.compute_and_differentiate(jd)
                return np.asarray(p), np.asarray(v)
        raise KeyError((c, t, jd))

    if code == 12:
        return np.zeros(3), np.zeros(3)
    if code == 13:
        return seg(0, 3)
    if code in (3, 10):
        pe, ve = seg(0, 3)
        p2, v2 = seg(3, 399 if code == 3 else 301)
        return pe + p2, ve + v2
    if code == 11:
        return seg(0, 10)
    if code in (1, 2, 4, 5, 6):
        return seg(0, code)
    return None
