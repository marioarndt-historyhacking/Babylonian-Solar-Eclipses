"""Finsternisrechnung gegen die NASA-Kataloge (Espenak) 1901–2003.

Diese Kataloge beruhen auf VSOP87/ELP-2000/82, nicht auf DE441; erwartet wird
daher Übereinstimmung im Bereich weniger Sekunden bzw. ~0.001 in γ.
"""
import numpy as np
import pytest

from bm45745.timeutil import calendar_to_jd
from conftest import needs_ephemeris


@pytest.fixture(scope="module")
def ours():
    from bm45745 import solar
    jd0, jd1 = calendar_to_jd(1901, 1, 1), calendar_to_jd(2003, 12, 20)
    jd, ph = solar.lunar_phases(jd0, jd1)
    from bm45745.ephemeris import apparent_ecliptic, tt
    new = jd[ph == 0]
    _, beta, _ = apparent_ecliptic("moon", tt(new))
    out = []
    for j in new[np.abs(beta) < 1.6]:
        g = solar.global_eclipse(j)
        if abs(g.gamma) < 1.6:
            out.append(g)
    full = jd[ph == 2]
    return out, full


@needs_ephemeris
def test_solar_catalog(ours):
    from bm45745.validation import nasa_solar
    mine, _ = ours
    ref = [r for r in nasa_solar() if r["jd_td"] < calendar_to_jd(2003, 12, 20)]
    # Jede NASA-Finsternis muss gefunden werden; zusätzliche eigene Einträge
    # dürfen nur Grenzfälle mit |γ| > 1.5 sein (Halbschatten verfehlt die Erde knapp).
    matched = set()
    for r in ref:
        k = min(range(len(mine)), key=lambda k: abs(mine[k].jd_greatest - r["jd_td"]))
        assert abs(mine[k].jd_greatest - r["jd_td"]) < 0.01, r
        matched.add(k)
    extra = [mine[k] for k in range(len(mine)) if k not in matched]
    assert all(abs(g.gamma) > 1.5 for g in extra), extra
    dts, dgs, nmis = [], [], 0
    for r in ref:
        g = min(mine, key=lambda g: abs(g.jd_greatest - r["jd_td"]))
        dts.append((g.jd_greatest - r["jd_td"]) * 86400)
        dgs.append(g.gamma - r["gamma"])
        t_ref = r["type"][0]
        if t_ref in "TA" and abs(r["gamma"]) < 0.95:
            if g.kind[0] != t_ref:
                nmis += 1
    dts, dgs = np.array(dts), np.array(dgs)
    print(f"Sonne: n={len(ref)} |Δt| max {np.abs(dts).max():.1f} s, |Δγ| max {np.abs(dgs).max():.4f}, Typ-Fehler {nmis}")
    assert np.abs(dts).max() < 30
    assert np.abs(dgs).max() < 0.003
    assert nmis <= 2   # Hybrid-Finsternisse werden von NASA als T/A nahe der Grenze geführt


@needs_ephemeris
def test_lunar_catalog(ours):
    from bm45745.lunar import lunar_eclipse
    from bm45745.validation import nasa_lunar
    _, full = ours
    ref = [r for r in nasa_lunar() if r["jd_td"] < calendar_to_jd(2003, 12, 10) and r["um_mag"] > 0.02]
    errs, dts = [], []
    for r in ref:
        jf = full[np.argmin(np.abs(full - r["jd_td"]))]
        le = lunar_eclipse(jf)
        errs.append(le["umbral_mag"] - r["um_mag"])
        dts.append((le["jd_mid"] - r["jd_td"]) * 86400)
    errs, dts = np.array(errs), np.array(dts)
    print(f"Mond: n={len(ref)} |Δmag| max {np.abs(errs).max():.4f}, |Δt| max {np.abs(dts).max():.0f} s")
    assert np.abs(errs).max() < 0.01
    assert np.abs(dts).max() < 120


@needs_ephemeris
@pytest.mark.parametrize("place,lat,lon,total", [
    ("München", 48.14, 11.58, True),
    ("Paris", 48.86, 2.35, False),
    ("Stuttgart", 48.78, 9.18, True),
])
def test_local_1999(place, lat, lon, total):
    """Totale Sonnenfinsternis 1999-08-11: München/Stuttgart total, Paris nicht."""
    from bm45745 import solar
    from bm45745.geometry import lambda_eff
    jd0 = calendar_to_jd(1999, 8, 11.46)
    loc = solar.local_circumstances(jd0, np.array([lambda_eff(64.0, lon)]), lat_deg=lat, height_m=500)
    assert bool(loc["total_day"][0]) is total, place
    assert loc["mag_max_day"][0] > 0.98
