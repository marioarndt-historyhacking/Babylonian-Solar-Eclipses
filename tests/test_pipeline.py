"""Ende-zu-Ende-Prüfung der Bewertung an modernen Finsternissen."""
import numpy as np
import pytest

from bm45745.timeutil import calendar_to_jd
from conftest import needs_ephemeris


@needs_ephemeris
def test_lunar_visibility_2000_jan_21():
    """Totale Mondfinsternis 2000-01-21: in New York sichtbar, in Tokio nicht."""
    from bm45745.geometry import lambda_eff
    from bm45745.lunar import lunar_eclipse, visibility_on_grid
    from bm45745.validation import nasa_lunar
    le = lunar_eclipse(calendar_to_jd(2000, 1, 21.2))
    ref = min(nasa_lunar(), key=lambda r: abs(r["jd_td"] - le["jd_mid"]))
    assert le["umbral_mag"] == pytest.approx(ref["um_mag"], abs=0.01)
    ny = visibility_on_grid(le, [lambda_eff(64.0, -74.0)], lat_deg=40.7, height_m=10)
    tk = visibility_on_grid(le, [lambda_eff(64.0, 139.7)], lat_deg=35.7, height_m=10)
    assert ny["umbral_visible"][0] and not tk["umbral_visible"][0]


@needs_ephemeris
def test_evaluate_1999_eclipse_dt_window():
    """1999-08-11 ist am Breitenkreis Babylons nur für ΔT ≈ −1600 s total
    (Totalitätszone bei ~51° O, Raum Isfahan) – nicht für das wahre ΔT ≈ 64 s."""
    from bm45745 import solar
    from bm45745.pipeline import evaluate_eclipse
    jd0 = calendar_to_jd(1999, 8, 11)
    jd, ph = solar.lunar_phases(jd0 - 20, jd0 + 2)
    jc = jd[ph == 0][-1]
    g = solar.global_eclipse(jc)
    rec = dict(eclipse_id="T", jd_conj=jc, jd_greatest=g.jd_greatest, gamma=g.gamma, type=g.kind,
               jd_full_prev=jd[(ph == 2) & (jd < jc)][-1])
    row, models = evaluate_eclipse(rec)
    assert row["S1"]
    a, b = (float(x) for x in row["S1_windows_dt"].split(";")[0].split(".."))
    assert a < -1500 < b and b < 64
    assert row["L1"]                       # partielle Mondfinsternis 1999-07-28
    assert not row["P1_nominal"]           # Merkur weit von α Tau entfernt
    assert {m["model"] for m in models} >= {"SMHZ2021", "LowDrift_const"}
    smhz = [m for m in models if m["model"] == "SMHZ2021"][0]
    assert smhz["dt_central"] == pytest.approx(64, abs=2) and not smhz["central_total_day"]
