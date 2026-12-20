"""Bewertung einer einzelnen Sonnenfinsternis gegen alle Kriterien.

Wird von ``scripts/run_search.py`` parallel für alle Finsternisse aufgerufen.
Der Code enthält **keine** historischen Jahreszahlen oder Daten; jede
Finsternis wird identisch behandelt.
"""
from __future__ import annotations

import numpy as np

from . import config
from .criteria import (LUNAR_GAP_DAYS, MERCURY_DAY_OFFSET, MOON_ALPHA_LIB_CUBITS,
                       MOON_BETA_LIB_CUBITS, MERCURY_ABOVE_CUBITS, TOLERANCES,
                       US_C1_AFTER_SUNRISE, US_C1_TO_C4, US_C1_TO_TOTAL, VENUS_DAY_OFFSET,
                       cubit_interval)
from .deltat import MODELS, sigma_tidal
from .ephemeris import apparent_radec, gast0_deg, tt
from .geometry import altitude_from_radec, dt_from_lambda, lambda_eff, runs_to_intervals
from .lunar import lunar_eclipse, visibility_on_grid
from .planets import (ARCUS_VISIONIS, elongation, planet_star_offsets, stations,
                      visible_by_arcus_visionis)
from .solar import local_circumstances
from .timeutil import decimal_year, format_jd

LAM_STEP = 0.25
LAM = np.arange(0.0, 360.0, LAM_STEP)
DT_OF_LAM = dt_from_lambda(LAM)               # Zweig −20000 … +66164 s
DT_ORDER = np.argsort(DT_OF_LAM)
DT_STEP = LAM_STEP / config.EARTH_ROT_DEG_PER_S


def _windows(mask) -> list[tuple[float, float]]:
    return runs_to_intervals(DT_OF_LAM[DT_ORDER], np.asarray(mask)[DT_ORDER], DT_STEP)


def _fmt_windows(ws) -> str:
    return "; ".join(f"{a:.0f}..{b:.0f}" for a, b in ws)


def _nearest_lam_index(dt):
    lam = lambda_eff(dt)
    return int(np.round(lam / LAM_STEP)) % len(LAM)


def planet_criteria(t_e: float) -> dict:
    """ΔT-unabhängige Planetenkriterien für eine Finsternis bei JD(TT) t_e."""
    out = {}
    off = np.arange(-2.5, 2.5001, 0.125)
    # --- P1 Merkur – α Tau -----------------------------------------------
    jdm = t_e + MERCURY_DAY_OFFSET + off
    dl, db, sep = planet_star_offsets("mercury", "alpha_Tau", jdm)
    mvis_m, mvis_e = visible_by_arcus_visionis("mercury", jdm)
    for name, tol in TOLERANCES.items():
        w = np.abs(off) <= tol.day_window + 1e-9
        i = np.flatnonzero(w)[np.argmin(np.abs(dl[w]))]
        lo, hi = cubit_interval(MERCURY_ABOVE_CUBITS, tol)
        out[f"P1_{name}"] = bool(abs(dl[i]) <= tol.p1_dlon)
        out[f"P1B_{name}"] = bool(abs(dl[i]) <= tol.p1_dlon and lo <= db[i] <= hi)
        out[f"P1V_{name}"] = bool(mvis_e[i])
        if name == "nominal":
            out["mercury_alphaTau_min_abs_dlon"] = float(abs(dl[i]))
            out["mercury_alphaTau_dlat_at_min"] = float(db[i])
            out["mercury_alphaTau_day_offset_at_min"] = float(MERCURY_DAY_OFFSET + off[i])
            out["mercury_elong_at_min"] = float(elongation("mercury", jdm[i]))
    # --- P2 Venus – β Tau, Stillstand ---------------------------------------
    jdv = t_e + VENUS_DAY_OFFSET + off
    _, vdb, vsep = planet_star_offsets("venus", "beta_Tau", jdv)
    st = stations("venus", t_e, half_window_d=45.0, step_d=0.5)
    if st:
        k = int(np.argmin([abs(s[0] - t_e) for s in st]))
        st_off, st_type = st[k][0] - t_e, st[k][1]
    else:
        st_off, st_type = np.nan, ""
    for name, tol in TOLERANCES.items():
        w = np.abs(off) <= tol.day_window + 1e-9
        smin = float(vsep[w].min())
        out[f"P2_{name}"] = bool(smin <= tol.p2_sep and np.isfinite(st_off)
                                 and abs(st_off) <= tol.p2_station_days)
        if name == "nominal":
            out["venus_betaTau_min_sep"] = smin
    out["venus_station_offset_days"] = float(st_off)
    out["venus_station_type"] = st_type
    out["venus_elong"] = float(elongation("venus", t_e))
    out["P2E"] = bool(out["venus_elong"] > 0)
    # --- P3 Saturn – δ Sco ---------------------------------------------------
    offs = np.arange(-90.0, 90.01, 1.0)
    _, _, ssep = planet_star_offsets("saturn", "delta_Sco", t_e + offs)
    for name, tol in TOLERANCES.items():
        w = np.abs(offs) <= tol.p3_window_days
        out[f"P3_{name}"] = bool(ssep[w].min() <= tol.p3_sep)
    out["saturn_deltaSco_min_sep_60d"] = float(ssep[np.abs(offs) <= 60].min())
    out["saturn_deltaSco_sep_at_eclipse"] = float(ssep[np.argmin(np.abs(offs))])
    # --- P4 Jupiter/Mars unsichtbar -----------------------------------------
    for pl in ("jupiter", "mars"):
        out[f"{pl}_elong"] = float(elongation(pl, t_e))
    for name, tol in TOLERANCES.items():
        inv = []
        for pl in ("jupiter", "mars"):
            m, e = visible_by_arcus_visionis(pl, np.array([t_e]), ARCUS_VISIONIS[pl] + tol.av_delta)
            inv.append(not (bool(m[0]) or bool(e[0])))
        out[f"jupiter_invisible_{name}"] = inv[0]
        out[f"mars_invisible_{name}"] = inv[1]
        out[f"P4_{name}"] = bool(inv[0] and inv[1])
    out["mercury_elong_at_eclipse"] = float(elongation("mercury", t_e))
    return out


def lunar_star_criteria(le: dict) -> dict:
    out = {}
    dl, db, _ = planet_star_offsets("moon", "alpha_Lib", np.array([le["jd_mid"]]))
    out["moon_alphaLib_dlon_at_mid"] = float(dl[0])
    jd = le["jd_mid"] + np.arange(0.0, 1.5001, 1.0 / 48.0)
    dlb, dbb, _ = planet_star_offsets("moon", "beta_Lib", jd)
    near = np.abs(dlb) <= 2.5
    out["moon_betaLib_dlat_when_conj"] = float(dbb[near][np.argmin(np.abs(dlb[near]))]) if near.any() else np.nan
    for name, tol in TOLERANCES.items():
        lo, hi = cubit_interval(MOON_ALPHA_LIB_CUBITS, tol)
        out[f"X2_{name}"] = bool(-hi <= dl[0] <= -lo)
        lo, hi = cubit_interval(MOON_BETA_LIB_CUBITS, tol)
        out[f"X3_{name}"] = bool((near & (dbb >= -hi) & (dbb <= -lo)).any())
    return out


def planets_above_horizon(jd: float, lam: float) -> dict:
    t = tt(np.array([jd]))
    lst = gast0_deg(t) + lam
    res = {}
    for pl in ("venus", "mercury", "jupiter", "mars"):
        ra, dec, _ = apparent_radec(pl, t)
        res[pl] = float(altitude_from_radec(ra, dec, lst)[0])
    return res


def evaluate_eclipse(rec: dict) -> tuple[dict, list[dict]]:
    """Alle Kriterien für eine Finsternis. Rückgabe: (Zeile, Modellzeilen)."""
    t_e = rec["jd_greatest"]
    row = dict(rec)
    row["date_tt"] = format_jd(t_e)
    row["year_astronomical"] = int(format_jd(t_e, False)[:5])
    loc = local_circumstances(t_e, LAM)
    total = loc["total_day"]
    row["S1"] = bool(total.any())
    row["S1_relaxed_mag095"] = bool((loc["mag_max_day"] >= 0.95).any())
    row["max_mag_day_any_dt"] = float(np.max(loc["mag_max_day"]))
    row["annular_possible"] = bool(loc["annular_day"].any())
    row["S1_windows_dt"] = _fmt_windows(_windows(total))

    # ---- Mondfinsternis ----------------------------------------------------
    jf = rec.get("jd_full_prev")
    lvis = np.zeros(len(LAM), bool)
    if jf is not None and np.isfinite(jf):
        le = lunar_eclipse(jf)
        row["lunar_gap_days"] = t_e - le["jd_mid"]
        row["lunar_umbral_mag"] = le["umbral_mag"]
        row["lunar_penumbral_mag"] = le["penumbral_mag"]
        row["lunar_dur_total_min"] = le["dur_total_min"]
        row["lunar_date_tt"] = format_jd(le["jd_mid"])
        row["L1"] = bool(le["umbral_mag"] > 0 and LUNAR_GAP_DAYS[0] <= t_e - le["jd_mid"] <= LUNAR_GAP_DAYS[1])
        if row["L1"]:
            lv = visibility_on_grid(le, LAM)
            lvis = lv["umbral_visible"]
            row.update(lunar_star_criteria(le))
        else:
            le = None
    else:
        row["L1"] = False
        le = None
    row["L2_any_dt"] = bool(lvis.any())

    # ---- gemeinsame ΔT-Fenster je Toleranz ----------------------------------
    us = loc["us_c1_after_sunrise"]
    masks = {}
    for name, tol in TOLERANCES.items():
        s3 = np.isfinite(us) & (np.abs(us - US_C1_AFTER_SUNRISE) <= tol.us_tol)
        j = total & s3 & lvis
        masks[name] = j
        row[f"S1S3_{name}"] = bool((total & s3).any())
        row[f"J_{name}"] = bool(j.any())
        row[f"J_windows_dt_{name}"] = _fmt_windows(_windows(j))
        # Sensitivität: nahezu total (Magnitude ≥ 0.95) statt total
        row[f"J_mag095_{name}"] = bool(((loc["mag_max_day"] >= 0.95) & s3 & lvis).any())
        s2 = np.abs(loc["dur_c1_c4_us"] - US_C1_TO_C4) <= tol.us_tol
        s4 = np.abs(loc["dur_c1_c2_us"] - US_C1_TO_TOTAL) <= tol.us_tol
        row[f"S2_{name}"] = bool((j & s2).any())
        row[f"S4_{name}"] = bool((j & s4).any())
    row["truncated_in_window"] = bool((loc["truncated"] & masks["lenient"]).any())

    # Kennwerte im Zentrum des nominalen (sonst großzügigen, sonst S1-) Fensters
    ref = masks["nominal"] if masks["nominal"].any() else (masks["lenient"] if masks["lenient"].any() else total)
    if ref.any():
        ws = _windows(ref)
        a, b = max(ws, key=lambda w: w[1] - w[0])
        dtc = 0.5 * (a + b)
        k = _nearest_lam_index(dtc)
        row["ref_dt_center"] = dtc
        row["ref_mag"] = float(loc["mag_max_day"][k])
        row["ref_us_c1"] = float(us[k])
        row["ref_dur_c1_c4_us"] = float(loc["dur_c1_c4_us"][k])
        row["ref_dur_c1_c2_us"] = float(loc["dur_c1_c2_us"][k])
        row["ref_dur_total_s"] = float(loc["dur_tot_s"][k])
        row["ref_sun_alt_max"] = float(loc["sun_alt_max"][k])
        alts = planets_above_horizon(float(loc["jd_max"][k]), float(LAM[k]))
        for pl, v in alts.items():
            row[f"alt_{pl}_at_max"] = v
        row["P5"] = bool(all(v > 0 for v in alts.values()))

    # ---- Planeten (ΔT-unabhängig) -----------------------------------------
    row.update(planet_criteria(t_e))

    # ---- ΔT-Modelle ----------------------------------------------------------
    model_rows = []
    if row["S1"]:
        y = float(decimal_year(t_e))
        for m in MODELS.values():
            c = float(np.asarray(m.value(y)))
            k = _nearest_lam_index(c)
            mr = {"eclipse_id": rec["eclipse_id"], "date_tt": row["date_tt"], "model": m.name,
                  "kind": m.kind, "dt_central": c,
                  "sigma": float(sigma_tidal(y)) if m.kind == "tidal" else np.nan,
                  "central_total_day": bool(total[k]),
                  "central_mag": float(loc["mag_max_day"][k]),
                  "central_us_c1": float(us[k]),
                  "central_lunar_visible": bool(lvis[k])}
            for name, tol in TOLERANCES.items():
                lo, hi = m.interval(y, tol.k_sigma)
                lo, hi = float(np.asarray(lo)), float(np.asarray(hi))
                inside = (DT_OF_LAM >= lo - DT_STEP / 2) & (DT_OF_LAM <= hi + DT_STEP / 2)
                mr[f"lo_{name}"], mr[f"hi_{name}"] = lo, hi
                mr[f"S1_in_interval_{name}"] = bool((total & inside).any())
                mr[f"J_in_interval_{name}"] = bool((masks[name] & inside).any())
            model_rows.append(mr)
    return row, model_rows
