"""Bewertung zweier weiterer babylonischer Sonnenfinsternisberichte.

Analog zu BM 45745 (:mod:`bm45745.pipeline`) wird jede Sonnenfinsternis
−1000 … +2000 gegen die Angaben eines Textes geprüft, ohne Jahreszahlen und
ohne ΔT-Vorgabe. Die Textgrundlage steht in
``data/observations_event_B_lbat1438.csv`` und ``data/observations_event_C_sh1_313.csv``
(Transliteration/Übersetzung nach Huber & De Meis 2004).

* **Ereignis B** – LBAT 1438 (= Hunger, ADART V S. 63) mit Parallele im
  Tagebuch SH2,315; vorangehende Mondfinsternis LBAT 1437 (ADART V S. 61).
* **Ereignis C** – Tagebuch SH1,313 (ADART I S. 313); vorangehende
  Mondfinsternis SH1,309+311 (nicht beobachtet, „vorübergehend“).
* **Ereignis D** – Zieljahrtext BM 34034 (= LBAT 1285) *allein*, also ohne
  die Angaben des Tagebuchs BM 45745: Sonnenfinsternis Rev. 24–28,
  vorangehende Mondfinsternis Rev. 17–23, Mondsechs-Werte des 15.
  (``data/observations_event_D_bm34034.csv``).

Die meisten Angaben dieser Texte (Zeiten nach Sonnenaufgang, Planeten über
oder unter dem Horizont, Aufgang des Mars während der Finsternis) hängen von
der Erdorientierung ab. Sie werden daher auf demselben λ_eff-Raster wie die
Finsternis ausgewertet und zu einem gemeinsamen ΔT-Fenster verknüpft.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from . import config
from .deltat import MODELS, sigma_tidal
from .ephemeris import apparent_radec, apparent_tod, gast0_deg, tt
from .geometry import altitude_from_radec, sunrise_hour_angle, wrap180
from .lunar import lunar_eclipse, visibility_on_grid
from .pipeline import DT_OF_LAM, DT_STEP, LAM, _fmt_windows, _nearest_lam_index, _windows
from .planets import PLANET_HORIZON_ALT, planet_star_offsets
from .solar import local_circumstances
from .timeutil import decimal_year, format_jd
from . import units

SIDEREAL_DEG_PER_DAY = 360.98564736629
LUNAR_GAP_DAYS = (13.0, 16.5)


@dataclass(frozen=True)
class TolB:
    name: str
    us_tol: float          # Zeitangaben in UŠ
    mag_lo: float          # „über ein Drittel“
    mag_hi: float
    lunar_min_umag: float  # Mondfinsternis: „ganz bedeckt“
    planet_mode: str       # "all" (C1, Max, C4), "max", "any"
    mars_window: str       # "clearing" (Max→C4), "eclipse" (C1→C4), "wide" (±7.5 UŠ)
    k_sigma: float
    extra_deg: float


TOL_B = {
    "strict": TolB("strict", 4, 1 / 3, 2 / 3, 1.0, "all", "clearing", 1.0, 1.0),
    "nominal": TolB("nominal", 8, 1 / 3, 1.0, 1.0, "max", "eclipse", 2.0, 2.0),
    "lenient": TolB("lenient", 15, 0.25, 1.0, 0.5, "any", "wide", 3.0, 3.0),
}


@dataclass(frozen=True)
class TolC:
    name: str
    us_tol: float
    mag_sr_lo: float       # Bedeckung bei Sonnenaufgang („2 Finger“ = 2/12)
    mag_sr_hi: float
    planet_mode: str       # "both" (Aufgang und Ende), "mid", "any"
    k_sigma: float


TOL_C = {
    "strict": TolC("strict", 4, 1.5 / 12, 2.5 / 12, "both", 1.0),
    "nominal": TolC("nominal", 8, 1.0 / 12, 3.0 / 12, "mid", 2.0),
    "lenient": TolC("lenient", 15, 0.01, 4.0 / 12, "any", 3.0),
}

PRIMARY_B = {
    "S1": "partielle Finsternis bei Tag, größte Phase im Bereich „über ein Drittel“ (nicht total)",
    "S3": "1. Kontakt 30 UŠ (1 bēru) nach Sonnenaufgang",
    "D": "Gesamtdauer 30 UŠ",
    "PV": "Venus, Merkur, Saturn während der Finsternis über dem Horizont",
    "PJ": "Jupiter während der Finsternis unter dem Horizont („die übrigen Planeten standen nicht da“)",
    "PM": "Mars geht während der Finsternis auf (gegen Ende der Aufhellung)",
    "L1": "Mondfinsternis beim Vollmond 13–16.5 d zuvor, ganz bedeckt",
    "L2": "Kernschattenphase dieser Mondfinsternis in Babylon sichtbar (gleiches ΔT)",
}
SECONDARY_B = {
    "O": "Anstieg (C1→Max) 15 UŠ", "C": "Aufhellung (Max→C4) 15 UŠ",
    "PA": "Beginn auf der Nordwestseite (Positionswinkel 270–360° am 1. Kontakt)",
    "X1": "Mond bei der Mondfinsternis 2 Ellen vor (westlich) γ Vir",
    "X2": "bei der Mondfinsternis: Jupiter, Venus, Saturn über, Mars unter dem Horizont, Merkur geht während des Anstiegs auf",
    "X3": "Mond geht verfinstert unter",
}
PRIMARY_C = {
    "S1": "Sonne geht verfinstert auf; Bedeckung bei Aufgang ≈ 2 Finger (2/12)",
    "S3": "größte Phase 6 UŠ nach Sonnenaufgang",
    "S4": "Ende 20 UŠ nach Sonnenaufgang",
    "P": "Mars und Venus während der Finsternis über dem Horizont",
}
SECONDARY_C = {
    "PA": "bedeckter Teil auf der Südseite bei Sonnenaufgang (Positionswinkel 90–270°)",
    "L0": "beim Vollmond 13–16.5 d zuvor eine (Halb-/Kern-)Schatten-Mondfinsternis („vorübergehend“, nicht beobachtet)",
}


def _planet_radec(t_e: float, planets):
    t = tt(np.array([t_e]))
    out = {}
    for pl in planets:
        ra, dec, _ = apparent_radec(pl, t)
        out[pl] = (float(np.atleast_1d(ra)[0]), float(np.atleast_1d(dec)[0]))
    return out, float(gast0_deg(t)[0])


def _alt(radec, g0, t_e, jd_q, lam):
    """Höhe eines Planeten zu Zeitpunkten jd_q (L,) bei effektiven Längen lam (L,)."""
    lst = g0 + SIDEREAL_DEG_PER_DAY * (np.asarray(jd_q) - t_e) + lam
    return altitude_from_radec(radec[0], radec[1], lst)


def _up(a):
    return np.nan_to_num(a, nan=-90.0) > PLANET_HORIZON_ALT


def _model_rows(rec, row, masks, extra_masks, loc, t_e, mag_key="mag_max_day", more=None):
    out = []
    y = float(decimal_year(t_e))
    for m in MODELS.values():
        c = float(np.asarray(m.value(y)))
        k = _nearest_lam_index(c)
        mr = {"eclipse_id": rec["eclipse_id"], "date_tt": row["date_tt"], "model": m.name, "kind": m.kind,
              "dt_central": c, "sigma": float(sigma_tidal(y)) if m.kind == "tidal" else np.nan,
              "central_mag": float(loc[mag_key][k])}
        for nm, mk in extra_masks.items():
            mr[f"central_{nm}"] = bool(mk[k])
        for tol_name, mask in masks.items():
            ks = {"strict": 1.0, "nominal": 2.0, "lenient": 3.0}[tol_name]
            lo, hi = (float(np.asarray(v)) for v in m.interval(y, ks))
            inside = (DT_OF_LAM >= lo - DT_STEP / 2) & (DT_OF_LAM <= hi + DT_STEP / 2)
            mr[f"lo_{tol_name}"], mr[f"hi_{tol_name}"] = lo, hi
            mr[f"J_in_interval_{tol_name}"] = bool((mask & inside).any())
            mr[f"eclipse_in_interval_{tol_name}"] = bool(((loc["mag_max_day"] > 0) & inside).any())
        for nm, (tol_name, mask) in (more or {}).items():
            ks = {"strict": 1.0, "nominal": 2.0, "lenient": 3.0}[tol_name]
            lo, hi = (float(np.asarray(v)) for v in m.interval(y, ks))
            inside = (DT_OF_LAM >= lo - DT_STEP / 2) & (DT_OF_LAM <= hi + DT_STEP / 2)
            mr[f"{nm}_in_interval"] = bool((mask & inside).any())
        out.append(mr)
    return out


def _lunar_details(le: dict, lam, planets=("jupiter", "venus", "saturn", "mars", "mercury")):
    """Größen der Mondfinsternis je λ: Mondhöhe an U1/U4, Planetenhöhen, Sonnenaufgang."""
    jd_q = np.array([le["jd_u1"], le["jd_mid"], le["jd_u4"]])
    t = tt(jd_q)
    th0 = gast0_deg(t)
    M = apparent_tod("moon", t)
    S = apparent_tod("sun", t)
    from .geometry import observer_constants, DEG
    rc, rs = observer_constants()
    phi = config.BABYLON_LAT_DEG * DEG
    lst = (th0[:, None] + lam[None, :]) * DEG
    cl, sl = np.cos(lst), np.sin(lst)
    x, y, z = M[0][:, None] - rc * cl, M[1][:, None] - rc * sl, (M[2] - rs)[:, None]
    r = np.sqrt(x * x + y * y + z * z)
    moon_alt = np.degrees(np.arcsin((np.cos(phi) * (x * cl + y * sl) + np.sin(phi) * z) / r))
    ra_s = np.degrees(np.arctan2(S[1], S[0])) % 360
    dec_s = np.degrees(np.arctan2(S[2], np.hypot(S[0], S[1])))
    h0 = sunrise_hour_angle(dec_s[0])
    ha_u1 = wrap180(th0[0] + lam - ra_s[0])
    us_u1_before_sunrise = (-h0 - ha_u1) % 360.0   # UŠ von U1 bis Sonnenaufgang
    radec, g0 = _planet_radec(le["jd_mid"], planets)
    alts = {pl: {k: _alt(radec[pl], g0, le["jd_mid"], np.full(len(lam), jd_q[i]), lam)
                 for i, k in enumerate(("u1", "mid", "u4"))} for pl in planets}
    return moon_alt, us_u1_before_sunrise, alts


def evaluate_event_b(rec: dict):
    """LBAT 1438 (+ SH2,315) und Mondfinsternis LBAT 1437."""
    t_e = rec["jd_greatest"]
    row = {k: rec[k] for k in ("eclipse_id", "jd_conj", "jd_greatest", "gamma", "type", "jd_full_prev")}
    row["date_tt"] = format_jd(t_e)
    loc = local_circumstances(t_e, LAM)
    mag = loc["mag_max_day"]
    partial_day = (mag > 0) & ~loc["total_day"] & (loc["sun_alt_max"] > 0)
    row["max_mag_day_any_dt"] = float(np.max(mag))
    row["any_day_eclipse"] = bool(partial_day.any() or loc["total_day"].any())
    radec, g0 = _planet_radec(t_e, ("venus", "mercury", "saturn", "jupiter", "mars"))
    times = {"c1": loc["jd_c1"], "max": loc["jd_max"], "c4": loc["jd_c4"]}
    alt = {pl: {k: _alt(radec[pl], g0, t_e, v, LAM) for k, v in times.items()} for pl in radec}
    us_unit = 1.0 / 360.0
    # Mondfinsternis
    jf = rec.get("jd_full_prev")
    lvis = np.zeros(len(LAM), bool)
    lmoon = None
    if jf is not None and np.isfinite(jf):
        le = lunar_eclipse(jf)
        row["lunar_date_tt"] = format_jd(le["jd_mid"])
        row["lunar_gap_days"] = t_e - le["jd_mid"]
        row["lunar_umbral_mag"] = le["umbral_mag"]
        row["lunar_dur_total_min"] = le["dur_total_min"]
        gap_ok = LUNAR_GAP_DAYS[0] <= t_e - le["jd_mid"] <= LUNAR_GAP_DAYS[1]
        if gap_ok and le["umbral_mag"] > 0:
            lvis = visibility_on_grid(le, LAM)["umbral_visible"]
            moon_alt, us_u1_bsr, lalts = _lunar_details(le, LAM)
            dl, _, _ = planet_star_offsets("moon", "gamma_Vir", np.array([le["jd_mid"]]))
            row["moon_gammaVir_dlon_at_mid"] = float(dl[0])
            lmoon = (moon_alt, us_u1_bsr, lalts)
    else:
        gap_ok, le = False, None
    us_c1 = loc["us_c1_after_sunrise"]
    d14 = loc["dur_c1_c4_us"]
    onset = (loc["jd_max"] - loc["jd_c1"]) / us_unit
    clear = (loc["jd_c4"] - loc["jd_max"]) / us_unit
    masks = {}
    for name, tol in TOL_B.items():
        s1 = partial_day & (mag >= tol.mag_lo) & (mag < tol.mag_hi)
        s3 = np.abs(us_c1 - 30.0) <= tol.us_tol
        d = np.abs(d14 - 30.0) <= tol.us_tol
        keys = {"all": ("c1", "max", "c4"), "max": ("max",), "any": ("c1", "max", "c4")}[tol.planet_mode]
        comb = np.all if tol.planet_mode != "any" else np.any
        pv = np.ones(len(LAM), bool)
        for pl in ("venus", "mercury", "saturn"):
            pv &= comb([_up(alt[pl][k]) for k in keys], axis=0)
        if tol.planet_mode == "any":
            pj = np.any([~_up(alt["jupiter"][k]) for k in keys], axis=0)
        else:
            pj = np.all([~_up(alt["jupiter"][k]) for k in keys], axis=0)
        a1, am, a4 = alt["mars"]["c1"], alt["mars"]["max"], alt["mars"]["c4"]
        if tol.mars_window == "clearing":
            pm = ~_up(am) & _up(a4)
        elif tol.mars_window == "eclipse":
            pm = ~_up(a1) & _up(a4)
        else:  # ±7.5 UŠ (30 min) um die Finsternis
            wb = _alt(radec["mars"], g0, t_e, loc["jd_c1"] - 7.5 * us_unit, LAM)
            we = _alt(radec["mars"], g0, t_e, loc["jd_c4"] + 7.5 * us_unit, LAM)
            pm = ~_up(wb) & _up(we)
        l1 = bool(gap_ok and le is not None and le["umbral_mag"] >= tol.lunar_min_umag)
        j = s1 & s3 & d & pv & pj & pm & lvis & l1
        masks[name] = j
        crit = {"S1": s1, "S3": s3, "D": d, "PV": pv, "PJ": pj, "PM": pm,
                "L1": np.full(len(LAM), l1), "L2": lvis}
        cum = np.ones(len(LAM), bool)
        for k, v in crit.items():
            cum &= v
            row[f"CUM_{k}_{name}"] = bool(cum.any())
        for k in crit:   # Leave-one-out: alle Kriterien außer k bei gemeinsamem ΔT
            rest = np.ones(len(LAM), bool)
            for k2, v2 in crit.items():
                if k2 != k:
                    rest &= v2
            row[f"LOO_{k}_{name}"] = bool(rest.any())
        for k, v in (("S1", s1), ("S3", s1 & s3), ("D", s1 & d), ("PV", s1 & pv), ("PJ", s1 & pj),
                     ("PM", s1 & pm), ("L2", s1 & lvis)):
            row[f"{k}_{name}"] = bool(v.any())
        row[f"L1_{name}"] = l1
        row[f"J_{name}"] = bool(j.any())
        row[f"J_windows_dt_{name}"] = _fmt_windows(_windows(j))
        # Zusatz
        row[f"O_{name}"] = bool((j & (np.abs(onset - 15) <= tol.us_tol)).any())
        row[f"C_{name}"] = bool((j & (np.abs(clear - 15) <= tol.us_tol)).any())
        row[f"PA_{name}"] = bool((j & (loc["pa_moon_c1"] >= 270)).any())
        if lmoon is not None:
            moon_alt, us_u1_bsr, la = lmoon
            lo, hi = units.cubit_range_deg(2.0, tol.extra_deg)
            row[f"X1_{name}"] = bool(-hi <= row["moon_gammaVir_dlon_at_mid"] <= -lo)
            x2 = (_up(la["jupiter"]["mid"]) & _up(la["venus"]["mid"]) & _up(la["saturn"]["mid"])
                  & ~_up(la["mars"]["mid"]) & ~_up(la["mercury"]["u1"]) & _up(la["mercury"]["mid"]))
            row[f"X2_{name}"] = bool((j & x2).any())
            row[f"X3_{name}"] = bool((j & _up(moon_alt[0]) & ~_up(moon_alt[2])).any())
    row["S1_windows_dt_nominal"] = _fmt_windows(_windows(partial_day & (mag >= 1 / 3)))
    # Kennwerte im Zentrum des nominalen (sonst großzügigen) Fensters
    ref = masks["nominal"] if masks["nominal"].any() else masks["lenient"]
    if ref.any():
        a, b = max(_windows(ref), key=lambda w: w[1] - w[0])
        k = _nearest_lam_index(0.5 * (a + b))
        row["ref_dt_center"] = 0.5 * (a + b)
        row.update({"ref_mag": float(mag[k]), "ref_us_c1": float(us_c1[k]), "ref_dur_us": float(d14[k]),
                    "ref_onset_us": float(onset[k]), "ref_clear_us": float(clear[k]),
                    "ref_pa_c1": float(loc["pa_moon_c1"][k])})
        for pl in alt:
            row[f"alt_{pl}_c1"] = float(alt[pl]["c1"][k])
            row[f"alt_{pl}_c4"] = float(alt[pl]["c4"][k])
    mrows = _model_rows(rec, row, masks, {"partial_day_in_range": partial_day & (mag >= 1 / 3)}, loc, t_e)
    return row, mrows


def evaluate_event_c(rec: dict):
    """SH1,313: Sonne geht verfinstert auf."""
    t_e = rec["jd_greatest"]
    row = {k: rec[k] for k in ("eclipse_id", "jd_conj", "jd_greatest", "gamma", "type", "jd_full_prev")}
    row["date_tt"] = format_jd(t_e)
    loc = local_circumstances(t_e, LAM)
    msr = np.nan_to_num(loc["mag_at_sunrise"], nan=-1.0)
    risen_eclipsed = loc["sunrise_in_eclipse"]
    row["max_mag_at_sunrise_any_dt"] = float(msr.max())
    row["sunrise_eclipse_possible"] = bool(risen_eclipsed.any())
    radec, g0 = _planet_radec(t_e, ("mars", "venus"))
    jsr, jc4 = loc["jd_sunrise"], loc["jd_c4"]
    mid = 0.5 * (jsr + jc4)
    alt = {pl: {"sr": _alt(radec[pl], g0, t_e, jsr, LAM), "mid": _alt(radec[pl], g0, t_e, mid, LAM),
                "c4": _alt(radec[pl], g0, t_e, jc4, LAM)} for pl in radec}
    masks = {}
    for name, tol in TOL_C.items():
        s1 = risen_eclipsed & (msr >= tol.mag_sr_lo) & (msr <= tol.mag_sr_hi)
        s3 = np.abs(loc["us_max_after_sunrise"] - 6.0) <= tol.us_tol
        s4 = np.abs(loc["us_c4_after_sunrise"] - 20.0) <= tol.us_tol
        if tol.planet_mode == "both":
            p = np.all([_up(alt[pl][k]) for pl in alt for k in ("sr", "c4")], axis=0)
        elif tol.planet_mode == "mid":
            p = np.all([_up(alt[pl]["mid"]) for pl in alt], axis=0)
        else:
            p = np.all([np.any([_up(alt[pl][k]) for k in ("sr", "mid", "c4")], axis=0) for pl in alt], axis=0)
        j = s1 & s3 & s4 & p
        masks[name] = j
        crit = {"S1": s1, "S3": s3, "S4": s4, "P": p}
        cum = np.ones(len(LAM), bool)
        for k, v in crit.items():
            cum &= v
            row[f"CUM_{k}_{name}"] = bool(cum.any())
        for k in crit:
            rest = np.ones(len(LAM), bool)
            for k2, v2 in crit.items():
                if k2 != k:
                    rest &= v2
            row[f"LOO_{k}_{name}"] = bool(rest.any())
        for k, v in (("S1", s1), ("S3", s1 & s3), ("S4", s1 & s4), ("P", s1 & p)):
            row[f"{k}_{name}"] = bool(v.any())
        row[f"J_{name}"] = bool(j.any())
        row[f"J_windows_dt_{name}"] = _fmt_windows(_windows(j))
        pa = loc["pa_moon_sunrise"]
        row[f"PA_{name}"] = bool((j & (pa > 90) & (pa < 270)).any())
    row["S1_windows_dt_nominal"] = _fmt_windows(_windows(risen_eclipsed & (msr >= 1 / 12) & (msr <= 3 / 12)))
    jf = rec.get("jd_full_prev")
    if jf is not None and np.isfinite(jf):
        le = lunar_eclipse(jf)
        row["lunar_date_tt"] = format_jd(le["jd_mid"])
        row["lunar_umbral_mag"] = le["umbral_mag"]
        row["lunar_penumbral_mag"] = le["penumbral_mag"]
        row["L0"] = bool(le["penumbral_mag"] > 0 and LUNAR_GAP_DAYS[0] <= t_e - le["jd_mid"] <= LUNAR_GAP_DAYS[1])
    else:
        row["L0"] = False
    ref = masks["nominal"] if masks["nominal"].any() else masks["lenient"]
    if ref.any():
        a, b = max(_windows(ref), key=lambda w: w[1] - w[0])
        k = _nearest_lam_index(0.5 * (a + b))
        row["ref_dt_center"] = 0.5 * (a + b)
        row.update({"ref_mag_at_sunrise": float(msr[k]), "ref_mag_max": float(loc["mag_max"][k]),
                    "ref_us_max": float(loc["us_max_after_sunrise"][k]),
                    "ref_us_c4": float(loc["us_c4_after_sunrise"][k]),
                    "ref_pa_sunrise": float(loc["pa_moon_sunrise"][k])})
        for pl in alt:
            row[f"alt_{pl}_sunrise"] = float(alt[pl]["sr"][k])
            row[f"alt_{pl}_c4"] = float(alt[pl]["c4"][k])
    mrows = _model_rows(rec, row, masks, {"sunrise_eclipse_in_range": risen_eclipsed & (msr >= 1 / 12) & (msr <= 3 / 12)},
                        loc, t_e)
    return row, mrows


# ---------------------------------------------------------------------------
# Ereignis D: BM 34034 (= LBAT 1285) allein
# ---------------------------------------------------------------------------
R_MOON_KM = 1737.4
MOON_LIMB_REFRACTION = -0.5667     # Oberrand am Horizont: Mitte bei −0.5667° − Halbmesser
US_PER_DAY = 360.0


@dataclass(frozen=True)
class TolD:
    name: str
    us_tol: float          # Zeitangaben in UŠ (Sonnenfinsternis, Dauer, Zeit der Mondfinsternis)
    lmag_lo: float         # Mondfinsternis „7 (8) Finger“ in Zwölfteln des Durchmessers
    lmag_hi: float
    lunar_vis: str         # "u1": Beginn U1 sichtbar; "any": irgendeine Kernschattenphase sichtbar
    me_tol: float          # ME (berechnet?) ± UŠ
    na_tol: float          # na (gemessen) ± UŠ
    k_sigma: float


TOL_D = {
    "strict": TolD("strict", 4, 6 / 12, 9 / 12, "u1", 2.0, 1.5, 1.0),
    "nominal": TolD("nominal", 8, 5 / 12, 10 / 12, "any", 4.0, 3.0, 2.0),
    "lenient": TolD("lenient", 15, 3 / 12, 9.0, "any", 6.0, 5.0, 3.0),
}

PRIMARY_D = {
    "S1": "totale Sonnenfinsternis bei Tag in Babylon (Rev. 26–27 „ganz total“)",
    "S3": "1. Kontakt 24 UŠ nach Sonnenaufgang (Rev. 28)",
    "S4": "1. Kontakt → Beginn der Totalität 18 UŠ (Rev. 26)",
    "L1": "Kernschatten-Mondfinsternis beim Vollmond 13–16.5 d zuvor, Größe ≈ 7–8 Finger (Rev. 17–22)",
    "L2": "diese Mondfinsternis in Babylon nachts sichtbar (streng: schon der Beginn U1), gleiches ΔT",
}
SECONDARY_D = {
    "PA": "Sonnenfinsternis beginnt auf der Südwestseite (PA 180–270° am 1. Kontakt)",
    "LP": "Mondfinsternis beginnt auf der Südostseite (PA 90–180° an U1)",
    "LD": "Mondfinsternis: Anstieg U1 → größte Phase 18 UŠ",
    "LT1": "Beginn der Mondfinsternis 1 bēru = 30 UŠ vor Sonnenaufgang (überlieferte Lesung)",
    "LT2": "Beginn der Mondfinsternis 2 bēru = 60 UŠ vor Sonnenaufgang (Emendation Huber)",
    "ME1": "ME (Mondaufgang → Sonnenuntergang) am Abend vor der Finsternisnacht 7;40 UŠ (Hunger)",
    "ME2": "ME 17;40 UŠ (Lesung Huber)",
    "NA": "na (Sonnenaufgang → Monduntergang) am Morgen nach der Finsternisnacht 3 UŠ (gemessen)",
    "SEC": "alle Zusatzkriterien gemeinsam (LT1∨LT2, ME1∨ME2), gleiches ΔT",
}


def _topo_alt(V, th0, lam):
    """Topozentrische Höhe (T, L) und Entfernung eines geozentrischen Vektors V (3, T) in km."""
    from .geometry import DEG, observer_constants
    rc, rs = observer_constants()
    phi = config.BABYLON_LAT_DEG * DEG
    lst = (th0[:, None] + lam[None, :]) * DEG
    cl, sl = np.cos(lst), np.sin(lst)
    x, y, z = V[0][:, None] - rc * cl, V[1][:, None] - rc * sl, (V[2] - rs)[:, None]
    r = np.sqrt(x * x + y * y + z * z)
    u = (np.cos(phi) * (x * cl + y * sl) + np.sin(phi) * z) / r
    return np.degrees(np.arcsin(np.clip(u, -1.0, 1.0))), r


def _crossings(jd, f, rising: bool):
    """Nullstellen von f (T, L) je Spalte; (T−1, L) mit NaN, wo keine liegt."""
    a0, a1 = f[:-1], f[1:]
    m = (a0 < 0) & (a1 >= 0) if rising else (a0 >= 0) & (a1 < 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        w = a0 / (a0 - a1)
    tc = jd[:-1, None] + w * (jd[1:] - jd[:-1])[:, None]
    return np.where(m, tc, np.nan)


def _last_before(tc, ref):
    v = np.where(tc <= ref, tc, -np.inf).max(axis=0)
    return np.where(np.isfinite(v), v, np.nan)


def _first_after(tc, ref):
    v = np.where(tc > ref, tc, np.inf).min(axis=0)
    return np.where(np.isfinite(v), v, np.nan)


def _nearest(tc, ref):
    d = np.abs(tc - ref[None, :])
    d = np.where(np.isnan(d), np.inf, d)
    i = d.argmin(axis=0)
    v = tc[i, np.arange(tc.shape[1])]
    return np.where(np.isfinite(d.min(axis=0)) & (d.min(axis=0) < 0.5), v, np.nan)


def lunar_six_and_timing(le: dict, lam, step_min: float = 2.0) -> dict:
    """Mondsechs-Größen und Zeitpunkt der Mondfinsternis für alle effektiven Längen.

    * ``sunset``: letzter Sonnenuntergang vor der Finsternismitte („Abend des 15.“),
    * ``sunrise``: erster Sonnenaufgang danach („Morgen des 15.“),
    * ``me_us``  = Sonnenuntergang − Mondaufgang (UŠ; > 0: Mond geht vor Sonnenuntergang auf),
    * ``na_us``  = Monduntergang − Sonnenaufgang (UŠ; > 0: Mond geht nach Sonnenaufgang unter),
    * ``u1_before_sunrise_us`` = Sonnenaufgang − U1 (UŠ).

    Auf- und Untergang: Sonnenmitte −0.833°, Mond-Oberrand mit Refraktion
    (topozentrische Mitte −0.5667° − Halbmesser).
    """
    lam = np.asarray(lam, float)
    jd = le["jd_mid"] + np.arange(-0.9, 0.9 + 1e-9, step_min / 1440.0)
    t = tt(jd)
    th0 = gast0_deg(t)
    a_s, _ = _topo_alt(apparent_tod("sun", t), th0, lam)
    a_m, r_m = _topo_alt(apparent_tod("moon", t), th0, lam)
    f_s = a_s - config.SUNRISE_ALT_DEG
    f_m = a_m - (MOON_LIMB_REFRACTION - np.degrees(np.arcsin(R_MOON_KM / r_m)))
    ss = _last_before(_crossings(jd, f_s, rising=False), le["jd_mid"])
    sr = _first_after(_crossings(jd, f_s, rising=True), ss[None, :])
    mr = _nearest(_crossings(jd, f_m, rising=True), ss)
    ms = _nearest(_crossings(jd, f_m, rising=False), sr)
    u1 = le["jd_u1"]
    return {"jd_sunset": ss, "jd_sunrise": sr,
            "me_us": (ss - mr) * US_PER_DAY, "na_us": (ms - sr) * US_PER_DAY,
            "u1_before_sunrise_us": (sr - u1) * US_PER_DAY if np.isfinite(u1) else np.full(len(lam), np.nan),
            "u1_in_night": (u1 > ss) & (u1 < sr) if np.isfinite(u1) else np.zeros(len(lam), bool)}


def lunar_contact_pa(jd_tt: float) -> float:
    """Positionswinkel (N über O, äquatorial) der Schattenmitte vom Mondmittelpunkt aus.

    In dieser Richtung liegt auf dem Mondrand der Berührungspunkt mit dem
    Kernschatten (geozentrisch; für U1 die Seite, auf der die Finsternis beginnt).
    """
    t = tt(np.array([jd_tt]))
    M = apparent_tod("moon", t)[:, 0]
    S = apparent_tod("sun", t)[:, 0]
    from .geometry import radec_from_vec
    ra1, d1 = (np.radians(v) for v in radec_from_vec(*M))
    ra2, d2 = (np.radians(v) for v in radec_from_vec(*(-S)))
    da = ra2 - ra1
    pa = np.degrees(np.arctan2(np.sin(da) * np.cos(d2),
                               np.cos(d1) * np.sin(d2) - np.sin(d1) * np.cos(d2) * np.cos(da)))
    return float(pa % 360.0)


def evaluate_event_d(rec: dict):
    """BM 34034 (= LBAT 1285) allein: totale Sonnenfinsternis und Mondfinsternis 14 d zuvor."""
    t_e = rec["jd_greatest"]
    row = {k: rec[k] for k in ("eclipse_id", "jd_conj", "jd_greatest", "gamma", "type", "jd_full_prev")}
    row["date_tt"] = format_jd(t_e)
    loc = local_circumstances(t_e, LAM)
    total = loc["total_day"]
    mag = loc["mag_max_day"]
    row["S1_any_dt"] = bool(total.any())
    row["max_mag_day_any_dt"] = float(np.max(mag))
    row["S1_windows_dt"] = _fmt_windows(_windows(total))
    us_c1 = loc["us_c1_after_sunrise"]
    c1c2 = loc["dur_c1_c2_us"]
    pa_c1 = loc["pa_moon_c1"]
    n = len(LAM)
    # ---- Mondfinsternis --------------------------------------------------
    jf = rec.get("jd_full_prev")
    le, six, vis = None, None, None
    gap_ok = False
    if jf is not None and np.isfinite(jf):
        le = lunar_eclipse(jf)
        gap_ok = LUNAR_GAP_DAYS[0] <= t_e - le["jd_mid"] <= LUNAR_GAP_DAYS[1]
        row["lunar_date_tt"] = format_jd(le["jd_mid"])
        row["lunar_gap_days"] = t_e - le["jd_mid"]
        row["lunar_umbral_mag"] = le["umbral_mag"]
        row["lunar_umbral_fingers"] = 12.0 * le["umbral_mag"]
        row["lunar_onset_us"] = (le["jd_mid"] - le["jd_u1"]) * US_PER_DAY if np.isfinite(le["jd_u1"]) else np.nan
        if gap_ok and le["umbral_mag"] > 0:
            vis = visibility_on_grid(le, LAM)["umbral_visible"]
            six = lunar_six_and_timing(le, LAM)
            row["lunar_pa_u1"] = lunar_contact_pa(le["jd_u1"])
    has_l = vis is not None
    if not has_l:
        vis = np.zeros(n, bool)
    if six is not None:
        u1_vis = visibility_on_grid({**le, "jd_u4": le["jd_u1"] + 1e-6}, LAM, step_min=1.0)["umbral_visible"]
    else:
        u1_vis = np.zeros(n, bool)
    masks, more = {}, {}
    for name, tol in TOL_D.items():
        s1 = total
        s3 = np.isfinite(us_c1) & (np.abs(us_c1 - 24.0) <= tol.us_tol)
        s4 = np.isfinite(c1c2) & (np.abs(c1c2 - 18.0) <= tol.us_tol)
        l1 = bool(has_l and tol.lmag_lo <= le["umbral_mag"] < tol.lmag_hi)
        l2 = u1_vis if tol.lunar_vis == "u1" else vis
        crit = {"S1": s1, "S3": s3, "S4": s4, "L1": np.full(n, l1), "L2": l2}
        j = np.ones(n, bool)
        for k, v in crit.items():
            j &= v
            row[f"CUM_{k}_{name}"] = bool(j.any())
        masks[name] = j
        for k in crit:
            rest = np.ones(n, bool)
            for k2, v2 in crit.items():
                if k2 != k:
                    rest &= v2
            row[f"LOO_{k}_{name}"] = bool(rest.any())
        for k, v in (("S1", s1), ("S3", s1 & s3), ("S4", s1 & s4), ("L2", s1 & l2)):
            row[f"{k}_{name}"] = bool(v.any())
        row[f"L1_{name}"] = l1
        row[f"J_{name}"] = bool(j.any())
        row[f"J_windows_dt_{name}"] = _fmt_windows(_windows(j))
        # Sensitivität: „ganz total“ unsicher → Größe ≥ 0.95, ohne S4
        row[f"J_mag095_{name}"] = bool(((mag >= 0.95) & s3 & l1 & l2).any())
        # ---- Zusatzkriterien --------------------------------------------
        sec = {"PA": (pa_c1 >= 180) & (pa_c1 < 270)}
        if six is not None:
            lp = 90.0 <= row["lunar_pa_u1"] < 180.0
            ld = abs(row["lunar_onset_us"] - 18.0) <= tol.us_tol
            ub = six["u1_before_sunrise_us"]
            sec.update({"LP": np.full(n, lp), "LD": np.full(n, ld),
                        "LT1": np.abs(ub - 30.0) <= tol.us_tol, "LT2": np.abs(ub - 60.0) <= tol.us_tol,
                        "ME1": np.abs(six["me_us"] - (7 + 2 / 3)) <= tol.me_tol,
                        "ME2": np.abs(six["me_us"] - (17 + 2 / 3)) <= tol.me_tol,
                        "NA": np.abs(six["na_us"] - 3.0) <= tol.na_tol})
        else:
            for k in ("LP", "LD", "LT1", "LT2", "ME1", "ME2", "NA"):
                sec[k] = np.zeros(n, bool)
        allsec = (sec["PA"] & sec["LP"] & sec["LD"] & (sec["LT1"] | sec["LT2"])
                  & (sec["ME1"] | sec["ME2"]) & sec["NA"])
        sec["SEC"] = allsec
        for k, v in sec.items():
            row[f"{k}_{name}"] = bool((j & v).any())
            more[f"J{k}_{name}"] = (name, j & v)
        row[f"J_SEC_windows_dt_{name}"] = _fmt_windows(_windows(j & allsec))
    # ---- Kennwerte im Zentrum des nominalen (sonst großzügigen) Fensters ---
    ref = masks["nominal"] if masks["nominal"].any() else masks["lenient"]
    if ref.any():
        a, b = max(_windows(ref), key=lambda w: w[1] - w[0])
        k = _nearest_lam_index(0.5 * (a + b))
        row["ref_dt_center"] = 0.5 * (a + b)
        row.update({"ref_mag": float(mag[k]), "ref_us_c1": float(us_c1[k]), "ref_c1_c2_us": float(c1c2[k]),
                    "ref_dur_tot_s": float(loc["dur_tot_s"][k]), "ref_pa_c1": float(pa_c1[k])})
        if six is not None:
            row.update({"ref_me_us": float(six["me_us"][k]), "ref_na_us": float(six["na_us"][k]),
                        "ref_u1_before_sunrise_us": float(six["u1_before_sunrise_us"][k])})
    mrows = _model_rows(rec, row, masks, {"total_day": total}, loc, t_e, more=more)
    return row, mrows


# ---------------------------------------------------------------------------
# Ereignis E: LBAT 1456 (= Hunger, ADART V Nr. 79)
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class TolE:
    name: str
    us_tol: float          # Zeitangaben in UŠ
    s1_mode: str           # "central" (total oder ringförmig), sonst Mindestgröße
    mag_min: float
    planet_mode: str       # "all" (C1, Max, C4), "max", "any"
    mx_tol: float          # Dauer der größten Phase 2 UŠ ± mx_tol
    pa_c4: tuple           # Positionswinkel am 4. Kontakt („nach Süd und Ost“)
    kur_tol: float         # KUR 17;30 ± kur_tol UŠ
    sirius_av: float       # Bogensicht für Sirius (Grad): größer ⇒ längere Unsichtbarkeit
    k_sigma: float


TOL_E = {
    "strict": TolE("strict", 4, "central", 0.0, "all", 0.5, (90.0, 180.0), 2.0, 7.0, 1.0),
    "nominal": TolE("nominal", 8, "mag", 0.95, "max", 1.0, (90.0, 180.0), 4.0, 8.5, 2.0),
    "lenient": TolE("lenient", 15, "mag", 0.90, "any", 1.5, (45.0, 225.0), 6.0, 10.0, 3.0),
}

PRIMARY_E = {
    "S1": "tiefe Finsternis bei Tag (streng: total oder ringförmig; nominal ≥ 0.95; großzügig ≥ 0.90)",
    "S3": "1. Kontakt 1,30 = 90 UŠ vor Sonnenuntergang (Z. 12')",
    "D": "Gesamtdauer C1 → C4 48 UŠ (Z. 10')",
    "PV": "Venus und Merkur während der Finsternis über dem Horizont (Z. 5')",
}
SECONDARY_E = {
    "SIR": "Sirius in seiner jährlichen Unsichtbarkeit (Z. 6'; ΔT-unabhängig)",
    "PM": "Mars während der Finsternis über dem Horizont (Z. 5', Lesung unsicher)",
    "O": "Anstieg C1 → größte Phase 23 UŠ (Z. 3')",
    "C": "Aufhellung größte Phase → C4 23 UŠ (Z. 9')",
    "MX": "größte (zentrale) Phase 2 UŠ ≈ 8 min (Z. 4')",
    "PA": "zuletzt im Südosten hell (Positionswinkel am 4. Kontakt; Z. 9'–10')",
    "KUR": "KUR (Mondaufgang → Sonnenaufgang) 17;30 UŠ am Morgen des Finsternistages oder davor (Z. 12')",
    "SEC": "alle Zusatzkriterien gemeinsam, gleiches ΔT",
}

#: Sirius, HIP 32349, Hipparcos New Reduction (van Leeuwen 2007): ICRS J1991.25,
#: Eigenbewegung in mas/a, Parallaxe in mas. Nicht in ``hip2_selected.tsv``
#: enthalten; Werte gerundet übernommen. Für die Sichtbarkeit (Gradgenauigkeit)
#: sind Abweichungen von Bogensekunden ohne Belang.
SIRIUS = {"ra_deg": 101.28715533, "dec_deg": -16.71611586, "pmra": -546.01, "pmdec": -1223.07, "plx": 379.21}


def _sirius():
    from skyfield.api import Star
    from .ephemeris import timescale
    s = SIRIUS
    return Star(ra_hours=s["ra_deg"] / 15.0, dec_degrees=s["dec_deg"], ra_mas_per_year=s["pmra"],
                dec_mas_per_year=s["pmdec"], parallax_mas=s["plx"], radial_km_per_s=0.0,
                epoch=timescale().J(1991.25), names=("Sirius",))


def sirius_visible(jd: float, av: float, n_steps: int = 288) -> tuple[bool, bool]:
    """(morgens sichtbar, abends sichtbar) nach dem Bogensicht-Modell, ΔT-unabhängig."""
    t = tt(np.array([jd]))
    sra, sdec, _ = apparent_radec(_sirius(), t)
    ura, udec, _ = apparent_radec("sun", t)
    lst = np.linspace(0.0, 360.0, n_steps, endpoint=False)
    a_star = altitude_from_radec(float(np.atleast_1d(sra)[0]), float(np.atleast_1d(sdec)[0]), lst)
    a_sun = altitude_from_radec(float(np.atleast_1d(ura)[0]), float(np.atleast_1d(udec)[0]), lst)
    ok = (a_star > PLANET_HORIZON_ALT) & (a_sun <= -av)
    ha = wrap180(lst - float(np.atleast_1d(sra)[0]))
    return bool((ok & (ha < 0)).any()), bool((ok & (ha >= 0)).any())


def kur_values(t_e: float, lam, step_min: float = 2.0) -> dict:
    """KUR = Sonnenaufgang − Mondaufgang (UŠ) am Morgen des Finsternistages und am Morgen davor.

    „Morgen des Finsternistages“ = letzter Sonnenaufgang vor der größten Phase.
    Mondaufgang: der dem jeweiligen Sonnenaufgang nächste Aufgang des Oberrands.
    """
    lam = np.asarray(lam, float)
    jd = t_e + np.arange(-1.9, 0.05 + 1e-9, step_min / 1440.0)
    t = tt(jd)
    th0 = gast0_deg(t)
    a_s, _ = _topo_alt(apparent_tod("sun", t), th0, lam)
    a_m, r_m = _topo_alt(apparent_tod("moon", t), th0, lam)
    sr_all = _crossings(jd, a_s - config.SUNRISE_ALT_DEG, rising=True)
    mr_all = _crossings(jd, a_m - (MOON_LIMB_REFRACTION - np.degrees(np.arcsin(R_MOON_KM / r_m))), rising=True)
    sr0 = _last_before(sr_all, t_e)
    sr1 = _last_before(sr_all, sr0[None, :] - 0.5)
    out = {}
    for key, sr in (("kur0_us", sr0), ("kur1_us", sr1)):
        mr = _nearest(mr_all, sr)
        out[key] = (sr - mr) * US_PER_DAY
    return out


def evaluate_event_e(rec: dict):
    """LBAT 1456: zentrale Sonnenfinsternis mit Venus, Merkur, (Mars) und Sirius."""
    t_e = rec["jd_greatest"]
    row = {k: rec[k] for k in ("eclipse_id", "jd_conj", "jd_greatest", "gamma", "type", "jd_full_prev")}
    row["date_tt"] = format_jd(t_e)
    loc = local_circumstances(t_e, LAM)
    mag = loc["mag_max_day"]
    day = loc["sun_alt_max"] > 0
    central = loc["total_day"] | loc["annular_day"]
    row["max_mag_day_any_dt"] = float(np.max(mag))
    row["central_any_dt"] = bool(central.any())
    row["S1_windows_dt_nominal"] = _fmt_windows(_windows(day & (mag >= 0.95)))
    n = len(LAM)
    us_set = loc["us_c1_before_sunset"]
    d14 = loc["dur_c1_c4_us"]
    onset = (loc["jd_max"] - loc["jd_c1"]) * US_PER_DAY
    clear = (loc["jd_c4"] - loc["jd_max"]) * US_PER_DAY
    dur_central_us = np.where(loc["total_day"], loc["dur_tot_s"], loc["dur_ann_s"]) / 240.0
    pa4 = loc["pa_moon_c4"]
    radec, g0 = _planet_radec(t_e, ("venus", "mercury", "mars"))
    times = {"c1": loc["jd_c1"], "max": loc["jd_max"], "c4": loc["jd_c4"]}
    alt = {pl: {k: _alt(radec[pl], g0, t_e, v, LAM) for k, v in times.items()} for pl in radec}
    kur = kur_values(t_e, LAM)
    masks, more = {}, {}
    for name, tol in TOL_E.items():
        s1 = (central if tol.s1_mode == "central" else (mag >= tol.mag_min)) & day
        s3 = np.isfinite(us_set) & (np.abs(us_set - 90.0) <= tol.us_tol)
        d = np.isfinite(d14) & (np.abs(d14 - 48.0) <= tol.us_tol)
        keys = {"all": ("c1", "max", "c4"), "max": ("max",), "any": ("c1", "max", "c4")}[tol.planet_mode]
        comb = np.any if tol.planet_mode == "any" else np.all
        pv = np.ones(n, bool)
        for pl in ("venus", "mercury"):
            pv &= comb([_up(alt[pl][k]) for k in keys], axis=0)
        pm = comb([_up(alt["mars"][k]) for k in keys], axis=0)
        crit = {"S1": s1, "S3": s3, "D": d, "PV": pv}
        j = np.ones(n, bool)
        for k, v in crit.items():
            j &= v
            row[f"CUM_{k}_{name}"] = bool(j.any())
        masks[name] = j
        for k in crit:
            rest = np.ones(n, bool)
            for k2, v2 in crit.items():
                if k2 != k:
                    rest &= v2
            row[f"LOO_{k}_{name}"] = bool(rest.any())
        for k, v in (("S1", s1), ("S3", s1 & s3), ("D", s1 & d), ("PV", s1 & pv)):
            row[f"{k}_{name}"] = bool(v.any())
        row[f"J_{name}"] = bool(j.any())
        row[f"J_windows_dt_{name}"] = _fmt_windows(_windows(j))
        # ---- Zusatzkriterien --------------------------------------------
        morning, evening = sirius_visible(t_e, tol.sirius_av)
        sir = not (morning or evening)
        row[f"sirius_visible_morning_{name}"], row[f"sirius_visible_evening_{name}"] = morning, evening
        lo, hi = tol.pa_c4
        sec = {"SIR": np.full(n, sir), "PM": pm,
               "O": np.abs(onset - 23.0) <= tol.us_tol, "C": np.abs(clear - 23.0) <= tol.us_tol,
               "MX": np.isfinite(dur_central_us) & (np.abs(dur_central_us - 2.0) <= tol.mx_tol),
               "PA": (pa4 >= lo) & (pa4 <= hi),
               "KUR": (np.abs(np.nan_to_num(kur["kur0_us"], nan=-99) - 17.5) <= tol.kur_tol)
                      | (np.abs(np.nan_to_num(kur["kur1_us"], nan=-99) - 17.5) <= tol.kur_tol)}
        allsec = np.ones(n, bool)
        for v in sec.values():
            allsec &= v
        sec["SEC"] = allsec
        for k, v in sec.items():
            row[f"{k}_{name}"] = bool((j & v).any())
            more[f"J{k}_{name}"] = (name, j & v)
        row[f"J_SEC_windows_dt_{name}"] = _fmt_windows(_windows(j & allsec))
    # ---- Kennwerte im Zentrum des nominalen (sonst großzügigen) Fensters ---
    ref = masks["nominal"] if masks["nominal"].any() else masks["lenient"]
    if ref.any():
        a, b = max(_windows(ref), key=lambda w: w[1] - w[0])
        k = _nearest_lam_index(0.5 * (a + b))
        row["ref_dt_center"] = 0.5 * (a + b)
        row.update({"ref_mag": float(mag[k]), "ref_total": bool(loc["total_day"][k]),
                    "ref_annular": bool(loc["annular_day"][k]),
                    "ref_us_c1_before_sunset": float(us_set[k]), "ref_dur_us": float(d14[k]),
                    "ref_onset_us": float(onset[k]), "ref_clear_us": float(clear[k]),
                    "ref_central_us": float(dur_central_us[k]), "ref_pa_c4": float(pa4[k]),
                    "ref_kur0_us": float(kur["kur0_us"][k]), "ref_kur1_us": float(kur["kur1_us"][k])})
        for pl in alt:
            row[f"alt_{pl}_max"] = float(alt[pl]["max"][k])
    mrows = _model_rows(rec, row, masks, {"central_day": central & day}, loc, t_e, more=more)
    return row, mrows


EVALUATORS = {"B_LBAT1438": evaluate_event_b, "C_SH1_313": evaluate_event_c, "D_BM34034": evaluate_event_d,
              "E_LBAT1456": evaluate_event_e}
