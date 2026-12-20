"""Sonnenfinsternisse: globale Suche und lokale Umstände in Babylon.

Verfahren
---------
1. Alle Neumonde (Konjunktion in scheinbarer ekliptikaler Länge) im
   Suchzeitraum werden mit ``skyfield.almanac.moon_phases`` auf DE441 bestimmt.
2. Für jeden Neumond wird die Schattenachse (Sonne → Mond) berechnet; deren
   kleinster Abstand vom Geozentrum in Erdradien ist γ (NASA-Konvention).
   |γ| < 1.6 ⇒ mögliche Finsternis.
3. Lokale Umstände werden *direkt* aus topozentrischen Vektoren berechnet
   (keine Bessel-Elemente): Abstand der Scheibenmitten, scheinbare Radien,
   Bedeckungsgrad (Magnitude), Totalität, Sonnenhöhe. Das geschieht für ein
   Zeitraster (1 min) und gleichzeitig für ein Raster effektiver Längen
   λ_eff am Breitenkreis von Babylon (siehe :mod:`bm45745.geometry`), was einer
   lückenlosen ΔT-Abtastung entspricht.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from . import config
from .ephemeris import apparent_ecliptic, apparent_tod, gast0_deg, timescale, tt
from .geometry import DEG, observer_constants, sunrise_hour_angle, wrap180

R_SUN_KM = config.AU_KM * np.tan(config.SUN_SEMIDIAMETER_1AU_ARCSEC / 3600.0 * DEG)
R_MOON_P_KM = config.K_MOON_PENUMBRAL * config.EARTH_A_KM
R_MOON_U_KM = config.K_MOON_UMBRAL * config.EARTH_A_KM


# ---------------------------------------------------------------------------
# Neumonde / Vollmonde
# ---------------------------------------------------------------------------
def lunar_phases(jd_start: float, jd_end: float):
    """Alle Mondphasen (TT) zwischen jd_start und jd_end.

    Rückgabe: (jd_tt, phase) mit phase 0 = Neumond, 2 = Vollmond.
    """
    from skyfield import almanac
    from .ephemeris import ephemeris
    ts = timescale()
    t, y = almanac.find_discrete(ts.tt_jd(jd_start), ts.tt_jd(jd_end),
                                 almanac.moon_phases(ephemeris()))
    return np.asarray(t.tt), np.asarray(y)


# ---------------------------------------------------------------------------
# Globale Größen
# ---------------------------------------------------------------------------
def shadow_axis(jd_tt):
    """γ (Erdradien, mit Vorzeichen Nord +) und Umbra-Radius an der Erdoberfläche.

    Rückgabe: dict mit gamma, umbra_radius_km (positiv: total, negativ:
    ringförmig; gemessen dort, wo die Achse die Erde trifft bzw. am
    Achsen-Lotfußpunkt, falls |γ| > 1).
    """
    t = tt(jd_tt)
    s = apparent_tod("sun", t)
    m = apparent_tod("moon", t)
    d = s - m                       # Mond → Sonne
    dist_sm = np.linalg.norm(d, axis=0)
    u = -d / dist_sm                # Achsenrichtung Sonne → Mond → Erde
    smul = -np.sum(m * u, axis=0)    # Achsenparameter des Lotfußpunkts
    p = m + smul * u                # Lotfußpunkt (km)
    pn = np.linalg.norm(p, axis=0)
    z = np.array([0.0, 0.0, 1.0])
    north = z[:, None] - (u * z[:, None]).sum(axis=0) * u
    sign = np.sign((p * north).sum(axis=0))
    gamma = sign * pn / config.EARTH_A_KM
    # Abstand Mond → Oberfläche entlang der Achse
    g = np.minimum(np.abs(gamma), 1.0)
    s_surf = smul - config.EARTH_A_KM * np.sqrt(1.0 - g ** 2)
    tan_f2 = (R_SUN_KM - R_MOON_U_KM) / dist_sm
    umbra = R_MOON_U_KM - s_surf * tan_f2
    return {"gamma": gamma, "umbra_radius_km": umbra}


@dataclass
class GlobalEclipse:
    jd_conj: float          # Neumond (Konjunktion in Länge), TT
    jd_greatest: float      # kleinster Achsenabstand, TT
    gamma: float
    umbra_radius_km: float
    moon_lat_deg: float

    @property
    def kind(self) -> str:
        """T, A oder P (H wird nicht separat erkannt; siehe Bericht)."""
        g = abs(self.gamma)
        if g > 1.0 + abs(self.umbra_radius_km) / config.EARTH_A_KM:
            return "P"
        if g > 0.9972:
            return "Tn" if self.umbra_radius_km > 0 else "An"
        return "T" if self.umbra_radius_km > 0 else "A"


def global_eclipse(jd_conj: float) -> GlobalEclipse:
    """Größte Finsternis um einen Neumond (Minimum von |γ|, Auflösung < 1 s)."""
    jd = jd_conj + np.arange(-180, 181) / 1440.0   # ±3 h, 1 min
    sa = shadow_axis(jd)
    i = int(np.argmin(np.abs(sa["gamma"])))
    i = min(max(i, 1), len(jd) - 2)
    jd2 = jd[i] + np.linspace(-1, 1, 2 * 60 + 1) / 1440.0    # ±1 min, 1 s
    sa2 = shadow_axis(jd2)
    j = int(np.argmin(np.abs(sa2["gamma"])))
    lon, lat, _ = apparent_ecliptic("moon", tt(jd_conj))
    return GlobalEclipse(jd_conj=float(jd_conj), jd_greatest=float(jd2[j]),
                         gamma=float(sa2["gamma"][j]),
                         umbra_radius_km=float(sa2["umbra_radius_km"][j]),
                         moon_lat_deg=float(lat))


# ---------------------------------------------------------------------------
# Lokale Umstände auf dem (Zeit × λ_eff)-Raster
# ---------------------------------------------------------------------------
def _crossing(tgrid, f, first: bool):
    """Erster/letzter Nulldurchgang (− → + bzw. + → −) von f entlang Achse 0.

    f: (N, L). Rückgabe: Zeitpunkte (L,) mit NaN, falls kein Durchgang.
    Linear interpoliert.
    """
    pos = f > 0
    n = f.shape[0]
    out = np.full(f.shape[1], np.nan)
    any_pos = pos.any(axis=0)
    if first:
        idx = np.argmax(pos, axis=0)               # erster positiver Index
        ok = any_pos & (idx > 0)
        i1 = idx[ok]; i0 = i1 - 1
    else:
        idx = n - 1 - np.argmax(pos[::-1], axis=0)  # letzter positiver Index
        ok = any_pos & (idx < n - 1)
        i0 = idx[ok]; i1 = i0 + 1
    cols = np.flatnonzero(ok)
    f0, f1 = f[i0, cols], f[i1, cols]
    frac = f0 / (f0 - f1)
    out[cols] = tgrid[i0] + frac * (tgrid[i1] - tgrid[i0])
    return out


def _interp_cols(tgrid, values, tq):
    """Wert von values(N, L) zu Zeitpunkten tq(L) (linear), NaN bleibt NaN."""
    out = np.full(values.shape[1], np.nan)
    ok = np.isfinite(tq)
    if not ok.any():
        return out
    cols = np.flatnonzero(ok)
    pos = np.interp(tq[cols], tgrid, np.arange(len(tgrid)))
    i0 = np.clip(np.floor(pos).astype(int), 0, len(tgrid) - 2)
    fr = pos - i0
    out[cols] = values[i0, cols] * (1 - fr) + values[i0 + 1, cols] * fr
    return out


def local_circumstances(jd_center: float, lam_grid, *, half_window_min: int = 270,
                        step_min: float = 1.0, lat_deg: float = config.BABYLON_LAT_DEG,
                        height_m: float = config.BABYLON_HEIGHT_M) -> dict:
    """Lokale Finsternisumstände für alle effektiven Längen ``lam_grid``.

    Zeitraster: jd_center ± half_window_min (TT), Schritt step_min.

    Rückgabe (alle Arrays Länge L = len(lam_grid); Zeiten als JD(TT)):
      mag_max_day   größte Magnitude (Anteil des Sonnendurchmessers) bei
                    Sonnenhöhe > −0.833°
      mag_max       größte Magnitude unabhängig von der Sonnenhöhe
      jd_max        Zeit der größten Phase (parabolisch verfeinert)
      sun_alt_max   Sonnenhöhe (geometrisch) zur größten Phase
      tot_margin_max  max(r_Mond,umbral − r_Sonne − Abstand) in Grad (> 0: total)
      total_day     Totalität bei Sonnenhöhe > 0°
      annular_day   Ringförmigkeit bei Sonnenhöhe > 0°
      jd_c1 … jd_c4 Kontakte (NaN, wenn nicht vorhanden/außerhalb Raster)
      us_c1_after_sunrise  Zeit von Sonnenaufgang bis 1. Kontakt in UŠ
                    (1 UŠ = 1° Stundenwinkel ≈ 4 min); negativ: vor Aufgang
      sun_alt_c1, sun_alt_c4
      dur_c1_c2_us, dur_c1_c4_us, dur_tot_s
      truncated     Finsternis reicht an den Rasterrand (Warnflag)
    """
    lam = np.asarray(lam_grid, dtype=float)
    offs = np.arange(-half_window_min, half_window_min + step_min / 2, step_min)
    jd = jd_center + offs / 1440.0
    t = tt(jd)
    S = apparent_tod("sun", t)           # (3, N)
    M = apparent_tod("moon", t)
    th0 = gast0_deg(t)                   # (N,)
    lst = (th0[:, None] + lam[None, :]) * DEG    # (N, L) rad
    rc, rs = observer_constants(lat_deg, height_m)
    cl, sl = np.cos(lst), np.sin(lst)
    ox, oy = rc * cl, rc * sl
    sx, sy, sz = S[0][:, None] - ox, S[1][:, None] - oy, (S[2] - rs)[:, None]
    mx, my, mz = M[0][:, None] - ox, M[1][:, None] - oy, (M[2] - rs)[:, None]
    ds = np.sqrt(sx * sx + sy * sy + sz * sz)
    dm = np.sqrt(mx * mx + my * my + mz * mz)
    dot = sx * mx + sy * my + sz * mz
    cx, cy, cz = sy * mz - sz * my, sz * mx - sx * mz, sx * my - sy * mx
    sep = np.arctan2(np.sqrt(cx * cx + cy * cy + cz * cz), dot)   # rad
    r_s = np.arcsin(R_SUN_KM / ds)
    r_mp = np.arcsin(R_MOON_P_KM / dm)
    r_mu = np.arcsin(R_MOON_U_KM / dm)
    mag = (r_s + r_mp - sep) / (2 * r_s)
    tot = (r_mu - r_s - sep) / DEG                # Grad, > 0 ⇒ total
    ann = (r_s - r_mu - sep) / DEG                # > 0 ⇒ ringförmig
    phi = lat_deg * DEG
    up_dot = (np.cos(phi) * (sx * cl + sy * sl) + np.sin(phi) * sz) / ds
    sun_alt = np.degrees(np.arcsin(np.clip(up_dot, -1, 1)))
    del sx, sy, sz, mx, my, mz, cx, cy, cz, dot, ox, oy

    day = sun_alt > config.SUNRISE_ALT_DEG
    mag_max = mag.max(axis=0)
    mag_day = np.where(day, mag, -np.inf).max(axis=0)
    imax = np.argmax(mag, axis=0)
    cols = np.arange(len(lam))
    # parabolische Verfeinerung des Maximums
    i0 = np.clip(imax, 1, len(jd) - 2)
    y0, y1, y2 = mag[i0 - 1, cols], mag[i0, cols], mag[i0 + 1, cols]
    den = (y0 - 2 * y1 + y2)
    shift = np.where(np.abs(den) > 1e-15, 0.5 * (y0 - y2) / den, 0.0)
    shift = np.clip(shift, -1, 1)
    jd_max = jd[i0] + shift * step_min / 1440.0
    sun_alt_max = sun_alt[i0, cols] + shift * 0.5 * (sun_alt[i0 + 1, cols] - sun_alt[i0 - 1, cols])
    # Totalitäts-Marge verfeinert (Totalität kann < 1 min dauern)
    t0, t1, t2 = tot[i0 - 1, cols], tot[i0, cols], tot[i0 + 1, cols]
    den_t = (t0 - 2 * t1 + t2)
    tot_ref = np.where(np.abs(den_t) > 1e-15, t1 - 0.125 * (t0 - t2) ** 2 / den_t, t1)
    tot_margin_max = np.maximum(tot.max(axis=0), tot_ref)
    a0, a1, a2 = ann[i0 - 1, cols], ann[i0, cols], ann[i0 + 1, cols]
    den_a = (a0 - 2 * a1 + a2)
    ann_ref = np.where(np.abs(den_a) > 1e-15, a1 - 0.125 * (a0 - a2) ** 2 / den_a, a1)
    ann_margin_max = np.maximum(ann.max(axis=0), ann_ref)
    total_day = (tot_margin_max > 0) & (sun_alt_max > 0)
    annular_day = (ann_margin_max > 0) & (sun_alt_max > 0)

    c1 = _crossing(jd, mag, first=True)
    c4 = _crossing(jd, mag, first=False)
    c2 = _crossing(jd, tot, first=True)
    c3 = _crossing(jd, tot, first=False)
    truncated = (mag[0] > 0) | (mag[-1] > 0)

    # Zeit seit Sonnenaufgang am 1. Kontakt (UŠ)
    ra_s = np.degrees(np.arctan2(S[1], S[0])) % 360.0
    dec_s = np.degrees(np.arctan2(S[2], np.hypot(S[0], S[1])))
    h0 = sunrise_hour_angle(dec_s, lat_deg)                    # (N,)
    ha = wrap180(th0[:, None] + lam[None, :] - ra_s[:, None])  # (N, L)
    us_since_rise = wrap180(ha + h0[:, None])
    us_c1 = _interp_cols(jd, us_since_rise, c1)
    # Zeit bis Sonnenuntergang am 1. Kontakt (UŠ): Tagbogen 2·H0 minus Zeit seit Aufgang
    us_c1_before_sunset = _interp_cols(jd, 2.0 * h0[:, None] - us_since_rise, c1)
    c2a = _crossing(jd, ann, first=True)
    c3a = _crossing(jd, ann, first=False)
    sun_alt_c1 = _interp_cols(jd, sun_alt, c1)
    sun_alt_c4 = _interp_cols(jd, sun_alt, c4)

    # Zusatzgrößen für Berichte mit Sonnenaufgang während der Finsternis und
    # Richtungsangaben (Positionswinkel des Mondes relativ zur Sonne, äquatorial,
    # von Nord über Ost gezählt).
    jd_sunrise = _crossing(jd, sun_alt - config.SUNRISE_ALT_DEG, first=True)
    mag_at_sunrise = _interp_cols(jd, mag, jd_sunrise)
    us_max = _interp_cols(jd, us_since_rise, jd_max)
    us_c4 = _interp_cols(jd, us_since_rise, c4)
    tx, ty, tz = S[0][:, None] - rc * cl, S[1][:, None] - rc * sl, (S[2] - rs)[:, None]
    ux, uy, uz = M[0][:, None] - rc * cl, M[1][:, None] - rc * sl, (M[2] - rs)[:, None]
    ra_ts, dec_ts = np.arctan2(ty, tx), np.arctan2(tz, np.hypot(tx, ty))
    ra_tm, dec_tm = np.arctan2(uy, ux), np.arctan2(uz, np.hypot(ux, uy))
    d_east = np.degrees(((ra_tm - ra_ts + np.pi) % (2 * np.pi) - np.pi) * np.cos(dec_ts))
    d_north = np.degrees(dec_tm - dec_ts)
    del tx, ty, tz, ux, uy, uz, ra_ts, dec_ts, ra_tm, dec_tm

    def pa_at(tq):
        e = _interp_cols(jd, d_east, tq)
        n = _interp_cols(jd, d_north, tq)
        return np.degrees(np.arctan2(e, n)) % 360.0

    day_frac_to_us = 360.0  # 1 Tag = 360 UŠ
    return {
        "lam": lam,
        "mag_max": mag_max, "mag_max_day": mag_day,
        "jd_max": jd_max, "sun_alt_max": sun_alt_max,
        "tot_margin_max": tot_margin_max, "ann_margin_max": ann_margin_max,
        "total_day": total_day, "annular_day": annular_day,
        "jd_c1": c1, "jd_c2": c2, "jd_c3": c3, "jd_c4": c4,
        "us_c1_after_sunrise": us_c1, "sun_alt_c1": sun_alt_c1, "sun_alt_c4": sun_alt_c4,
        "dur_c1_c2_us": (c2 - c1) * day_frac_to_us,
        "dur_c1_c4_us": (c4 - c1) * day_frac_to_us,
        "dur_tot_s": (c3 - c2) * 86400.0,
        "truncated": truncated,
        # Zusatzgrößen
        "jd_sunrise": jd_sunrise,
        "mag_at_sunrise": mag_at_sunrise,
        "sunrise_in_eclipse": np.isfinite(mag_at_sunrise) & (mag_at_sunrise > 0),
        "us_max_after_sunrise": us_max,
        "us_c4_after_sunrise": us_c4,
        "pa_moon_c1": pa_at(c1),
        "pa_moon_sunrise": pa_at(jd_sunrise),
        "pa_moon_max": pa_at(jd_max),
        "pa_moon_c4": pa_at(c4),
        "us_c1_before_sunset": us_c1_before_sunset,
        "dur_ann_s": (c3a - c2a) * 86400.0,
    }
