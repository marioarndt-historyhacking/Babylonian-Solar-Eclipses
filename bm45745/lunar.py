"""Mondfinsternisse und ihre Sichtbarkeit in Babylon.

Schattenradien (geozentrisch, Winkel am Mondort) nach der Danjon-Regel
(Erdradius um 1/85 vergrößert, mittlerer Erdradius 0.99834·a):

    ρ_u = 1.01176·0.99834·π_M + π_S − s_S      (Kernschatten)
    ρ_p = 1.01176·0.99834·π_M + π_S + s_S      (Halbschatten)

Umbrale Magnitude = (ρ_u + s_M − d)/(2 s_M), d = Abstand Mondmitte –
Schattenmitte (Gegenpunkt der scheinbaren Sonne).
"""
from __future__ import annotations

import numpy as np

from . import config
from .ephemeris import apparent_tod, gast0_deg, tt
from .geometry import DEG, observer_constants
from .solar import R_SUN_KM, _crossing

R_MOON_P_KM = config.K_MOON_PENUMBRAL * config.EARTH_A_KM


def shadow_geometry(jd_tt):
    t = tt(jd_tt)
    S = apparent_tod("sun", t)
    M = apparent_tod("moon", t)
    ds, dm = np.linalg.norm(S, axis=0), np.linalg.norm(M, axis=0)
    anti = -S / ds
    mu = M / dm
    d = np.arctan2(np.linalg.norm(np.cross(anti.T, mu.T), axis=1), (anti * mu).sum(axis=0))
    pi_m = np.arcsin(config.EARTH_A_KM / dm)
    pi_s = np.arcsin(config.EARTH_A_KM / ds)
    s_s = np.arcsin(R_SUN_KM / ds)
    s_m = np.arcsin(R_MOON_P_KM / dm)
    f = config.DANJON_ENLARGEMENT * config.EARTH_SHADOW_RADIUS_FACTOR
    rho_u = f * pi_m + pi_s - s_s
    rho_p = f * pi_m + pi_s + s_s
    return {"t": t, "S": S, "M": M, "d": d, "s_m": s_m, "rho_u": rho_u, "rho_p": rho_p}


def lunar_eclipse(jd_full: float, half_window_min: int = 300, step_min: float = 1.0) -> dict:
    """Geozentrische Umstände einer Mondfinsternis nahe ``jd_full`` (TT).

    Rückgabe: umbrale/penumbrale Magnitude, Zeitpunkt der Mitte und Kontakte
    P1, U1, U2, U3, U4, P4 (JD TT; NaN, falls nicht vorhanden), Dauer der
    Totalität (min).
    """
    jd = jd_full + np.arange(-half_window_min, half_window_min + step_min / 2, step_min) / 1440.0
    g = shadow_geometry(jd)
    d, s_m, ru, rp = g["d"], g["s_m"], g["rho_u"], g["rho_p"]
    umag = (ru + s_m - d) / (2 * s_m)
    pmag = (rp + s_m - d) / (2 * s_m)
    i = int(np.argmax(umag))
    i0 = min(max(i, 1), len(jd) - 2)
    y0, y1, y2 = umag[i0 - 1], umag[i0], umag[i0 + 1]
    den = y0 - 2 * y1 + y2
    sh = 0.5 * (y0 - y2) / den if abs(den) > 1e-15 else 0.0
    jd_mid = jd[i0] + sh * step_min / 1440.0
    umax = y1 - 0.125 * (y0 - y2) ** 2 / den if abs(den) > 1e-15 else y1

    def cross(f):
        a = _crossing(jd, f[:, None], first=True)[0]
        b = _crossing(jd, f[:, None], first=False)[0]
        return a, b

    p1, p4 = cross(rp + s_m - d)
    u1, u4 = cross(ru + s_m - d)
    u2, u3 = cross(ru - s_m - d)
    return {
        "jd_mid": float(jd_mid), "umbral_mag": float(umax), "penumbral_mag": float(pmag.max()),
        "jd_p1": p1, "jd_u1": u1, "jd_u2": u2, "jd_u3": u3, "jd_u4": u4, "jd_p4": p4,
        "dur_total_min": (u3 - u2) * 1440.0 if np.isfinite(u2) else 0.0,
        "dur_umbral_min": (u4 - u1) * 1440.0 if np.isfinite(u1) else 0.0,
        "dur_u3_u4_us": (u4 - u3) * 360.0 if np.isfinite(u3) else np.nan,
    }


def visibility_on_grid(le: dict, lam_grid, *, step_min: float = 2.0,
                       lat_deg: float = config.BABYLON_LAT_DEG,
                       height_m: float = config.BABYLON_HEIGHT_M,
                       moon_alt_min: float = -0.57, sun_alt_max: float = config.SUNRISE_ALT_DEG) -> dict:
    """Sichtbarkeit der *Kernschattenphase* für alle effektiven Längen.

    Sichtbar heißt: zu mindestens einem Zeitpunkt zwischen U1 und U4 ist die
    Mondmitte geometrisch-topozentrisch höher als ``moon_alt_min`` (−0.57° ≈
    scheinbarer Horizont nach Refraktion) und die Sonne ist untergegangen
    (Mitte < −0.833°).

    Rückgabe: ``umbral_visible`` (L,), ``visible_minutes`` (L,),
    ``moon_alt_mid`` (L,) – Mondhöhe zur Finsternismitte.
    """
    lam = np.asarray(lam_grid, dtype=float)
    out = {"umbral_visible": np.zeros(len(lam), bool), "visible_minutes": np.zeros(len(lam)),
           "moon_alt_mid": np.full(len(lam), np.nan)}
    if not np.isfinite(le["jd_u1"]):
        return out
    n = max(2, int(np.ceil((le["jd_u4"] - le["jd_u1"]) * 1440.0 / step_min)) + 1)
    jd = np.concatenate([np.linspace(le["jd_u1"], le["jd_u4"], n), [le["jd_mid"]]])
    t = tt(jd)
    S = apparent_tod("sun", t)
    M = apparent_tod("moon", t)
    th0 = gast0_deg(t)
    lst = (th0[:, None] + lam[None, :]) * DEG
    rc, rs = observer_constants(lat_deg, height_m)
    cl, sl = np.cos(lst), np.sin(lst)
    phi = lat_deg * DEG

    def alt(V):
        x, y, z = V[0][:, None] - rc * cl, V[1][:, None] - rc * sl, (V[2] - rs)[:, None]
        r = np.sqrt(x * x + y * y + z * z)
        u = (np.cos(phi) * (x * cl + y * sl) + np.sin(phi) * z) / r
        return np.degrees(np.arcsin(np.clip(u, -1, 1)))

    am, as_ = alt(M), alt(S)
    vis = (am > moon_alt_min) & (as_ < sun_alt_max)
    out["umbral_visible"] = vis[:-1].any(axis=0)
    out["visible_minutes"] = vis[:-1].sum(axis=0) * (le["jd_u4"] - le["jd_u1"]) * 1440.0 / max(n - 1, 1)
    out["moon_alt_mid"] = am[-1]
    return out
