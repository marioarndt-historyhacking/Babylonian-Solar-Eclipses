#!/usr/bin/env python
"""Detailprüfung einzelner Kandidaten: Was müsste man annehmen, damit sie passen?

Für jede angegebene Finsternis (Standard: E03404 = +400-07-08,
E03610 = +484-01-14, zum Vergleich E02094) werden berechnet:

* Stellung von Mond, Merkur, Venus, Mars, Jupiter, Saturn zu **allen
  32 babylonischen Normalsternen**. Damit lässt sich prüfen, ob eine andere
  Lesung des Bezugssterns den Text retten könnte.
* Elongation, Sichtbarkeit (Bogensicht) und Höhe der Planeten während der
  Finsternis.
* Feines ΔT-Profil (10 s): ΔT-Fenster der Totalität, Zeit des 1. Kontakts
  nach Sonnenaufgang, Phasendauern; Überlappung mit allen ΔT-Modellen.

Liste der Normalsterne: übliche Zusammenstellung (Sachs 1974; Hunger & Pingree
1999), hier aus Sekundärkenntnis übernommen. HIP-Nummern über den VizieR-Katalog
IV/27A (Bayer-Kreuzindex), Astrometrie aus Hipparcos I/311.

Ausgabe: ``results/candidate_inspection_<ID>.csv`` (Planeten × Sterne) und
``results/candidate_inspection_summary.csv``.

Aufruf::

    python scripts/inspect_candidates.py [E03404 E03610 E02094]
"""
from __future__ import annotations

import sys
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from bm45745 import config  # noqa: E402
from bm45745.criteria import MERCURY_DAY_OFFSET, VENUS_DAY_OFFSET  # noqa: E402
from bm45745.deltat import MODELS  # noqa: E402
from bm45745.ephemeris import apparent_ecliptic, apparent_radec, gast0_deg, timescale, tt  # noqa: E402
from bm45745.geometry import altitude_from_radec, lambda_eff, wrap180  # noqa: E402
from bm45745.lunar import lunar_eclipse  # noqa: E402
from bm45745.planets import ARCUS_VISIONIS, elongation, stations, visible_by_arcus_visionis  # noqa: E402
from bm45745.solar import local_circumstances  # noqa: E402
from bm45745.timeutil import decimal_year, format_jd  # noqa: E402

NORMAL_STARS = {  # Name → HIP (IV/27A)
    "eta Psc": 7097, "beta Ari": 8903, "alpha Ari": 9884, "eta Tau": 17702, "alpha Tau": 21421,
    "beta Tau": 25428, "zeta Tau": 26451, "eta Gem": 29655, "mu Gem": 30343, "gamma Gem": 31681,
    "alpha Gem": 36850, "beta Gem": 37826, "eta Cnc": 41909, "theta Cnc": 41822, "gamma Cnc": 42806,
    "delta Cnc": 42911, "epsilon Leo": 47908, "alpha Leo": 49669, "rho Leo": 51624, "theta Leo": 54879,
    "beta Vir": 57757, "gamma Vir": 61941, "alpha Vir": 65474, "alpha2 Lib": 72622, "beta Lib": 74785,
    "delta Sco": 78401, "beta1 Sco": 78820, "alpha Sco": 80763, "theta Oph": 84970, "beta Cap": 100345,
    "gamma Cap": 106985, "delta Cap": 107556,
}
STAR_FILE = config.DATA / "catalogs" / "normal_stars_hip2.tsv"
VIZIER = ("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=I/311/hip2"
          "&-out=HIP,RArad,DErad,Plx,pmRA,pmDE,Hpmag&HIP={hips}")
CUBIT = 2.25  # nominaler Gradwert einer Elle (Bereich 2.0–2.5°)


def load_stars():
    from skyfield.api import Star
    if not STAR_FILE.exists():
        url = VIZIER.format(hips=",".join(str(h) for h in NORMAL_STARS.values()))
        STAR_FILE.write_bytes(urllib.request.urlopen(url, timeout=120).read())
    lines = [ln for ln in STAR_FILE.read_text().splitlines() if ln.strip() and not ln.startswith("#")]
    header = lines[0].split("\t")
    rec = {}
    for ln in lines[3:]:
        p = [x.strip() for x in ln.split("\t")]
        if len(p) == len(header) and p[0].isdigit():
            rec[int(p[0])] = dict(zip(header, map(float, p)))
    ep = timescale().J(1991.25)
    out = {}
    for name, hip in NORMAL_STARS.items():
        r = rec[hip]
        out[name] = Star(ra_hours=r["RArad"] / 15, dec_degrees=r["DErad"], ra_mas_per_year=r["pmRA"],
                         dec_mas_per_year=r["pmDE"], parallax_mas=r["Plx"], radial_km_per_s=0.0, epoch=ep)
    missing = set(NORMAL_STARS.values()) - set(rec)
    if missing:
        raise RuntimeError(f"HIP fehlen im Katalog: {missing}")
    return out


def star_table(body, jd, stars, label):
    """Δλ/Δβ des Körpers zu allen Normalsternen; bei mehreren Zeiten Minimum |Δλ|."""
    t = tt(np.atleast_1d(jd))
    bl, bb, _ = apparent_ecliptic(body, t)
    bl, bb = np.atleast_1d(bl), np.atleast_1d(bb)
    rows = []
    for name, st in stars.items():
        sl, sb, _ = apparent_ecliptic(st, t)
        dl = wrap180(bl - np.atleast_1d(sl))
        db = bb - np.atleast_1d(sb)
        i = int(np.argmin(np.abs(dl)))
        rows.append({"context": label, "body": body, "star": name, "jd": float(np.atleast_1d(jd)[i]),
                     "date_tt": format_jd(float(np.atleast_1d(jd)[i])),
                     "body_lon": float(bl[i]), "body_lat": float(bb[i]),
                     "dlon_deg": float(dl[i]), "dlat_deg": float(db[i]),
                     "dlon_cubits": float(dl[i] / CUBIT), "dlat_cubits": float(db[i] / CUBIT)})
    return sorted(rows, key=lambda r: abs(r["dlon_deg"]))


def inspect(eid: str, df: pd.DataFrame, stars) -> tuple[list, dict]:
    r = df.loc[eid]
    t_e = float(r.jd_greatest)
    rows = []
    summ = {"eclipse_id": eid, "date_tt": r.date_tt}
    # Planeten / Mond gegen Normalsterne
    jdm = t_e + MERCURY_DAY_OFFSET + np.arange(-1.5, 1.501, 0.25)
    rows += star_table("mercury", jdm, stars, "Merkur, Abend ~3.5 d vorher (±1.5 d)")
    rows += star_table("venus", t_e + VENUS_DAY_OFFSET, stars, "Venus, Nacht des 29.")
    for pl in ("saturn", "jupiter", "mars"):
        rows += star_table(pl, t_e, stars, f"{pl.capitalize()} am Finsternistag")
    le = lunar_eclipse(float(r.jd_full_prev))
    rows += star_table("moon", le["jd_mid"], stars, "Mond zur Mitte der Mondfinsternis")
    summ["lunar_mid"] = format_jd(le["jd_mid"])
    summ["lunar_umbral_mag"] = round(le["umbral_mag"], 3)
    summ["lunar_umbral_duration_min"] = round(le["dur_umbral_min"], 1)
    summ["lunar_gap_days"] = round(t_e - le["jd_mid"], 2)
    # Elongation, Sichtbarkeit
    for pl in ("mercury", "venus", "mars", "jupiter", "saturn"):
        jd = t_e + (MERCURY_DAY_OFFSET if pl == "mercury" else 0.0)
        m, e = visible_by_arcus_visionis(pl, jd)
        summ[f"{pl}_elong"] = round(float(elongation(pl, jd)), 1)
        summ[f"{pl}_visible(AV={ARCUS_VISIONIS[pl]})"] = ("morgens " if m else "") + ("abends" if e else "") or "unsichtbar"
    st = stations("venus", t_e, 60.0)
    summ["venus_stations_±60d"] = "; ".join(f"{s[1]} {s[0] - t_e:+.1f} d" for s in st) or "keiner"
    # ΔT-Profil
    y = float(decimal_year(t_e))
    dts = np.arange(-4000.0, 66000.0, 10.0)
    loc = local_circumstances(t_e, lambda_eff(dts))
    tot = loc["total_day"]
    win = []
    if tot.any():
        idx = np.flatnonzero(np.diff(np.concatenate([[0], tot.astype(int), [0]])))
        for a, b in zip(idx[0::2], idx[1::2]):
            sl = slice(a, b)
            win.append(f"ΔT {dts[a]:.0f}..{dts[b - 1]:.0f} s: 1. Kontakt "
                       f"{np.nanmin(loc['us_c1_after_sunrise'][sl]):.1f}..{np.nanmax(loc['us_c1_after_sunrise'][sl]):.1f} UŠ, "
                       f"C1→C2 {np.nanmin(loc['dur_c1_c2_us'][sl]):.1f}..{np.nanmax(loc['dur_c1_c2_us'][sl]):.1f} UŠ, "
                       f"C1→C4 {np.nanmin(loc['dur_c1_c4_us'][sl]):.1f}..{np.nanmax(loc['dur_c1_c4_us'][sl]):.1f} UŠ")
    summ["total_windows"] = " | ".join(win)
    for m in MODELS.values():
        c = float(np.asarray(m.value(y)))
        lo, hi = (float(np.asarray(v)) for v in m.interval(y, 2.0))
        k = int(np.argmin(np.abs(dts - c)))
        summ[f"{m.name}"] = (f"{c:.0f} s [{lo:.0f}..{hi:.0f}]: Mag {loc['mag_max_day'][k]:.3f}, "
                             f"1. Kontakt {loc['us_c1_after_sunrise'][k]:.1f} UŠ")
    # Höhen der Planeten zur Finsternismitte, im Zentrum des ERSTEN Totalitätsfensters
    # (kleinstes ΔT; der zweite Zweig ΔT ≈ 60 000 s ist physikalisch irrelevant)
    if tot.any():
        idx = np.flatnonzero(np.diff(np.concatenate([[0], tot.astype(int), [0]])))
        k = int((idx[0] + idx[1] - 1) // 2)
        t = tt(np.array([loc["jd_max"][k]]))
        lst = gast0_deg(t) + lambda_eff(dts[k])
        summ["alt_reference_dt_s"] = float(dts[k])
        for pl in ("venus", "mercury", "jupiter", "mars", "saturn"):
            ra, dec, _ = apparent_radec(pl, t)
            summ[f"alt_{pl}_during_eclipse"] = round(float(altitude_from_radec(ra, dec, lst)[0]), 1)
    return rows, summ


def main(argv=None) -> int:
    ids = (argv if argv is not None else sys.argv[1:]) or ["E03404", "E03610", "E02094"]
    df = pd.read_csv(config.RESULTS / "candidates_all.csv").set_index("eclipse_id")
    stars = load_stars()
    summaries = []
    for eid in ids:
        rows, summ = inspect(eid, df, stars)
        pd.DataFrame(rows).to_csv(config.RESULTS / f"candidate_inspection_{eid}.csv", index=False,
                                  float_format="%.3f")
        summaries.append(summ)
        print(f"\n=== {eid} {summ['date_tt']} ===")
        for k, v in summ.items():
            print(f"  {k}: {v}")
        rr = pd.DataFrame(rows)
        for ctx, g in rr.groupby("context", sort=False):
            near = g.head(3)
            print(f"  {ctx}: " + "; ".join(
                f"{s.star} Δλ {s.dlon_deg:+.1f}° Δβ {s.dlat_deg:+.1f}° ({s.date_tt[:11]})" for s in near.itertuples()))
    pd.DataFrame(summaries).to_csv(config.RESULTS / "candidate_inspection_summary.csv", index=False)
    return 0


if __name__ == "__main__":
    sys.exit(main())
