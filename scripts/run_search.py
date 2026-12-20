#!/usr/bin/env python
"""Ergebnisoffene Suche: alle Sonnenfinsternisse −1000 … +2000 gegen alle Kriterien.

Schritte
--------
1. Mondphasen (DE441) im Gesamtzeitraum.
2. Neumonde mit |β_Mond| < 1.6° → globale Finsternisgeometrie (γ, Typ).
3. Für jede Finsternis mit |γ| < 1.6: lokale Umstände in Babylon für alle
   ΔT (λ_eff-Raster 0.25°), vorangehende Mondfinsternis, Planetenkriterien,
   ΔT-Modelle.
4. Ausgabe nach ``results/``.

In diesem Skript (und im Paket) kommen **keine historischen Jahreszahlen**
vor. Der Vergleich mit der etablierten Datierung erfolgt erst in
``scripts/compare_historical.py``.

Aufruf::

    python scripts/run_search.py [--workers 8] [--limit N]
"""
from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import platform
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from bm45745 import config  # noqa: E402
from bm45745.timeutil import calendar_to_jd, format_jd  # noqa: E402


def _init_worker():
    import warnings
    warnings.filterwarnings("ignore")
    from bm45745.ephemeris import ephemeris
    ephemeris()


def _global(jd_conj):
    from bm45745.solar import global_eclipse
    g = global_eclipse(jd_conj)
    return {"jd_conj": g.jd_conj, "jd_greatest": g.jd_greatest, "gamma": g.gamma,
            "umbra_radius_km": g.umbra_radius_km, "moon_lat_deg": g.moon_lat_deg, "type": g.kind}


def _evaluate(rec):
    from bm45745.pipeline import evaluate_eclipse
    try:
        return evaluate_eclipse(rec)
    except Exception as exc:  # Fehler protokollieren, nicht verschweigen
        r = dict(rec)
        r["error"] = repr(exc)
        return r, []


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=max(1, mp.cpu_count()))
    ap.add_argument("--limit", type=int, default=0, help="nur die ersten N Finsternisse (Test)")
    ap.add_argument("--out", default=str(config.RESULTS))
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    from bm45745.ephemeris import apparent_ecliptic, tt
    from bm45745.solar import lunar_phases

    jd_start = calendar_to_jd(config.YEAR_START, 1, 1)
    jd_end = calendar_to_jd(config.YEAR_END + 1, 1, 1)
    print(f"Suchzeitraum JD {jd_start} … {jd_end} ({format_jd(jd_start, False)} … {format_jd(jd_end, False)})")

    # 1. Mondphasen -----------------------------------------------------------
    jd_ph, ph = lunar_phases(jd_start - 20.0, jd_end + 1.0)
    phases = pd.DataFrame({"jd_tt": jd_ph, "phase": ph})
    phases.to_csv(out / "lunar_phases.csv.gz", index=False, float_format="%.6f")
    new = jd_ph[(ph == 0) & (jd_ph >= jd_start) & (jd_ph < jd_end)]
    full = jd_ph[ph == 2]
    print(f"Neumonde: {len(new)}, Vollmonde: {len(full)}  [{time.time() - t0:.0f} s]")

    # 2. Vorauswahl und globale Geometrie ------------------------------------
    _, beta, _ = apparent_ecliptic("moon", tt(new))
    cand = new[np.abs(beta) < 1.6]
    print(f"Neumonde mit |β| < 1.6°: {len(cand)}")
    with mp.Pool(a.workers, initializer=_init_worker) as pool:
        glob = pool.map(_global, list(cand), chunksize=32)
    g = pd.DataFrame(glob)
    g = g[np.abs(g["gamma"]) < 1.6].sort_values("jd_greatest").reset_index(drop=True)
    g.insert(0, "eclipse_id", [f"E{i:05d}" for i in range(len(g))])
    g["date_tt"] = [format_jd(j) for j in g["jd_greatest"]]
    g.to_csv(out / "global_solar_eclipses.csv", index=False, float_format="%.6f")
    print(f"Globale Sonnenfinsternisse (|γ|<1.6): {len(g)}  "
          f"T={sum(g.type.str.startswith('T'))} A={sum(g.type.str.startswith('A'))} P={sum(g.type=='P')}"
          f"  [{time.time() - t0:.0f} s]")

    # 3. Bewertung -------------------------------------------------------------
    recs = []
    for r in g.itertuples():
        prev = full[(full > r.jd_greatest - 16.5) & (full < r.jd_greatest - 13.0)]
        recs.append({"eclipse_id": r.eclipse_id, "jd_conj": r.jd_conj, "jd_greatest": r.jd_greatest,
                     "gamma": r.gamma, "type": r.type,
                     "jd_full_prev": float(prev[-1]) if len(prev) else float("nan")})
    if a.limit:
        recs = recs[: a.limit]
    rows, mrows = [], []
    with mp.Pool(a.workers, initializer=_init_worker) as pool:
        for i, (row, mr) in enumerate(pool.imap(_evaluate, recs, chunksize=4)):
            rows.append(row)
            mrows.extend(mr)
            if (i + 1) % 500 == 0:
                print(f"  {i + 1}/{len(recs)} bewertet  [{time.time() - t0:.0f} s]", flush=True)
    res = pd.DataFrame(rows).sort_values("jd_greatest")
    res.to_csv(out / "all_eclipses_criteria.csv", index=False, float_format="%.5f")
    pd.DataFrame(mrows).to_csv(out / "dt_model_evaluation.csv", index=False, float_format="%.3f")
    n_err = int(res["error"].notna().sum()) if "error" in res else 0
    meta = {
        "runtime_s": round(time.time() - t0, 1),
        "n_new_moons": int(len(new)), "n_eclipses": int(len(g)), "n_evaluated": int(len(res)),
        "n_errors": n_err, "python": platform.python_version(), "platform": platform.platform(),
    }
    import skyfield, jplephem, numpy, scipy
    meta.update({"skyfield": skyfield.__version__, "jplephem": jplephem.__version__,
                 "numpy": numpy.__version__, "pandas": pd.__version__, "scipy": scipy.__version__})
    (out / "run_metadata.json").write_text(json.dumps(meta, indent=2))
    print(json.dumps(meta, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
