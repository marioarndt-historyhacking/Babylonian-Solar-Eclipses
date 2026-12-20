#!/usr/bin/env python
"""Blinde Suche für die weiteren Finsternisberichte (Ereignisse B und C).

Verwendet die globale Finsternisliste und die Mondphasen aus
``scripts/run_search.py`` (``results/global_solar_eclipses.csv``,
``results/lunar_phases.csv.gz``) und bewertet jede Finsternis mit
:mod:`bm45745.events`. Ausgabe: ``results/events/<Ereignis>/``.
Keine historischen Jahreszahlen im Code.

Aufruf::

    python scripts/run_events.py [--workers 8] [--event B_LBAT1438]
"""
from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from bm45745 import config  # noqa: E402


def _init():
    import warnings
    warnings.filterwarnings("ignore")
    from bm45745.ephemeris import ephemeris
    ephemeris()


def _run(args):
    ev, rec = args
    from bm45745.events import EVALUATORS
    try:
        return EVALUATORS[ev](rec)
    except Exception as exc:
        r = dict(rec)
        r["error"] = repr(exc)
        return r, []


def main(argv=None) -> int:
    from bm45745.events import EVALUATORS
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=mp.cpu_count())
    ap.add_argument("--event", choices=list(EVALUATORS), action="append")
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args(argv)
    g = pd.read_csv(config.RESULTS / "global_solar_eclipses.csv")
    ph = pd.read_csv(config.RESULTS / "lunar_phases.csv.gz")
    full = ph.jd_tt[ph.phase == 2].to_numpy()
    recs = []
    for r in g.itertuples():
        prev = full[(full > r.jd_greatest - 16.5) & (full < r.jd_greatest - 13.0)]
        recs.append({"eclipse_id": r.eclipse_id, "jd_conj": r.jd_conj, "jd_greatest": r.jd_greatest,
                     "gamma": r.gamma, "type": r.type,
                     "jd_full_prev": float(prev[-1]) if len(prev) else float("nan")})
    if a.limit:
        recs = recs[: a.limit]
    for ev in a.event or list(EVALUATORS):
        t0 = time.time()
        out = config.RESULTS / "events" / ev
        out.mkdir(parents=True, exist_ok=True)
        rows, mrows = [], []
        with mp.Pool(a.workers, initializer=_init) as pool:
            for i, (row, mr) in enumerate(pool.imap(_run, [(ev, r) for r in recs], chunksize=4)):
                rows.append(row)
                mrows.extend(mr)
                if (i + 1) % 1000 == 0:
                    print(f"  {ev}: {i + 1}/{len(recs)}  [{time.time() - t0:.0f} s]", flush=True)
        df = pd.DataFrame(rows).sort_values("jd_greatest")
        df.to_csv(out / "all_eclipses_criteria.csv", index=False, float_format="%.5f")
        pd.DataFrame(mrows).to_csv(out / "dt_model_evaluation.csv", index=False, float_format="%.3f")
        n_err = int(df["error"].notna().sum()) if "error" in df else 0
        meta = {"event": ev, "n_evaluated": len(df), "n_errors": n_err, "runtime_s": round(time.time() - t0, 1)}
        (out / "run_metadata.json").write_text(json.dumps(meta, indent=2))
        print(json.dumps(meta))
    return 0


if __name__ == "__main__":
    sys.exit(main())
