#!/usr/bin/env python
"""Abschließender Vergleich mit historischen Datierungen (erst NACH der blinden Suche).

Verglichen werden:

* die etablierte Datierung 15. April 136 v. Chr. (astronomisch −135-04-15,
  julianisch; Stephenson & Steele 2006, Sachs & Hunger),
* die von Hunnivári (2011) vorgeschlagene Alternative 21. April 125 n. Chr.

Für beide Daten wird die zugehörige Finsternis aus der blinden Ergebnisliste
gesucht und mit allen Einzelkriterien, ΔT-Fenstern und ΔT-Modellen
ausgegeben. Ausgabe: ``results/historical_comparison.csv`` und
``results/historical_comparison_models.csv``.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from bm45745 import config  # noqa: E402
from bm45745.timeutil import calendar_to_jd  # noqa: E402

HYPOTHESES = {
    "etabliert: 136 v. Chr. Apr 15 (−135-04-15)": (-135, 4, 15),
    "Alternative Hunnivári 2011: 125 n. Chr. Apr 21": (125, 4, 21),
}


def main() -> int:
    res = config.RESULTS
    df = pd.read_csv(res / "candidates_all.csv")
    models = pd.read_csv(res / "dt_model_evaluation.csv")
    rows, mrows = [], []
    for label, (y, m, d) in HYPOTHESES.items():
        jd = calendar_to_jd(y, m, d + 0.5)
        i = (df.jd_greatest - jd).abs().idxmin()
        r = df.loc[i].copy()
        r["hypothesis"] = label
        r["days_from_hypothesis_date"] = r.jd_greatest - jd
        for tol in ("strict", "nominal", "lenient"):
            rank = (df[f"n_primary_{tol}"] > r[f"n_primary_{tol}"]).sum() + 1
            r[f"rank_by_n_primary_{tol}"] = int(rank)
            r[f"n_eclipses_with_same_or_more_{tol}"] = int((df[f"n_primary_{tol}"] >= r[f"n_primary_{tol}"]).sum())
        rows.append(r)
        mr = models[models.eclipse_id == r.eclipse_id].copy()
        mr.insert(0, "hypothesis", label)
        mrows.append(mr)
    out = pd.DataFrame(rows)
    out.to_csv(res / "historical_comparison.csv", index=False, float_format="%.5f")
    pd.concat(mrows).to_csv(res / "historical_comparison_models.csv", index=False, float_format="%.3f")
    cols = ["hypothesis", "eclipse_id", "date_tt", "days_from_hypothesis_date", "type", "gamma",
            "n_primary_strict", "n_primary_nominal", "n_primary_lenient",
            "failed_strict", "failed_nominal", "failed_lenient",
            "rank_by_n_primary_nominal", "n_eclipses_with_same_or_more_nominal",
            "S1_windows_dt", "J_windows_dt_nominal"]
    with pd.option_context("display.width", 250, "display.max_columns", 50):
        print(out[cols].T.to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
