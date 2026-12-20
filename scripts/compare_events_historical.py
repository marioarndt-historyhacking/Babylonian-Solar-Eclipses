#!/usr/bin/env python
"""Abschließender Vergleich (nach der blinden Suche) für die Ereignisse B bis E.

* B (LBAT 1438): etablierte Datierung 14. März 190 v. Chr. (−189-03-14)
* C (SH1,313):   etablierte Datierung 30. Januar 281 v. Chr. (−280-01-30)
* D (BM 34034 allein): etablierte Datierung 15. April 136 v. Chr. (−135-04-15)
* E (LBAT 1456): Datierung nach Steele (2000) 30. Juni 10 v. Chr. (−9-06-30), bei Huber „date?“

Ausgabe: ``results/events/<Ereignis>/historical_comparison*.csv``.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from bm45745 import config  # noqa: E402
from bm45745.events import PRIMARY_B, PRIMARY_C, PRIMARY_D, PRIMARY_E  # noqa: E402
from bm45745.timeutil import calendar_to_jd  # noqa: E402

HYP = {"B_LBAT1438": ((-189, 3, 14), PRIMARY_B), "C_SH1_313": ((-280, 1, 30), PRIMARY_C),
       "D_BM34034": ((-135, 4, 15), PRIMARY_D),
       "E_LBAT1456": ((-9, 6, 30), PRIMARY_E)}


def main(argv=None) -> int:
    chosen = (argv if argv is not None else sys.argv[1:]) or list(HYP)
    for ev, ((y, m, dd), prim) in [(e, HYP[e]) for e in chosen]:
        d = config.RESULTS / "events" / ev
        df = pd.read_csv(d / "all_eclipses_criteria.csv")
        mo = pd.read_csv(d / "dt_model_evaluation.csv")
        jd = calendar_to_jd(y, m, dd + 0.5)
        i = (df.jd_greatest - jd).abs().idxmin()
        r = df.loc[i].copy()
        r["days_from_hypothesis"] = r.jd_greatest - jd
        for tol in ("strict", "nominal", "lenient"):
            r[f"n_eclipses_with_J_{tol}"] = int(df[f"J_{tol}"].sum())
            r[f"criteria_failing_alone_{tol}"] = ",".join(
                k for k in prim if r.get(f"{k}_{tol}", True) is False or r.get(f"{k}_{tol}", True) == 0)
        pd.DataFrame([r]).to_csv(d / "historical_comparison.csv", index=False, float_format="%.5f")
        mr = mo[mo.eclipse_id == r.eclipse_id]
        mr.to_csv(d / "historical_comparison_models.csv", index=False, float_format="%.3f")
        print(f"\n===== {ev}: Hypothese {y}-{m:02d}-{dd:02d} → {r.eclipse_id} {r.date_tt} "
              f"({r.days_from_hypothesis:+.2f} d) =====")
        with pd.option_context("display.max_rows", 400, "display.width", 200):
            print(r.to_string())
            print(mr.to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
