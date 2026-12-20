#!/usr/bin/env python
"""Gemeinsame Verschiebungen der drei Sonnenfinsternis-Datierungen (nach der blinden Suche).

Frage: Gibt es eine ganze Zahl N von Lunationen, sodass für alle drei Berichte
die Sonnenfinsternis bei „etablierte Datierung + N“ die Kriterien erfüllt?
Eine starre Umdatierung der seleukidischen Chronologie verschöbe alle drei
Ereignisse um dasselbe N.

Berichte und etablierte Datierungen:

* 136 v. Chr. (−135-04-15, E02094) – zweifach ausgewertet:
  A = BM 45745 + BM 34034 (Hauptanalyse, mit Planetenangaben),
  D = BM 34034 allein
* B = LBAT 1438, 190 v. Chr. (−189-03-14, E01959)
* C = SH1,313,  281 v. Chr. (−280-01-30, E01749)

Bewertung je Finsternis und Toleranz (modellfrei), ``nf`` = verfehlte Kriterien:

* A: Zahl der verfehlten Primärkriterien S1, S3, L1, L2, J, P1, P2, P4
  (P3 bleibt wie in der Hauptanalyse außen vor, Textbasis nicht verifiziert)
* B, C, D: 0 = gemeinsames ΔT-Fenster für alle Primärkriterien (J),
  1 = nach Weglassen eines Kriteriums (LOO), 2 = mindestens zwei
* Rang = 1 + Zahl der Finsternisse mit weniger verfehlten Kriterien

Dazu je Toleranz die ΔT-Modelle, in deren Intervall J liegt (bei A zusätzlich
mit erfüllten Planetenkriterien), und die modellfreien ΔT-Fenster.

Ausgabe in ``results/common_shifts/``:

* ``common_shifts_all.csv`` – jede Verschiebung N, bei der in A/D, B und C
  eine Sonnenfinsternis liegt, mit Bewertung, Rang, ΔT-Fenster und Modellen
* ``common_shifts_summary.csv`` – Verteilung der Fehlersumme je Kombination
* ``common_shifts_best.csv`` – alle N mit Fehlersumme ≤ 1 (D+B+C) bzw. ≤ 2 (A+B+C)
* ``common_shifts_loose.csv`` – lockere Variante: Verschiebung in Jahren,
  Abweichung zwischen den Berichten ≤ 1 Jahr, nur J-Kandidaten
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from bm45745 import config  # noqa: E402
from bm45745.events import PRIMARY_B, PRIMARY_C, PRIMARY_D  # noqa: E402

SYNODIC = 29.530588853
TOLS = ("strict", "nominal", "lenient")
OUT = config.RESULTS / "common_shifts"


def _models(df: pd.DataFrame, mo: pd.DataFrame, tol: str) -> pd.Series:
    ok = mo[mo[f"J_in_interval_{tol}"].astype(bool)]
    ok = ok[ok.eclipse_id.isin(df.eclipse_id[df[f"astro_{tol}"]])]
    names = ok.groupby("eclipse_id").model.apply(lambda s: ",".join(sorted(s)))
    return df.eclipse_id.map(names).fillna("")


def load_main() -> pd.DataFrame:
    df = pd.read_csv(config.RESULTS / "all_eclipses_criteria.csv", low_memory=False)
    mo = pd.read_csv(config.RESULTS / "dt_model_evaluation.csv")
    for t in TOLS:
        f = pd.DataFrame({"S1": df.S1, "S3": df[f"S1S3_{t}"], "L1": df.L1, "L2": df.L2_any_dt,
                          "J": df[f"J_{t}"], "P1": df[f"P1_{t}"], "P2": df[f"P2_{t}"],
                          "P4": df[f"P4_{t}"]}).astype(bool)
        df[f"nf_{t}"] = (~f).sum(axis=1)
        df[f"astro_{t}"] = f[["P1", "P2", "P4"]].all(axis=1)
    for t in TOLS:
        df[f"models_{t}"] = _models(df, mo, t)
    return df


def load_event(ev: str, prim: dict) -> pd.DataFrame:
    d = config.RESULTS / "events" / ev
    df = pd.read_csv(d / "all_eclipses_criteria.csv", low_memory=False)
    mo = pd.read_csv(d / "dt_model_evaluation.csv")
    for t in TOLS:
        loo = df[[f"LOO_{k}_{t}" for k in prim]].astype(bool).any(axis=1)
        df[f"nf_{t}"] = np.where(df[f"J_{t}"].astype(bool), 0, np.where(loo, 1, 2))
        df[f"astro_{t}"] = True
    for t in TOLS:
        df[f"models_{t}"] = _models(df, mo, t)
    return df


def prepare(df: pd.DataFrame, conv_id: str) -> pd.DataFrame:
    jd0 = df.loc[df.eclipse_id == conv_id, "jd_greatest"].iloc[0]
    df = df.copy()
    df["N"] = np.rint((df.jd_greatest - jd0) / SYNODIC).astype(int)
    df["years"] = (df.jd_greatest - jd0) / 365.25
    for t in TOLS:
        s = df[f"nf_{t}"].to_numpy()
        df[f"rank_{t}"] = np.searchsorted(np.sort(s), s, side="left") + 1
    keep = ["N", "years", "eclipse_id", "date_tt"] + [f"{p}_{t}" for t in TOLS for p in
                                                      ("nf", "rank", "models")] + \
           [f"J_windows_dt_{t}" for t in TOLS]
    return df[keep].set_index("N")


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    ev = {"A": prepare(load_main(), "E02094"),
          "D": prepare(load_event("D_BM34034", PRIMARY_D), "E02094"),
          "B": prepare(load_event("B_LBAT1438", PRIMARY_B), "E01959"),
          "C": prepare(load_event("C_SH1_313", PRIMARY_C), "E01749")}
    for k, T in ev.items():
        print(f"{k}: {len(T)} Finsternisse, J-Kandidaten s/n/l = "
              + "/".join(str(int((T[f'nf_{t}'] == 0).sum())) for t in TOLS))

    common = sorted(set(ev["B"].index) & set(ev["C"].index) & (set(ev["A"].index) | set(ev["D"].index)))
    rows = []
    for N in common:
        r = {"N": N}
        for k, T in ev.items():
            if N not in T.index:
                continue
            x = T.loc[N]
            r.setdefault("years", round(float(x.years), 2))
            r[f"{k}_eclipse_id"] = x.eclipse_id
            r[f"{k}_date_tt"] = x.date_tt
            for t in TOLS:
                r[f"{k}_nf_{t}"] = int(x[f"nf_{t}"])
                r[f"{k}_rank_{t}"] = int(x[f"rank_{t}"])
                r[f"{k}_models_{t}"] = x[f"models_{t}"]
                r[f"{k}_J_windows_dt_{t}"] = x[f"J_windows_dt_{t}"]
        rows.append(r)
    al = pd.DataFrame(rows)
    for t in TOLS:
        for combo in ("A", "D"):
            al[f"sum_{combo}BC_{t}"] = al[f"{combo}_nf_{t}"] + al[f"B_nf_{t}"] + al[f"C_nf_{t}"]
    al.to_csv(OUT / "common_shifts_all.csv", index=False)
    print(f"Verschiebungen mit Sonnenfinsternis in allen drei Berichten: {len(al)}")

    srows = []
    for t in TOLS:
        for combo in ("A", "D"):
            s = al[f"sum_{combo}BC_{t}"].dropna().astype(int)
            vc = s.value_counts().sort_index()
            srows.append({"tolerance": t, "combination": f"{combo}+B+C",
                          **{f"n_sum_{v}": int(c) for v, c in vc.items()},
                          "N_sum_0": " ".join(map(str, al.N[s.index][s == 0])),
                          "N_sum_1": " ".join(map(str, al.N[s.index][s == 1]))})
    summ = pd.DataFrame(srows)
    summ.to_csv(OUT / "common_shifts_summary.csv", index=False)
    print(summ[["tolerance", "combination", "N_sum_0", "N_sum_1"]].to_string(index=False))

    best = al[(al[[f"sum_DBC_{t}" for t in TOLS]].min(axis=1) <= 1)
              | (al[[f"sum_ABC_{t}" for t in TOLS]].min(axis=1) <= 2)]
    best.to_csv(OUT / "common_shifts_best.csv", index=False)
    cols = ["N", "years", "A_date_tt", "B_date_tt", "C_date_tt"] + \
           [f"{k}_nf_lenient" for k in "ADBC"] + [f"{k}_J_windows_dt_lenient" for k in "DBC"]
    print(best[cols].to_string(index=False))

    lrows = []
    for t in TOLS:
        for combo in ("A", "D"):
            a, b, c = (ev[k][ev[k][f"nf_{t}"] == 0] for k in (combo, "B", "C"))
            for ra in a.itertuples():
                for rb in b[(b.years - ra.years).abs() <= 1].itertuples():
                    for rc in c[(c.years - ra.years).abs() <= 1].itertuples():
                        lrows.append({"tolerance": t, "combination": f"{combo}+B+C",
                                      "first_date_tt": ra.date_tt, "first_years": round(ra.years, 2),
                                      "B_date_tt": rb.date_tt, "B_years": round(rb.years, 2),
                                      "C_date_tt": rc.date_tt, "C_years": round(rc.years, 2)})
    loose = pd.DataFrame(lrows)
    loose.to_csv(OUT / "common_shifts_loose.csv", index=False)
    print(f"Lockere Variante (±1 Jahr, nur J-Kandidaten): {len(loose)} Tripel")
    print(loose.to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
