#!/usr/bin/env python
"""Blinde Auswertung der Ereignisse B (LBAT 1438), C (SH1,313), D (BM 34034 allein) und E (LBAT 1456).

Ausgabe je Ereignis in ``results/events/<Ereignis>/``:
``uniqueness_cumulative.csv``, ``uniqueness_leave_one_out.csv``,
``model_summary.csv``, ``finalists.csv``; für D und E zusätzlich
``uniqueness_secondary.csv``. Keine historischen Jahreszahlen.

Aufruf: ``python scripts/analyze_events.py [Ereignis ...]`` (ohne Angabe: alle).
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from bm45745 import config  # noqa: E402
from bm45745.events import PRIMARY_B, PRIMARY_C, PRIMARY_D, PRIMARY_E, SECONDARY_D, SECONDARY_E  # noqa: E402

TOLS = ("strict", "nominal", "lenient")
EVENTS = {"B_LBAT1438": PRIMARY_B, "C_SH1_313": PRIMARY_C, "D_BM34034": PRIMARY_D, "E_LBAT1456": PRIMARY_E}
SECONDARY = {"D_BM34034": SECONDARY_D, "E_LBAT1456": SECONDARY_E}


def ids(mask, df, n=12):
    sel = df[mask]
    s = " ".join(f"{r.eclipse_id}({r.date_tt[:11]})" for r in sel.head(n).itertuples())
    return s + (" …" if len(sel) > n else "")


def main(argv=None) -> int:
    chosen = (argv if argv is not None else sys.argv[1:]) or list(EVENTS)
    for ev, prim in [(e, EVENTS[e]) for e in chosen]:
        d = config.RESULTS / "events" / ev
        df = pd.read_csv(d / "all_eclipses_criteria.csv")
        mo = pd.read_csv(d / "dt_model_evaluation.csv")
        print(f"\n===== {ev}: {len(df)} Finsternisse =====")
        if "error" in df and df["error"].notna().any():
            print("FEHLER:", int(df["error"].notna().sum()))
        # kumulativ (gemeinsames ΔT je Stufe)
        rows = []
        for tol in TOLS:
            for k in prim:
                c = f"CUM_{k}_{tol}"
                single = f"{k}_{tol}" if f"{k}_{tol}" in df else None
                rows.append({"tolerance": tol, "criterion": k, "description": prim[k],
                             "n_single_with_S1": int(df[single].sum()) if single else None,
                             "n_cumulative": int(df[c].sum()), "ids_if_few": ids(df[c].astype(bool), df)
                             if df[c].sum() <= 12 else ""})
        cu = pd.DataFrame(rows)
        cu.to_csv(d / "uniqueness_cumulative.csv", index=False)
        print(cu.drop(columns="description").to_string(index=False))
        # Leave-one-out
        rows = []
        for tol in TOLS:
            for k in prim:
                m = df[f"LOO_{k}_{tol}"].astype(bool)
                rows.append({"tolerance": tol, "dropped": k, "n_pass": int(m.sum()),
                             "ids": ids(m, df) if m.sum() <= 12 else ""})
        lo = pd.DataFrame(rows)
        lo.to_csv(d / "uniqueness_leave_one_out.csv", index=False)
        print(lo.to_string(index=False))
        # ΔT-Modelle
        rows = []
        for tol in TOLS:
            for m, g in mo.groupby("model"):
                sel = g[g[f"J_in_interval_{tol}"]]
                rows.append({"tolerance": tol, "model": m, "n_J_in_interval": len(sel),
                             "ids": " ".join(f"{r.eclipse_id}({r.date_tt[:11]})" for r in sel.itertuples())})
        ms = pd.DataFrame(rows)
        ms.to_csv(d / "model_summary.csv", index=False)
        print(ms.to_string(index=False))
        # Zusatzkriterien: J ∧ Zusatz, modellfrei und je ΔT-Modell
        if ev in SECONDARY:
            rows = []
            for tol in TOLS:
                rows.append({"tolerance": tol, "criterion": "J", "n_model_free": int(df[f"J_{tol}"].sum()),
                             **{f"n_{m}": int(g[f"J_in_interval_{tol}"].sum()) for m, g in mo.groupby("model")},
                             "ids_model_free": ids(df[f"J_{tol}"].astype(bool), df)})
                if "J_mag095_" + tol in df:
                    rows.append({"tolerance": tol, "criterion": "J_mag095 (statt total: Größe ≥ 0.95, ohne S4)",
                                 "n_model_free": int(df[f"J_mag095_{tol}"].sum()),
                                 "ids_model_free": ids(df[f"J_mag095_{tol}"].astype(bool), df)})
                for k in SECONDARY[ev]:
                    col = f"J{k}_{tol}_in_interval"
                    rows.append({"tolerance": tol, "criterion": f"J ∧ {k}", "description": SECONDARY[ev][k],
                                 "n_model_free": int(df[f"{k}_{tol}"].sum()),
                                 **({f"n_{m}": int(g[col].sum()) for m, g in mo.groupby("model")} if col in mo else {}),
                                 "ids_model_free": ids(df[f"{k}_{tol}"].astype(bool), df)})
            se = pd.DataFrame(rows)
            se.to_csv(d / "uniqueness_secondary.csv", index=False)
            print(se.drop(columns=[c for c in ("description",) if c in se]).to_string(index=False))
        # Finalisten: gemeinsames ΔT-Fenster bei großzügiger Toleranz
        fin = df[df["J_lenient"].astype(bool)].copy()
        for tol in TOLS:
            fin[f"dropped_to_pass_{tol}"] = fin.apply(
                lambda r: "–" if r[f"J_{tol}"] else ",".join(k for k in prim if r[f"LOO_{k}_{tol}"]) or "≥2", axis=1)
        fin.to_csv(d / "finalists.csv", index=False, float_format="%.4f")
        print(f"Finalisten (J großzügig): {len(fin)}")
        cols = ["eclipse_id", "date_tt", "type", "J_strict", "J_nominal", "J_lenient", "J_windows_dt_nominal",
                "J_windows_dt_lenient", "dropped_to_pass_strict", "dropped_to_pass_nominal"]
        print(fin[[c for c in cols if c in fin]].to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
