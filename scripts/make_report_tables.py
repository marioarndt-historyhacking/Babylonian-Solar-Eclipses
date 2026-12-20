#!/usr/bin/env python
"""Erzeugt Markdown-Tabellen aus den Ergebnis-CSVs (``results/report_tables.md``).

Damit stammen alle Zahlen im Bericht direkt aus den gerechneten Dateien.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from bm45745 import config  # noqa: E402
from bm45745.criteria import PRIMARY, SECONDARY, TOLERANCES  # noqa: E402
from bm45745.deltat import MODELS, low_drift_parameters, sigma_tidal  # noqa: E402

RES = config.RESULTS


def md(df: pd.DataFrame) -> str:
    cols = list(df.columns)
    lines = ["| " + " | ".join(map(str, cols)) + " |", "|" + "---|" * len(cols)]
    for _, r in df.iterrows():
        lines.append("| " + " | ".join("" if (isinstance(v, float) and np.isnan(v)) else str(v) for v in r) + " |")
    return "\n".join(lines)


def main() -> int:
    parts = []
    # Toleranzen
    t = pd.DataFrame([{**{"Satz": k}, **{f: getattr(v, f) for f in v.__dataclass_fields__ if f != "name"}}
                      for k, v in TOLERANCES.items()])
    parts.append("## Toleranzsätze\n\n" + md(t))
    parts.append("## Primärkriterien\n\n" + md(pd.DataFrame({"ID": list(PRIMARY), "Definition": list(PRIMARY.values())})))
    parts.append("## Zusatzkriterien\n\n" + md(pd.DataFrame({"ID": list(SECONDARY), "Definition": list(SECONDARY.values())})))

    # ΔT-Modellwerte
    p = low_drift_parameters()
    rows = []
    for y in (-1000, -500, 0, 500, 1000, 1500):
        r = {"Jahr": y}
        for m in MODELS.values():
            lo, hi = m.interval(y, 2.0)
            if m.kind == "tidal":
                r[m.name] = f"{float(m.value(y)):.0f} ± {float(sigma_tidal(y)):.0f}"
            else:
                r[m.name] = f"{float(lo):.0f} … {float(hi):.0f}"
        rows.append(r)
    parts.append("## ΔT-Modelle (Zentralwert ± 1σ bzw. Band) in s\n\n" + md(pd.DataFrame(rows)) +
                 f"\n\nLow-Drift-Parameter aus SMHZ2021 1700–2000: ΔT(1700) = {p['dt_1700']:.1f} s, "
                 f"Bereich {p['dt_min_1700_2000']:.1f} … {p['dt_max_1700_2000']:.1f} s, "
                 f"mittlere Rate {p['rate_mean']:.3f} s/a, maximale Rate {p['rate_max']:.3f} s/a.")

    uq = pd.read_csv(RES / "uniqueness_counts.csv")
    piv = uq.pivot_table(index="criterion", columns="tolerance", values=["n_single", "n_cumulative"], aggfunc="first")
    order = ["S1", "S3", "L1", "L2", "J", "P1", "P2", "P3", "P4", "ASTRO(L1,P1,P2,P3,P4)",
             "ASTRO_ohne_P3(L1,P1,P2,P4)", "ALLE_ohne_P3"]
    piv = piv.reindex(order)
    tab = pd.DataFrame({"Kriterium": order})
    for tol in ("strict", "nominal", "lenient"):
        tab[f"einzeln {tol}"] = piv[("n_single", tol)].values
        tab[f"kumulativ {tol}"] = piv[("n_cumulative", tol)].values
    parts.append("## Eindeutigkeit: Anzahl Finsternisse (von allen)\n\n" + md(tab))

    ms = pd.read_csv(RES / "model_summary.csv")
    ms = ms[["tolerance", "model", "n_total_babylon_in_dt_interval", "n_J_in_dt_interval",
             "n_J_and_astro_without_P3", "n_J_and_astro_with_P3", "ids_J_and_astro_without_P3",
             "ids_J_and_astro_with_P3"]]
    parts.append("## ΔT-Modelle: Treffer\n\n" + md(ms))

    fin = pd.read_csv(RES / "finalists.csv")
    cols = [c for c in ["group", "eclipse_id", "date_tt", "type", "gamma", "n_primary_strict", "n_primary_nominal",
                        "n_primary_lenient", "failed_strict", "failed_nominal", "failed_lenient",
                        "J_windows_dt_nominal", "mercury_alphaTau_min_abs_dlon", "venus_betaTau_min_sep",
                        "venus_station_offset_days", "saturn_deltaSco_min_sep_60d", "jupiter_elong", "mars_elong"]
            if c in fin]
    f2 = fin[cols].copy()
    for c in f2.columns:
        if f2[c].dtype.kind == "f":
            f2[c] = f2[c].round(2)
    parts.append("## Finalisten und knappste Kandidaten\n\n" + md(f2))

    hc = RES / "historical_comparison.csv"
    if hc.exists():
        h = pd.read_csv(hc)
        keep = ["hypothesis", "eclipse_id", "date_tt", "days_from_hypothesis_date", "type", "gamma",
                "n_primary_strict", "n_primary_nominal", "n_primary_lenient", "failed_strict", "failed_nominal",
                "failed_lenient", "rank_by_n_primary_nominal", "S1_windows_dt", "J_windows_dt_strict",
                "J_windows_dt_nominal", "J_windows_dt_lenient", "ref_us_c1", "ref_dur_c1_c2_us",
                "ref_dur_c1_c4_us", "ref_dur_total_s", "lunar_date_tt", "lunar_umbral_mag",
                "mercury_alphaTau_min_abs_dlon", "mercury_alphaTau_dlat_at_min", "mercury_alphaTau_day_offset_at_min",
                "venus_betaTau_min_sep", "venus_station_offset_days", "venus_station_type", "venus_elong",
                "saturn_deltaSco_min_sep_60d", "jupiter_elong", "mars_elong", "moon_alphaLib_dlon_at_mid",
                "moon_betaLib_dlat_when_conj", "S2_nominal", "S4_nominal", "X2_nominal", "X3_nominal",
                "P1B_nominal", "P1V_nominal", "P2E", "P5"]
        h = h[[k for k in keep if k in h]].T
        h.columns = [f"H{i + 1}" for i in range(h.shape[1])]
        h.insert(0, "Größe", h.index)
        parts.append("## Historischer Vergleich\n\n" + md(h.reset_index(drop=True)))
        hm = pd.read_csv(RES / "historical_comparison_models.csv")
        hm = hm[["hypothesis", "model", "dt_central", "sigma", "central_total_day", "central_mag", "central_us_c1",
                 "central_lunar_visible", "lo_nominal", "hi_nominal", "S1_in_interval_strict",
                 "S1_in_interval_nominal", "S1_in_interval_lenient", "J_in_interval_strict",
                 "J_in_interval_nominal", "J_in_interval_lenient"]].round(2)
        parts.append("## Historischer Vergleich – ΔT-Modelle\n\n" + md(hm))
    (RES / "report_tables.md").write_text("\n\n".join(parts) + "\n")
    print((RES / "report_tables.md").read_text()[:3000])
    return 0


if __name__ == "__main__":
    sys.exit(main())
