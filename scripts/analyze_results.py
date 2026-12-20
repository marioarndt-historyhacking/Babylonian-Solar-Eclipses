#!/usr/bin/env python
"""Blinde Auswertung der Suchergebnisse (ohne historische Jahreszahlen).

Erzeugt in ``results/``:

* ``candidates_all.csv``         – jede Finsternis mit Einzelkriterien und
                                   Ablehnungsgründen (nominale Toleranz)
* ``candidates_total_babylon.csv`` – nur Finsternisse, die für irgendein ΔT in
                                   Babylon total sein können (S1)
* ``uniqueness_counts.csv``      – Anzahl der Finsternisse, die Kriterien
                                   einzeln/kumulativ erfüllen, je Toleranz
* ``model_summary.csv``          – je ΔT-Modell und Toleranz: wie viele
                                   Finsternisse alle Kriterien erfüllen
* ``finalists.csv``              – alle Finsternisse, die (mit oder ohne P3)
                                   sämtliche Primärkriterien erfüllen
* ``dt_profile_<id>.csv`` + PNG  – feine ΔT-Abtastung (10 s) für Finalisten
* ``star_positions.csv``         – Sternörter zu den Finalisten-Epochen und
                                   in 250-Jahres-Schritten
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

RES = config.RESULTS
TOLS = list(TOLERANCES)
PRIMARY_ORDER = ["S1", "S3", "L1", "L2", "J", "P1", "P2", "P3", "P4"]


def flags(df: pd.DataFrame, tol: str) -> pd.DataFrame:
    """Boolesche Primärkriterien je Finsternis für einen Toleranzsatz."""
    f = pd.DataFrame(index=df.index)
    f["S1"] = df["S1"].astype(bool)
    f["S3"] = df[f"S1S3_{tol}"].astype(bool)
    f["L1"] = df["L1"].astype(bool)
    f["L2"] = df["L2_any_dt"].astype(bool)
    f["J"] = df[f"J_{tol}"].astype(bool)
    for p in ("P1", "P2", "P3", "P4"):
        f[p] = df[f"{p}_{tol}"].astype(bool)
    return f


def reasons(f: pd.DataFrame) -> pd.Series:
    return f.apply(lambda r: ",".join(k for k in PRIMARY_ORDER if not r[k]) or "–", axis=1)


def fine_profile(row, dt_lo, dt_hi, step=10.0):
    """Feine ΔT-Abtastung der lokalen Umstände (Sonne + Mond) für eine Finsternis."""
    from bm45745.geometry import lambda_eff
    from bm45745.lunar import lunar_eclipse, visibility_on_grid
    from bm45745.solar import local_circumstances
    dts = np.arange(dt_lo, dt_hi + step / 2, step)
    lam = lambda_eff(dts)
    loc = local_circumstances(row["jd_greatest"], lam)
    out = pd.DataFrame({"dt_s": dts, "lambda_eff": lam, "mag_max_day": loc["mag_max_day"],
                        "total_day": loc["total_day"], "tot_margin_deg": loc["tot_margin_max"],
                        "sun_alt_max": loc["sun_alt_max"], "us_c1_after_sunrise": loc["us_c1_after_sunrise"],
                        "dur_c1_c2_us": loc["dur_c1_c2_us"], "dur_c1_c4_us": loc["dur_c1_c4_us"],
                        "dur_total_s": loc["dur_tot_s"]})
    if np.isfinite(row.get("jd_full_prev", np.nan)):
        le = lunar_eclipse(row["jd_full_prev"])
        lv = visibility_on_grid(le, lam)
        out["lunar_umbral_visible"] = lv["umbral_visible"]
        out["lunar_visible_minutes"] = lv["visible_minutes"]
    return out


def plot_profile(prof: pd.DataFrame, row, models: pd.DataFrame, path: Path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(3, 1, figsize=(9, 8), sharex=True)
    ax[0].plot(prof.dt_s, prof.mag_max_day, color="#1f4e79")
    ax[0].axhline(1.0, color="0.6", lw=0.8)
    ax[0].fill_between(prof.dt_s, 0, 1.1, where=prof.total_day, color="#f4b183", alpha=0.5, label="total bei Tag")
    ax[0].set_ylabel("max. Magnitude")
    ax[0].set_ylim(0, 1.1)
    ax[0].legend(loc="lower right", fontsize=8)
    ax[1].plot(prof.dt_s, prof.us_c1_after_sunrise, color="#1f4e79")
    ax[1].axhspan(24 - TOLERANCES["nominal"].us_tol, 24 + TOLERANCES["nominal"].us_tol, color="#c5e0b4", alpha=0.6,
                  label="24 ± 8 UŠ")
    ax[1].set_ylabel("1. Kontakt nach\nSonnenaufgang [UŠ]")
    ax[1].legend(loc="upper right", fontsize=8)
    if "lunar_umbral_visible" in prof:
        ax[2].plot(prof.dt_s, prof.lunar_visible_minutes, color="#7030a0")
    ax[2].set_ylabel("Mondfinsternis\nsichtbar [min]")
    ax[2].set_xlabel("ΔT [s]")
    for i, m in enumerate(models.itertuples()):
        for a in ax:
            a.axvspan(m.lo_nominal, m.hi_nominal, color=f"C{i % 10}", alpha=0.08)
        ax[2].annotate(m.model, (m.dt_central, 0), xytext=(0, 12 + 9 * (i % 4)), textcoords="offset points",
                       fontsize=6, color=f"C{i % 10}", ha="center")
    fig.suptitle(f"{row['eclipse_id']}  {row['date_tt']} TT – lokale Umstände in Babylon als Funktion von ΔT",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def main() -> int:
    df = pd.read_csv(RES / "all_eclipses_criteria.csv")
    models = pd.read_csv(RES / "dt_model_evaluation.csv")
    if "error" in df and df["error"].notna().any():
        print("WARNUNG: Fehler bei", int(df["error"].notna().sum()), "Finsternissen")
    df["any_eclipse_at_babylon_lat"] = df["max_mag_day_any_dt"] > 0

    # ---- Einzelkriterien und Ablehnungsgründe -----------------------------
    out = df.copy()
    for tol in TOLS:
        f = flags(df, tol)
        out[f"n_primary_{tol}"] = f.sum(axis=1)
        out[f"all_primary_{tol}"] = f.all(axis=1)
        out[f"all_primary_without_P3_{tol}"] = f.drop(columns="P3").all(axis=1)
        out[f"failed_{tol}"] = reasons(f)
    out.to_csv(RES / "candidates_all.csv", index=False, float_format="%.5f")
    tot = out[out.S1]
    tot.to_csv(RES / "candidates_total_babylon.csv", index=False, float_format="%.5f")
    print(f"Finsternisse gesamt: {len(df)}, mit Phase am Breitenkreis Babylons: "
          f"{int(df.any_eclipse_at_babylon_lat.sum())}, total möglich (S1): {len(tot)}")

    # ---- Eindeutigkeit: Einzel- und kumulative Zählungen ------------------
    rows = []
    for tol in TOLS:
        f = flags(df, tol)
        cum = pd.Series(True, index=df.index)
        for k in PRIMARY_ORDER:
            cum &= f[k]
            rows.append({"tolerance": tol, "criterion": k, "description": PRIMARY[k],
                         "n_single": int(f[k].sum()), "n_cumulative": int(cum.sum())})
        # ΔT-freier Test (nur Mond/Planeten)
        astro = f[["L1", "P1", "P2", "P3", "P4"]].all(axis=1)
        astro_np3 = f[["L1", "P1", "P2", "P4"]].all(axis=1)
        rows.append({"tolerance": tol, "criterion": "ASTRO(L1,P1,P2,P3,P4)",
                     "description": "nur ΔT-unabhängige Kriterien", "n_single": int(astro.sum()),
                     "n_cumulative": int(astro.sum())})
        rows.append({"tolerance": tol, "criterion": "ASTRO_ohne_P3(L1,P1,P2,P4)",
                     "description": "ΔT-unabhängig, ohne unbelegtes P3", "n_single": int(astro_np3.sum()),
                     "n_cumulative": int(astro_np3.sum())})
        allp_np3 = f.drop(columns="P3").all(axis=1)
        rows.append({"tolerance": tol, "criterion": "ALLE_ohne_P3", "description": "alle Primärkriterien außer P3",
                     "n_single": int(allp_np3.sum()), "n_cumulative": int(allp_np3.sum())})
    uq = pd.DataFrame(rows)
    uq.to_csv(RES / "uniqueness_counts.csv", index=False)
    print(uq.to_string(index=False))

    # ---- Leave-one-out: Eindeutigkeit, wenn je ein Kriterium entfällt ------
    loo = []
    base = ["J", "L1", "P1", "P2", "P3", "P4"]   # J enthält S1, S3, L2
    for tol in TOLS:
        f = flags(df, tol)
        for drop in [None] + base + ["S3"]:
            if drop == "S3":   # Zeitangabe weglassen: S1 ∧ L2 am gleichen ΔT
                g = f.copy()
                g["J"] = df["S1"].astype(bool) & df["L2_any_dt"].astype(bool)
                crit = list(base)
                label = "ohne S3 (J ersetzt durch S1∧L2, ΔT nicht gekoppelt)"
            else:
                crit = [c for c in base if c != drop]
                label = "alle" if drop is None else f"ohne {drop}"
            for with_p3 in (True, False):
                cc = crit if with_p3 else [c for c in crit if c != "P3"]
                mm = (g if drop == "S3" else f)[cc].all(axis=1)
                loo.append({"tolerance": tol, "variant": label, "P3_included": with_p3,
                            "n_pass": int(mm.sum()), "ids": " ".join(df.eclipse_id[mm])})
        # nahezu total statt total
        g = f.copy()
        g["J"] = df[f"J_mag095_{tol}"].astype(bool)
        for with_p3 in (True, False):
            cc = base if with_p3 else [c for c in base if c != "P3"]
            mm = g[cc].all(axis=1)
            loo.append({"tolerance": tol, "variant": "Magnitude ≥ 0.95 statt Totalität", "P3_included": with_p3,
                        "n_pass": int(mm.sum()), "ids": " ".join(df.eclipse_id[mm])})
    loo = pd.DataFrame(loo)
    loo.to_csv(RES / "uniqueness_leave_one_out.csv", index=False)
    print(loo.to_string(index=False))

    # ---- ΔT-Modelle -----------------------------------------------------------
    srows = []
    for tol in TOLS:
        f = flags(df, tol)
        astro = f[["L1", "P1", "P2", "P4"]].all(axis=1)
        astro_p3 = astro & f["P3"]
        ids_astro = set(df.eclipse_id[astro])
        ids_astro_p3 = set(df.eclipse_id[astro_p3])
        for m, g in models.groupby("model"):
            s1 = set(g.eclipse_id[g[f"S1_in_interval_{tol}"]])
            j = set(g.eclipse_id[g[f"J_in_interval_{tol}"]])
            srows.append({"tolerance": tol, "model": m,
                          "n_total_babylon_in_dt_interval": len(s1),
                          "n_J_in_dt_interval": len(j),
                          "n_J_and_astro_without_P3": len(j & ids_astro),
                          "n_J_and_astro_with_P3": len(j & ids_astro_p3),
                          "ids_J_and_astro_without_P3": " ".join(sorted(j & ids_astro)),
                          "ids_J_and_astro_with_P3": " ".join(sorted(j & ids_astro_p3))})
    ms = pd.DataFrame(srows)
    ms.to_csv(RES / "model_summary.csv", index=False)
    print(ms.drop(columns=["ids_J_and_astro_without_P3", "ids_J_and_astro_with_P3"]).to_string(index=False))

    # ---- Finalisten ----------------------------------------------------------
    # Finalisten = alle Primärkriterien (ohne das unbelegte P3) bei großzügiger
    # Toleranz; zusätzlich die 10 „knappsten" übrigen Kandidaten als Kontrolle.
    fin_mask = out["all_primary_without_P3_lenient"]
    near = out[~fin_mask].sort_values(["n_primary_lenient", "n_primary_nominal", "n_primary_strict"],
                                      ascending=False).head(10)
    fin = pd.concat([out[fin_mask].assign(group="finalist"), near.assign(group="near_miss")])
    keep = ["group", "eclipse_id", "date_tt", "jd_greatest", "gamma", "type"] + \
           [c for c in out.columns if c.startswith(("all_primary", "failed_", "n_primary", "J_windows", "S1_windows"))] + \
           ["lunar_date_tt", "lunar_umbral_mag", "mercury_alphaTau_min_abs_dlon", "venus_betaTau_min_sep",
            "venus_station_offset_days", "venus_station_type", "venus_elong", "saturn_deltaSco_min_sep_60d",
            "jupiter_elong", "mars_elong", "moon_alphaLib_dlon_at_mid", "moon_betaLib_dlat_when_conj",
            "ref_dt_center", "ref_us_c1", "ref_dur_c1_c2_us", "ref_dur_c1_c4_us", "ref_dur_total_s",
            "S2_nominal", "S4_nominal", "X2_nominal", "X3_nominal", "P1B_nominal", "P1V_nominal", "P2E", "P5"]
    fin[[c for c in keep if c in fin]].to_csv(RES / "finalists.csv", index=False, float_format="%.4f")
    print(f"Finalisten (alle Primärkriterien ohne P3, großzügig): {int(fin_mask.sum())}; Kontrollkandidaten: {len(near)}")

    # ---- Feine ΔT-Profile ------------------------------------------------------
    for _, r in fin.iterrows():
        mr = models[models.eclipse_id == r.eclipse_id]
        lo = min(mr.lo_lenient.min(), -1000.0)
        hi = max(mr.hi_lenient.max(), 1000.0)
        prof = fine_profile(r, lo - 1500, hi + 1500)
        prof.to_csv(RES / f"dt_profile_{r.eclipse_id}.csv", index=False, float_format="%.4f")
        plot_profile(prof, r, mr, RES / f"dt_profile_{r.eclipse_id}.png")

    # ---- Übersichtsgrafik: erfüllte Primärkriterien über die Zeit ---------------
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from bm45745.timeutil import decimal_year
    fig, ax = plt.subplots(figsize=(10, 3.8))
    yrs = decimal_year(out.jd_greatest)
    for tol, c, s in (("lenient", "#c9c9c9", 6), ("nominal", "#1f4e79", 8)):
        ax.scatter(yrs, out[f"n_primary_{tol}"] + (0.12 if tol == "nominal" else -0.12), s=s, c=c,
                   label=f"Toleranz {tol}", lw=0)
    ax.set_xlabel("Jahr (astronomisch)")
    ax.set_ylabel("erfüllte Primärkriterien (von 9)")
    ax.set_yticks(range(10))
    ax.set_title("Alle Sonnenfinsternisse −1000…+2000: Anzahl erfüllter Primärkriterien (blind)", fontsize=10)
    ax.legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(RES / "criteria_timeline.png", dpi=130)
    plt.close(fig)

    # ---- Sternpositionen -------------------------------------------------------
    from bm45745.stars import write_star_table
    from bm45745.timeutil import calendar_to_jd
    epochs = [calendar_to_jd(y, 1, 1.5) for y in range(config.YEAR_START, config.YEAR_END + 1, 250)]
    epochs += list(fin.jd_greatest)
    write_star_table(RES / "star_positions.csv", sorted(epochs))
    return 0


if __name__ == "__main__":
    sys.exit(main())
