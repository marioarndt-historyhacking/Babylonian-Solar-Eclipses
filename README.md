# BM 45745 – ergebnisoffene astronomische Datierung

Reproduzierbares Python-Projekt, das **ohne Vorannahme einer Datierung** prüft,
welche Sonnenfinsternisse zwischen −1000 und +2000 (astronomische Jahreszählung
mit Jahr 0) mit den astronomischen Angaben der babylonischen Tafel **BM 45745**
(astronomisches Tagebuch) – und, strikt getrennt, des Zieljahrtextes
**BM 34034** – vereinbar sind. Erst ganz am Ende wird mit der etablierten
Datierung (15. April 136 v. Chr.) und einer publizierten Alternative verglichen.

Der wissenschaftliche Abschlussbericht steht in [`REPORT.md`](REPORT.md),
die analoge Analyse zweier weiterer Berichte (−189-03-14, −280-01-30) in
[`REPORT_LBAT1438_SH1_313.md`](REPORT_LBAT1438_SH1_313.md),
[`REPORT_BM34034.md`](REPORT_BM34034.md) (BM 34034 allein, ohne BM 45745),
[`REPORT_LBAT1456.md`](REPORT_LBAT1456.md) (LBAT 1456, −9-06-30?),
eine Gesamtzusammenfassung der drei Berichte mit Planetenangaben in
[`ZUSAMMENFASSUNG_SOFI_PLANETEN.md`](ZUSAMMENFASSUNG_SOFI_PLANETEN.md),
die Quellenprüfung in [`docs/SOURCES.md`](docs/SOURCES.md), der
Beobachtungskatalog in
[`data/observations_bm45745_bm34034.csv`](data/observations_bm45745_bm34034.csv).

## Schnellstart

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python scripts/download_data.py      # DE441-Auszug (~311 MB), Sterne, Testdaten
.venv/bin/python -m pytest                     # automatisierte Tests
.venv/bin/python scripts/run_search.py         # blinde Suche (~5 min mit 8 Kernen)
.venv/bin/python scripts/analyze_results.py    # Auswertung, Eindeutigkeit, ΔT-Profile
.venv/bin/python scripts/compare_historical.py # erst jetzt: Vergleich mit Datierungen
# weitere Berichte (LBAT 1438, SH1,313, BM 34034 allein, LBAT 1456):
.venv/bin/python scripts/run_events.py && .venv/bin/python scripts/analyze_events.py
.venv/bin/python scripts/compare_events_historical.py
# gemeinsame Verschiebung aller drei Datierungen um N Lunationen:
.venv/bin/python scripts/common_shifts.py
```

## Datengrundlage

| Daten | Quelle | Datei |
|---|---|---|
| Ephemeride | JPL **DE441** (`de441.bsp`, 2020-12-22), segmentgenauer Auszug JD 1355000–2453000 | `data/ephemeris/de441_excerpt_m1002_p2003.bsp` |
| Ephemeriden-Testpunkte | JPL `testpo.441` | `data/validation/testpo.441` |
| Normalsterne | Hipparcos New Reduction (van Leeuwen 2007, CDS I/311) via VizieR | `data/catalogs/hip2_selected.tsv` |
| ΔT-Tabellen/Polynome | Morrison & Stephenson 2004 (Tab. 1), Espenak & Meeus 2006, SMHZ 2021 (Skyfield) | `bm45745/deltat.py`, `data/validation/nasa_delta*.html` |
| Moderne Validierung | NASA/GSFC-Finsterniskataloge 1901–2100 | `data/validation/*E*-*.html` |
| Texte (sekundär) | Hunnivári 2011; Zawilski 2023 (JOA 2023-2) | `data/sources_raw/`, `data/sources_text/` |

SHA-256-Prüfsummen aller heruntergeladenen Dateien: `data/DATA_MANIFEST.csv`.

**Nicht verfügbar** (ausdrücklich dokumentiert): die Originaleditionen
Sachs & Hunger, *ADART* III (1996) und Hunger, *ADART* VI (2006), sowie
Stephenson & Steele (2006, JHA 37) – sie waren nicht frei zugänglich. Der
Textbestand wurde daher aus Sekundärzitaten rekonstruiert (siehe
`docs/SOURCES.md`).

## Zeitskalen und Konventionen

* Ephemeridenzeit TT (DE441 in TDB, Differenz < 2 ms).
* ΔT = TT − UT1. ΔT wird **nicht** angepasst: alle Finsternisse werden für
  *jedes* ΔT (lückenlos, 0.25°-Raster ≙ 60 s) ausgewertet; Modelle werden erst
  danach als Intervalle gegengeprüft.
* Jahreszählung astronomisch (Jahr 0 = 1 v. Chr.), Kalender julianisch vor
  1582-10-15.
* Ort Babylon 32.55° N, 44.42° E, 35 m.

## Verzeichnisstruktur

```
bm45745/        Python-Paket (Rechenkern, dokumentiert)
scripts/        Download, Suche, Auswertung, historischer Vergleich
tests/          pytest-Tests (Ephemeride, ΔT, Geometrie, NASA-Validierung, Blindheit)
data/           Eingangsdaten + Beobachtungskatalog
results/        CSV-Ergebnisse, ΔT-Profile (CSV/PNG), Laufmetadaten
docs/           Quellenprüfung
REPORT.md       Abschlussbericht
```

## Ergebnisdateien (Auswahl)

| Datei | Inhalt |
|---|---|
| `results/global_solar_eclipses.csv` | alle Sonnenfinsternisse −1000…+2000 (γ, Typ) |
| `results/all_eclipses_criteria.csv` | Rohwerte aller Kriterien je Finsternis |
| `results/candidates_all.csv` | dto. + Erfüllung je Toleranzsatz + Ablehnungsgründe |
| `results/candidates_total_babylon.csv` | nur Finsternisse, die in Babylon total sein *können* |
| `results/dt_model_evaluation.csv` | Prüfung je ΔT-Modell (Zentralwert, ±kσ, Low-Drift-Bänder) |
| `results/uniqueness_counts.csv` | Einzel- und kumulative Trefferzahlen |
| `results/model_summary.csv` | Treffer je ΔT-Modell |
| `results/finalists.csv`, `dt_profile_*.csv/png` | verbleibende Kandidaten mit feiner ΔT-Abtastung |
| `results/star_positions.csv` | Sternörter (Präzession + Eigenbewegung) je Epoche |
| `results/historical_comparison*.csv` | abschließender Vergleich mit Datierungen |
| `results/events/<Bericht>/*.csv` | Ergebnisse der weiteren Berichte B (LBAT 1438), C (SH1,313), D (BM 34034 allein) und E (LBAT 1456) |
| `results/common_shifts/*.csv` | gemeinsame Verschiebungen der Datierungen von 136, 190 und 281 v. Chr. um dieselbe Zahl von Lunationen, mit Bewertung, Rang, ΔT-Fenstern und Modellen (`scripts/common_shifts.py`) |
| `results/candidate_inspection_*.csv` | Detailprüfung einzelner Kandidaten gegen alle 32 Normalsterne (`scripts/inspect_candidates.py`) |
