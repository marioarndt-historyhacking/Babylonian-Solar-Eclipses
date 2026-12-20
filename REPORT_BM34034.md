# BM 34034 allein: ergebnisoffene Datierung der Sonnenfinsternis

**Ergänzungsbericht** zu [`REPORT.md`](REPORT.md) · 2026-11-20

Frage: Datiert der Zieljahrtext **BM 34034 (= LBAT 1285)** die totale
Sonnenfinsternis auch **ohne** die Angaben des Tagebuchs BM 45745? Nicht
verwendet werden also Merkur, Venus, Jupiter/Mars, Normalsterne, die
Gesamtdauer 35 UŠ, α Lib/β Lib und die Mondfinsternis-Zeiten des Tagebuchs.

Verfahren wie für BM 45745:

* alle 7 333 Sonnenfinsternisse von −1000 bis +2000 auf DE441-Basis,
* keine Jahreszahlen oder Daten in den Suchkriterien,
* lückenlose ΔT-Abtastung (Raster 60 s),
* danach Prüfung gegen acht ΔT-Modelle bzw. -Bänder, einschließlich der
  Low-Drift-Variante,
* erst am Ende der Vergleich mit der etablierten Datierung −135-04-15.

Code: `evaluate_event_d` in `bm45745/events.py`, `scripts/run_events.py`,
`scripts/analyze_events.py`, `scripts/compare_events_historical.py`.
Ergebnisse: `results/events/D_BM34034/`.

## Zusammenfassung

| | BM 34034 allein | zum Vergleich: BM 45745 + BM 34034 (`REPORT.md`) |
|---|---|---|
| Finsternisse, die in Babylon für irgendein ΔT total sein können | 578 | 578 |
| Erfüllen alle Primärkriterien, ΔT frei (streng / nominal / großzügig) | 6 / 15 / 30 | 1 Kandidat bei nominal und großzügig |
| Davon im ±1σ / ±2σ / ±3σ-Bereich eines Gezeitenmodells (alle fünf Modelle gleich) | **1 / 1 / 2** | 1 |
| Kandidat(en) | −135-04-15; bei großzügiger Toleranz zusätzlich +484-01-14 | −135-04-15 |
| Mit allen Zusatzangaben (Richtungen, Zeit der Mondfinsternis, Mondsechs), ΔT frei | 0 / 4 / 12 | – |
| Low-Drift-Hypothese | nominal: kein Treffer (konstant, mittlere Rate) bzw. +484-01-14 (maximale Rate); großzügig: −728-03-03 | kein Treffer |

**Wertung:**

* BM 34034 datiert die Finsternis auch **allein** auf **−135-04-15**, wenn
  man ein Gezeitenmodell für ΔT zugrunde legt. Bei strenger und nominaler
  Toleranz liegt jeder andere Kandidat mindestens 8.7σ (SMHZ2021) außerhalb.
* Ohne ΔT-Modell ist der Text **nicht eindeutig**. Totalität, 24 UŠ, 18 UŠ und
  eine 7–8-Finger-Mondfinsternis 14 Tage zuvor kommen bei passend gewähltem
  ΔT 6- bis 30-mal vor. Auch alle Zusatzangaben zusammen lassen bei nominaler
  Toleranz noch vier Daten übrig (−135-04-15, −117-04-26, +502-01-24,
  +520-02-05); die drei anderen verlangen ΔT-Werte, die 90σ bis 430σ von den
  Gezeitenmodellen entfernt sind.
* Wichtigster Konkurrent ist **+484-01-14**. Er erfüllt alle Primärkriterien
  schon bei strenger Toleranz, aber nur bei ΔT ≈ 1 600 … 4 500 s (nominal);
  SMHZ2021 gibt 5 738 ± 143 s. Bei großzügiger Toleranz (±15 UŠ, ±3σ) reicht
  das ΔT-Fenster bis 5 815 s, und +484-01-14 bleibt neben −135-04-15 stehen.
  Innerhalb von BM 34034 spricht sonst nur die Zeit der Mondfinsternis gegen
  +484 (44 statt 60 UŠ vor Sonnenaufgang). Ausgeschlossen wird es erst durch
  BM 45745: Jupiter steht während der Finsternis unter dem Horizont, der Mond
  steht bei der Mondfinsternis im Krebs statt bei α Lib, und Merkur und Venus
  passen nicht (`REPORT.md`, Abschnitt 5.8).
* Der Zugewinn durch BM 45745 liegt also vor allem darin, dass die Datierung
  **ohne ΔT-Modell** eindeutig wird. Mit Gezeiten-ΔT reicht BM 34034.

---

## 1. Quelle und Textbestand

Der Text stammt aus **Huber & De Meis (2004)**, Transliteration und
Übersetzung mit Zeilennummern (S. 136–137 Mondfinsternis, S. 168
Sonnenfinsternis). Ergänzend dient **Hunnivári (2011)**, der die Übersetzung
von Hunger (ADART VI S. 270–271) zitiert; nur dort steht der Mondsechs-Wert
„na 3“. Die Edition selbst (ADART VI) wurde nicht eingesehen.
Katalog: [`data/observations_event_D_bm34034.csv`](data/observations_event_D_bm34034.csv).

Huber ordnet den Finsternisabschnitt des Zieljahrtextes einem Jahr zu:
Rev. 17–23 Mondfinsternis XII₂ 15, Rev. 24–28 Sonnenfinsternis XII₂ 29,
Rev. 29–35 Mondfinsternis des Folgemonats VI. Die Daten werden **nicht**
verwendet.

| Zeile | Inhalt (Paraphrase) | Lesarten | Kriterium |
|---|---|---|---|
| Rev. 17–19 | XII₂ 15: ME (Mondaufgang → Sonnenuntergang); Wolken, nicht beobachtet | 7;40 UŠ (Hunger) / 17;40 UŠ (Huber) | ME1 / ME2 (Zusatz) |
| Mondsechs-Abschnitt 5'–6' | 15.: Sonnenaufgang → Monduntergang 3 UŠ, „trotz Wolken gemessen“ | nur Hunger (Sekundärzitat) | NA (Zusatz) |
| Rev. 19–20 | als der Ziqpu-Stern „Kreis“ kulminierte: Mondfinsternis, Beginn auf der Südostseite | Hunger: „Süd- und Ostseite“ | L1, LP (Zusatz) |
| Rev. 21–22 | in 18 UŠ Nacht machte sie 7 Finger | Hunger: 8 Finger; „18?“ unsicher | L1 (Größe), LD (Zusatz) |
| Rev. 22–23 | 1 bēru vor Sonnenaufgang | Huber: grober Fehler, wohl 2 bēru | LT1 / LT2 (Zusatz) |
| Rev. 24–25 | 29.: Sonnenfinsternis, Beginn auf der Südwestseite | „[ki tab-ú]“ ergänzt | PA (Zusatz) |
| Rev. 26–27 | in 18 UŠ Tageszeit … wurde sie ganz total | Terminologie unklar (Huber) | S1, S4 |
| Rev. 28 | 24 UŠ nach Sonnenaufgang | – | S3 |

Nicht ausgewertet wird der Ziqpu-Stern „Kreis“ (kippat). Seine
Identifizierung ist unsicher.

## 2. Kriterien und Toleranzen

Alle zeitabhängigen Angaben werden bei **einem gemeinsamen ΔT** verknüpft
(Fenster J). Die Toleranzen stehen in `TOL_D` in `bm45745/events.py`.

| Kriterium | streng | nominal | großzügig |
|---|---|---|---|
| S1 totale Sonnenfinsternis bei Tag | total | total | total |
| S3 1. Kontakt 24 UŠ nach Sonnenaufgang | ±4 UŠ | ±8 UŠ | ±15 UŠ |
| S4 1. Kontakt → Totalität 18 UŠ | ±4 UŠ | ±8 UŠ | ±15 UŠ |
| L1 Mondfinsternis 13–16.5 d zuvor, Größe (Finger = 1/12) | 6–9 Finger | 5–10 Finger | ≥ 3 Finger (auch total) |
| L2 Mondfinsternis in Babylon sichtbar | schon U1 sichtbar | eine Kernschattenphase sichtbar | wie nominal |
| ΔT-Modelle | ±1σ | ±2σ | ±3σ |

Zusatzkriterien, jeweils zusammen mit J geprüft:

| | Angabe | Toleranz |
|---|---|---|
| PA | Sonnenfinsternis beginnt im Südwesten | Positionswinkel 180–270° am 1. Kontakt |
| LP | Mondfinsternis beginnt im Südosten | Positionswinkel 90–180° an U1 (äquatorial) |
| LD | Anstieg U1 → Maximum 18 UŠ | ±4 / 8 / 15 UŠ |
| LT1 / LT2 | Beginn 30 UŠ (Lesung) bzw. 60 UŠ (Emendation) vor Sonnenaufgang | ±4 / 8 / 15 UŠ |
| ME1 / ME2 | Mondaufgang → Sonnenuntergang am Abend vor der Finsternisnacht 7;40 bzw. 17;40 UŠ | ±2 / 4 / 6 UŠ |
| NA | Sonnenaufgang → Monduntergang am Morgen danach 3 UŠ | ±1.5 / 3 / 5 UŠ |
| SEC | alle zusammen, mit LT1 ∨ LT2 und ME1 ∨ ME2 | – |

Für die Mondsechs-Werte gelten als Auf- und Untergang die Sonnenmitte bei
−0.833° und der Mond-Oberrand mit Refraktion (topozentrische Mitte
−0.567° − Halbmesser). Ein Test vergleicht beides mit dem Skyfield-Almanach:
Abweichung < 1.5 min.

**Sensitivität „ganz total“ unsicher:** In der Variante J_mag095 genügt eine
Größe ≥ 0.95 statt Totalität, S4 entfällt.

**Offenlegung:** Vor dem Gesamtlauf wurde die neue Funktion einmal an der
Finsternis E02094 (= −135-04-15) auf Lauffähigkeit getestet. Die Toleranzen
standen da schon fest und wurden danach nicht geändert.

## 3. Ergebnisse

### 3.1 Kumulative Eindeutigkeit (ΔT frei; `uniqueness_cumulative.csv`)
| bis Kriterium | streng | nominal | großzügig |
|---|---|---|---|
| S1 total in Babylon (irgendein ΔT) | 578 | 578 | 578 |
| + S3 Beginn 24 UŠ nach Sonnenaufgang | 50 | 83 | 136 |
| + S4 18 UŠ bis zur Totalität | 50 | 82 | 134 |
| + L1 Mondfinsternis 14 d zuvor, Größe passend | 10 | 23 | 48 |
| + L2 diese sichtbar (gleiches ΔT) | **6** | **15** | **30** |

Die sechs strengen Treffer:

* −135-04-15,
* +484-01-14,
* +502-01-24,
* +520-02-05,
* +1670-04-19,
* +1688-04-30.

+484, +502 und +520 sind aufeinanderfolgende Glieder derselben Saros-Reihe.
Bei ihnen kehrt die Konstellation (totale Sonnenfinsternis, 8-Finger-
Mondfinsternis zwei Wochen zuvor) wieder. Sie unterscheiden sich nur durch
die Tageszeit, also durch ΔT. Dasselbe gilt für +1670/+1688.

S4 trennt kaum: Wo die Finsternis total ist und 24 UŠ nach Sonnenaufgang
beginnt, liegen Beginn und Totalität fast immer 15–20 UŠ auseinander.

**Weglassen je eines Kriteriums** (`uniqueness_leave_one_out.csv`, nominal):

| ohne | S1 | S3 | S4 | L1 | L2 |
|---|---|---|---|---|---|
| Kandidaten | 15 | 38 | 15 | 21 | 23 |

**Sensitivität J_mag095** (Größe ≥ 0.95 statt total, ohne S4): 17 / 40 / 95
Kandidaten, ohne ΔT-Modell.

### 3.2 ΔT-Modelle (`model_summary.csv`)
| Modell | streng | nominal | großzügig |
|---|---|---|---|
| SMHZ2021, SMH2016, MS2004, EM2006 (±ṅ) | **−135-04-15** | **−135-04-15** | −135-04-15, +484-01-14 |
| LowDrift_const / LowDrift_mean | – | – | −728-03-03 |
| LowDrift_max | – | +484-01-14 | −728-03-03, +484-01-14 |

Abstand des nominalen ΔT-Fensters vom SMHZ2021-Wert für die übrigen
nominalen Kandidaten:

* +484-01-14: 8.7σ;
* −710-03-14: 12.7σ;
* +538-02-15: 30σ;
* alle anderen: mehr als 80σ.

### 3.3 Zusatzangaben (`uniqueness_secondary.csv`)
Anzahl der Kandidaten, die J und zusätzlich die genannte Angabe erfüllen
(ΔT frei; in Klammern: im ±kσ-Bereich von SMHZ2021):

| | streng | nominal | großzügig |
|---|---|---|---|
| J | 6 (1) | 15 (1) | 30 (2) |
| ∧ PA Südwest | 6 (1) | 14 (1) | 28 (2) |
| ∧ LP Südost | 6 (1) | 15 (1) | 30 (2) |
| ∧ LD Anstieg 18 UŠ | 1 (0) | 15 (1) | 30 (2) |
| ∧ LT1 30 UŠ vor Sonnenaufgang | 0 | 0 | 1 (0) |
| ∧ LT2 60 UŠ vor Sonnenaufgang | 2 (1) | 4 (1) | 12 (2) |
| ∧ ME1 7;40 | 4 (1) | 12 (1) | 25 (2) |
| ∧ ME2 17;40 | 0 | 0 | 0 |
| ∧ NA 3 | 6 (1) | 13 (1) | 27 (2) |
| ∧ alle (SEC) | 0 | 4 (1) | 12 (2) |

* Die überlieferte Zeit **„1 bēru“ passt zu keinem nominalen Kandidaten**,
  Hubers Emendation „2 bēru“ zu vier. Das stützt Hubers Emendation
  unabhängig von einer Datierung.
* Die Lesung **17;40** für ME passt zu keinem Kandidaten. Die Lesung 7;40
  (Hunger) ist damit vorzuziehen.
* Die Richtungen PA und LP trennen praktisch nicht: Bei allen Kandidaten liegt
  der Beginn im Südwesten bzw. Südosten.
* SEC ist bei strenger Toleranz leer, weil auch bei −135-04-15 der Anstieg der
  Mondfinsternis 23.3 statt 18 UŠ dauert (±4 UŠ überschritten).

### 3.4 Der Kandidat E02094 = −135-04-15 im Detail
Werte im Zentrum des nominalen Fensters (ΔT ≈ 11 700 s; Fenster
11 260 … 12 158 s, streng 11 739 … 12 158 s; SMHZ2021 11 968 ± 304 s).

| Text | Rechnung |
|---|---|
| ganz total | Größe 1.019, Totalität 3.3 min |
| Beginn 24 UŠ nach Sonnenaufgang | 28.1 UŠ (bei SMHZ2021: 26.9 UŠ, total 2.7 min) |
| in 18 UŠ total | 15.7 UŠ |
| Beginn Südwestseite | Positionswinkel 233° (Südwest) |
| Mondfinsternis 15., 7 (8) Finger | −135-04-01 03:34 TT, 14.2 d zuvor, Kernschatten 0.72 = 8.7 Finger |
| in 18 UŠ (Anstieg) | 23.3 UŠ |
| Beginn Südostseite | Positionswinkel 156° (Südost) |
| 1 bēru vor Sonnenaufgang | 62 UŠ ≈ 2 bēru (Emendation passt, Lesung nicht) |
| ME 7;40 | 6.1 UŠ |
| na 3 | 2.2 UŠ |

Huber & De Meis geben mit ihrem ΔT für die Mondfinsternis Größe 0.73 sowie
Aufgangs- und Untergangszeiten an, aus denen ME ≈ 6.9 UŠ und na ≈ 3.0 UŠ
folgen. Das stimmt mit der Rechnung hier auf rund 1 UŠ überein.

Bei der Low-Drift-Hypothese (ΔT ≈ 0) hätte die Sonnenfinsternis am
−135-04-15 in Babylon nur die Größe 0.15 erreicht.

### 3.5 Der Konkurrent E03610 = +484-01-14
| Text | Rechnung (ΔT ≈ 3 060 s) |
|---|---|
| ganz total, Beginn 24 UŠ nach Aufgang, 18 UŠ | Größe 1.012; 23.8 UŠ; 19.3 UŠ |
| Mondfinsternis 7 (8) Finger | +483-12-30, 8.5 Finger, Beginn Südost (137°) |
| 2 bēru vor Sonnenaufgang | 44 UŠ (nominal nicht erfüllt, großzügig ja) |
| ME 7;40 / na 3 | 8.7 / 2.2 UŠ |
| ΔT-Fenster (streng / nominal / großzügig) | 2 285 … 3 721 / 1 626 … 4 498 / 1 387 … 5 815 s |
| SMHZ2021 | 5 738 ± 143 s |

+484-01-14 verlangt also ein ΔT, das rund 1 200 … 4 100 s (9σ bis 29σ)
unter den Gezeitenmodellen liegt. Bei SMHZ2021 ist die Finsternis zwar
total (Größe 1.011), beginnt aber schon 9.5 UŠ statt 24 UŠ nach
Sonnenaufgang. Erst die großzügigen Toleranzen
(Zeitangaben ±15 UŠ und ΔT ±3σ) schließen beides zusammen ein.

## 4. Grenzen

* Die Edition ADART VI wurde nicht eingesehen. Der Text folgt Huber & De Meis
  (2004); die Mondsechs-Werte des 15. stammen nur aus Hunnivári (2011), der
  Hunger zitiert.
* Mehrere Lesungen sind strittig: 7 oder 8 Finger, ME 7;40 oder 17;40,
  1 oder 2 bēru. Sie werden getrennt geprüft. Die Totalitätsangabe (Rev.
  26–27) ist nach Huber terminologisch unklar; deshalb gibt es die Variante
  J_mag095.
* Die Mondfinsternis war laut Text bewölkt („nicht beobachtet“ bezieht sich
  mindestens auf ME). Ihre Zeit- und Größenangaben können daher teilweise
  berechnet sein. Das ist ein Grund, sie bei der Zeit nur als Zusatzkriterium
  zu werten.
* Richtungsangaben werden äquatorial gedeutet (Positionswinkel); ihr
  babylonischer Bezug ist unsicher.
* 301 automatisierte Tests bestehen, darunter neue Tests für den
  Positionswinkel an U1 und für die Mondsechs-Zeiten (gegen den
  Skyfield-Almanach).

## 5. Reproduktion
```bash
.venv/bin/python scripts/run_events.py --event D_BM34034    # ~9 min mit 8 Kernen
.venv/bin/python scripts/analyze_events.py
.venv/bin/python scripts/compare_events_historical.py
```
Voraussetzung: Die Ergebnisse von `scripts/run_search.py` liegen vor
(globale Finsternisliste und Mondphasen).

## Literatur (zusätzlich)
* Huber, P. J. & De Meis, S. (2004): *Babylonian Eclipse Observations from 750 BC to 1 BC*, S. 136–137, 168. PDF: webspace.science.uu.nl/~gent0113/eclipse/downloads/huber_de_meis_2004.pdf
* Hunger, H. (2006): *Astronomical Diaries and Related Texts from Babylonia* VI, S. 270–271. Wien. (nicht eingesehen)
* Hunnivári, Z. (2011): Astronomical dating of Babylonian texts … (seleucidcode.com), S. 10–11.
