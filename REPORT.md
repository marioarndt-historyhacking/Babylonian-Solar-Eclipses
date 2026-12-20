# Ergebnisoffene astronomische Datierung von BM 45745

**Abschlussbericht** · Projektstand 2026-11-20 · Code-Version 1.0.0 ·
Lauf: `results/run_metadata.json` (7 333 Finsternisse, 0 Fehler, 426 s)

## Zusammenfassung

* Untersucht wurden **alle 7 333 Sonnenfinsternisse von −1000 bis +2000**
  (37 118 Neumonde, JPL DE441), ohne Vorgabe einer Jahreszahl, einer Jahreszeit
  oder eines ΔT-Werts. ΔT wurde für jede Finsternis lückenlos abgetastet
  (Raster 60 s, für Finalisten 10 s).
* **578** Finsternisse können in Babylon bei *irgendeinem* ΔT total gewesen
  sein. Davon erfüllen bei nominaler Toleranz **22** zusätzlich die
  Zeitangabe („24 UŠ nach Sonnenaufgang") *und* eine sichtbare
  Kernschatten-Mondfinsternis ~14 Tage zuvor für ein gemeinsames ΔT.
* **Alle Primärkriterien** (Sonnenfinsternis, Zeitangabe, Mondfinsternis,
  Merkur bei α Tau, stationäre Venus bei β Tau, Saturn bei δ Sco,
  Jupiter/Mars unsichtbar) erfüllt bei nominaler und großzügiger Toleranz
  **genau eine** Finsternis: **E02094, TT −135-04-15 09:28** (julianisch).
  Das Ergebnis bleibt eindeutig, wenn das nicht belegte Saturn-Kriterium
  entfällt. Bei strenger Toleranz besteht *keine* Finsternis alle Kriterien;
  E02094 scheitert dort an Saturn (4.2° statt ≤ 2.5°) und an Mars
  (18.5° westlich der Sonne, bei 2° kleinerer Bogensicht sichtbar).
* Mit den gezeitenbasierten ΔT-Modellen (SMHZ 2021, SMH 2016, MS 2004,
  Espenak & Meeus 2006; ±2σ) erfüllt **allein die Kombination Sonne +
  Zeitangabe + Mondfinsternis** schon nur E02094; Planetenangaben werden
  dafür nicht gebraucht. Das modellfrei abgeleitete ΔT-Fenster
  **11 257 … 12 157 s** schließt die Zentralwerte aller vier Modelle ein
  (11 968 … 12 206 s). ΔT wurde nicht angepasst.
* **Variante „ΔT ändert sich nur so gering wie seit 1700"** (drei
  Low-Drift-Bänder bis ±2 700 s um −135): Hier erfüllt **keine einzige**
  Finsternis die Gesamtheit der Kriterien. Die wenigen Finsternisse, die
  dann in Babylon passend total wären (−728-03-03, +400-07-08,
  +484-01-14), verfehlen alle Planetenkriterien deutlich. Bei ΔT ≈ 0 … 65 s
  wäre E02094 in Babylon nur zu 15 % bedeckt gewesen.
* Erst nach der Suche wurde verglichen: E02094 **ist** die etablierte
  Datierung 15. April 136 v. Chr. Die Alternative 21. April 125 n. Chr.
  (Hunnivári 2011) erfüllt 3 von 9 Primärkriterien und fällt bei Zeitangabe,
  Merkur, Venus, Saturn, Jupiter/Mars durch.
* **Grenzen:** Der Text beruht auf Sekundärwiedergaben; die Primäreditionen
  waren nicht zugänglich. Die Merkur- (α Tau) und Venus-Angaben stammen
  teilweise aus der Lesung von Stephenson & Steele. Ohne die Venus-Angabe
  bleiben bei nominaler Toleranz zwei Kandidaten übrig: E02094 und −193-05-27.
  Letzterer verlangt allerdings ΔT ≈ −13 900 s, was alle ΔT-Modelle ausschließen.

---

> **Ergänzung:** Die analoge Analyse zweier weiterer Berichte (LBAT 1438,
> −189-03-14; SH1,313, −280-01-30) steht in
> [`REPORT_LBAT1438_SH1_313.md`](REPORT_LBAT1438_SH1_313.md). Huber & De Meis
> (2004) bestätigen dort auch BM 34034 = LBAT 1285 (Rev. 24–28).
>
> **Ergänzung 2:** BM 34034 allein, ohne die Angaben von BM 45745:
> [`REPORT_BM34034.md`](REPORT_BM34034.md). Ohne ΔT-Modell 6 / 15 / 30
> Kandidaten (streng / nominal / großzügig); mit Gezeiten-ΔT bleibt bei
> strenger und nominaler Toleranz nur −135-04-15, bei großzügiger zusätzlich
> +484-01-14.

## 1. Fragestellung

Die Tafel BM 45745 ist ein astronomisches Tagebuch. Sie beschreibt eine
Sonnenfinsternis am 29. eines Monats, „24 UŠ nach Sonnenaufgang". Dabei wurden
Venus, Merkur und die Normalsterne sichtbar, außerdem Jupiter und Mars, die
sich in ihrer Unsichtbarkeitsperiode befanden. Hinzu kommen eine
Mondfinsternis am 15. desselben Monats sowie Planeten- und Mondpositionen
relativ zu Normalsternen. Ein Zieljahrtext (BM 34034) beschreibt dieselbe
Sonnenfinsternis ein zweites Mal, unabhängig, und nennt ausdrücklich die
Totalität.

Geprüft wurde **ergebnisoffen**: Welche Sonnenfinsternisse von −1000 bis +2000
(astronomische Jahreszählung mit Jahr 0) sind mit diesen Angaben vereinbar, und
ist die Lösung eindeutig? Weder die Jahreszahl der Tafel noch eine
traditionelle Datierung geht in die Suche ein. Ein Test im Paket
(`tests/test_blind_search.py`) stellt sicher, dass der Suchcode keine der
fraglichen Jahreszahlen enthält.

## 2. Quellen und Textbestand

Die ausführliche Quellenprüfung steht in [`docs/SOURCES.md`](docs/SOURCES.md).
Der Beobachtungskatalog mit Zeilen, Lücken und Unsicherheiten steht in
[`data/observations_bm45745_bm34034.csv`](data/observations_bm45745_bm34034.csv).

**Einschränkung (ausdrücklich):** Folgende Werke waren nicht zugänglich: die
Primäreditionen (Sachs & Hunger, ADART III, 1996, S. 182–185; Hunger,
ADART VI, 2006, S. 270–271) und die Datierungsstudie von Stephenson & Steele
(JHA 37, 2006). Der Textbestand stützt sich deshalb auf zwei Sekundärwiedergaben
der Übersetzungen: Hunnivári 2011 und Zawilski 2023 (dieser nach Stephenson 1997).
Eine Kollation an der Edition steht aus. Im Einzelnen:

* In BM 45745 Rev. 12' steht „Merkur 4 Ellen oberhalb von […]". Der Sternname
  ist abgebrochen; die Identifikation mit α Tau stammt von Stephenson & Steele.
* Die Venus-Angabe („stationär", nahe β Tau, Nacht des 29.) ist nur als
  Zusammenfassung von Stephenson & Steele überliefert, ohne Zeilennummer und
  ohne Abstand. Die Lage „östlich" ist im zugänglichen Text nicht belegt.
  Der babylonische Tag beginnt bei Sonnenuntergang. „Nacht des 29." liegt also
  *vor* dem Morgen der Finsternis; das Zeitfenster wurde deshalb nach beiden
  Seiten geöffnet.
* **Für „Saturn nahe δ Sco" fand sich in den zugänglichen Quellen kein
  Beleg.** Das Kriterium P3 wird geprüft, aber getrennt ausgewiesen.
* Totalität nennt ausdrücklich nur BM 34034. In BM 45745 folgt sie indirekt
  daraus, dass Sterne und vier Planeten sichtbar waren.
* Die Jahreszahlen der Tafeln (BM 45745: „x75", erste Ziffer unleserlich;
  BM 34034: „Jahr 175", angelegt „für Jahr 194") werden nicht verwendet.

## 3. Daten, Zeitskalen, Verfahren

### 3.1 Ephemeride
Verwendet wird JPL **DE441** (`de441.bsp`, Stand 2020-12-22; Park et al. 2021,
AJ 161:105) als segmentgenauer Auszug für JD 1 355 000 – 2 453 000
(−1003 … +2003). Er enthält Merkur, Venus, das Erde-Mond-Baryzentrum, die
Baryzentren von Mars, Jupiter und Saturn sowie Sonne, Mond und Erde
(`scripts/download_data.py`; SHA-256 in `data/DATA_MANIFEST.csv`).

DE441 besteht aus zwei Teilsegmenten mit der Grenze 1969-07-29. Der Auszug mit
`jplephem` 2.24 setzt die Segmentgrenzen fälschlich auf den angeforderten
Zeitraum. Skyfield wählte dadurch nach 1969 das falsche Segment. Das
Download-Skript korrigiert die Grenzen auf den tatsächlichen Datenbereich; die
Koeffizienten bleiben unverändert.

**Validierung:** Die offizielle JPL-Testdatei `testpo.441` enthält im
Suchzeitraum 17 900 Werte aus beiden Teilsegmenten. Sie werden mit höchstens
3.6·10⁻¹⁵ AE (Position) bzw. 1.4·10⁻¹⁷ AE/d (Geschwindigkeit) reproduziert.

Alle Positionen sind scheinbar und geozentrisch (Lichtlaufzeit, Aberration,
Lichtablenkung) und beziehen sich auf das wahre Äquator- bzw. Ekliptiksystem
des Datums (Skyfield 1.55: Präzession IAU 2006, Nutation IAU 2000A).

### 3.2 Zeitskalen
* Alle Ephemeridenrechnungen laufen in TT. DE441 ist in TDB tabelliert;
  |TDB − TT| < 2 ms.
* ΔT = TT − UT1.
* Kalender: julianisch vor 1582-10-15. Jahre astronomisch (Jahr 0 = 1 v. Chr.).
* 1 UŠ = 4 min (1° Stundenwinkel der Sonne).

### 3.3 Sonnenfinsternisse
1. Alle Neumonde von −1000 bis +2000 werden mit Skyfield `moon_phases` auf
   DE441 bestimmt.
2. Vorauswahl über |β_Mond| < 1.6°. Danach wird die Schattenachse exakt
   berechnet: γ und Zeitpunkt der größten Finsternis (Auflösung 1 s).
   **Validierung** gegen die NASA-Kataloge 1901–2003: alle 234 Finsternisse
   gefunden, |Δt| ≤ 1 s, |Δγ| ≤ 0.0001, keine Typabweichung bei zentralen
   Finsternissen.
3. Die lokalen Umstände werden **direkt aus topozentrischen Vektoren**
   berechnet (WGS84-Beobachter 32.55° N, 35 m): Abstand der Scheibenmitten,
   scheinbare Radien (Mond k = 0.2725076 für Teilphasen und 0.272281 für die
   Totalität; Sonne 959.63″), Magnitude, Kontaktzeiten, Totalitätsdauer und
   Sonnenhöhe. Zeitraster 1 min über ±4.5 h, mit parabolischer Verfeinerung.
   Test: Die Finsternis vom 1999-08-11 war in München und Stuttgart total,
   in Paris nicht.
4. **ΔT ohne Anpassung:** ΔT verschiebt nur die Orientierung der Erde. Ein
   Beobachter in Babylon bei ΔT entspricht einem Beobachter bei ΔT = 0 an der
   effektiven Länge λ_eff = 44.42° − ω·ΔT (ω = 360°·1.00273781/86400 s).
   Jede Finsternis wird auf einem lückenlosen λ_eff-Raster von 0.25°
   ausgewertet; das entspricht 59.8 s ΔT. Das ist eine vollständige,
   modellfreie ΔT-Abtastung. Daraus ergeben sich ΔT-Fenster, in denen ein
   Kriterium erfüllt ist.

### 3.4 Mondfinsternisse
* Betrachtet wird der Vollmond 13 … 16.5 Tage vor der Sonnenfinsternis.
* Schattenradien nach Danjon (Erdradius +1/85); Kontakte P1, U1–U4, P4.
* Sichtbar in Babylon heißt: Während der Kernschattenphase steht der Mond
  geometrisch-topozentrisch über −0.57° und die Sonne unter −0.833°. Geprüft
  wird für **dasselbe** λ_eff (also dasselbe ΔT) wie bei der Sonnenfinsternis.
* **Validierung:** 149 Kernschatten-Mondfinsternisse 1901–2003 weichen in der
  Magnitude höchstens um 0.0002 von NASA ab.
* Test: Die Mondfinsternis vom 2000-01-21 war in New York sichtbar, in Tokio
  nicht.

### 3.5 Sterne und Planeten
Die Normalsterne stammen aus Hipparcos New Reduction (I/311), mit
Eigenbewegung und Parallaxe; die Radialgeschwindigkeit wird 0 gesetzt. Für
jede Epoche werden sie ins Ekliptiksystem des Datums transformiert. Tests:

* Aldebaran J2000 auf < 1″ genau;
* Eigenbewegung über 3000 Jahre auf 1 % genau;
* Präzession 41.9° ± 0.3° in 3000 Jahren.

Planet und Stern werden immer im selben System verglichen, sodass
Präzessionsfehler herausfallen. Sternörter je Epoche stehen in
`results/star_positions.csv` (alle 250 Jahre und zu jedem Finalisten).

Die Sichtbarkeit der Planeten folgt einer vereinfachten Bogensicht: Ein Planet
gilt als sichtbar, wenn er über dem Horizont steht, während die Sonne
mindestens AV unter dem Horizont ist. AV nach Ptolemaios: Saturn 11°,
Jupiter 10°, Mars 11.5°, Venus 5°, Merkur 10°. Sensitivität: ±2°.

### 3.6 ΔT-Modelle

Zentralwert ± 1σ in s; Low-Drift-Modelle als Band (Quelle: `results/report_tables.md`).

| Jahr | SMHZ2021 | SMH2016-Parabel | MS2004-Parabel | EM2006 | EM2006+ṅ | LowDrift_const | LowDrift_mean | LowDrift_max |
|---|---|---|---|---|---|---|---|---|
| −1000 | 25311 ± 636 | 25617 | 25428 | 25428 | 25315 | −5 … 64 | −433 … 462 | −3925 … 3953 |
| −500 | 16940 ± 430 | 17248 | 17204 | 17204 | 17126 | −5 … 64 | −351 … 379 | −3195 … 3224 |
| 0 | 10441 ± 260 | 10505 | 10580 | 10584 | 10534 | −5 … 64 | −268 … 296 | −2466 … 2494 |
| 500 | 5587 ± 140 | 5386 | 5556 | 5710 | 5683 | −5 … 64 | −185 … 213 | −1737 … 1765 |
| 1000 | 1650 ± 55 | 1892 | 2132 | 1574 | 1562 | −5 … 64 | −102 … 130 | −1007 … 1035 |

* **SMHZ2021:** Morrison, Stephenson, Hohenkerk & Zawilski 2021 (Spline, wie
  in Skyfield implementiert).
* **SMH2016- und MS2004-Parabel:** Langzeitparabeln.
* **EM2006:** Polynome von Espenak & Meeus (NASA), ohne und mit der
  ṅ-Korrektur von NASA.
* **Unsicherheit** der Gezeitenmodelle: σ aus Morrison & Stephenson (2004,
  Tab. 1); vor −500 σ = 0.8 u² s (dokumentierte Annahme). Geprüft wird ΔT ± kσ
  mit k = 1 / 2 / 3 (streng / nominal / großzügig).
* **Low-Drift-Varianten** (Auftrag Punkt 6): ΔT ändert sich höchstens so wenig
  wie seit 1700. Abgeleitet aus SMHZ2021 für 1700–2000: ΔT(1700) = 14.1 s,
  Spannweite −5.0 … 63.8 s, mittlere Rate 0.166 s/a, maximale Rate
  1.459 s/a. Die drei Bänder sind:
  * `const`: ΔT liegt immer in der Spannweite von 1700–2000;
  * `mean`: ΔT(1700) ± mittlere Rate · |y − 1700|;
  * `max`: ΔT(1700) ± maximale Rate · |y − 1700|.

## 4. Kriterien

Die Toleranzen wurden vor der Auswertung festgelegt und für alle Finsternisse
identisch angewandt (`bm45745/criteria.py`). Für Ellen-Angaben gilt
1 KÙŠ = 2.0 … 2.5° plus einem Zusatzspielraum von 1 / 2 / 3°.

| ID | Primärkriterium | streng | nominal | großzügig |
|---|---|---|---|---|
| S1 | in Babylon total bei Tag, für irgendein ΔT | – | – | – |
| S3 | 1. Kontakt 24 UŠ nach Sonnenaufgang, gleiches ΔT | ±4 UŠ | ±8 UŠ | ±15 UŠ |
| L1 | Kernschatten-Mondfinsternis 13–16.5 d zuvor | – | – | – |
| L2 | ihre Kernschattenphase in Babylon sichtbar, gleiches ΔT | – | – | – |
| J | S1 ∧ S3 ∧ L2 bei einem gemeinsamen ΔT | | | |
| P1 | Merkur–α Tau, \|Δλ\| am Abend ≈ 3.5 d vor der Finsternis ± Fenster | ≤1.25°, ±1 d | ≤2.5°, ±1.5 d | ≤5°, ±2.5 d |
| P2 | Venus–β Tau um die Nacht des 29. **und** Venus-Stillstand | ≤2.5°, ±5 d | ≤5°, ±10 d | ≤10°, ±20 d |
| P3 | Saturn–δ Sco (Textbasis nicht verifiziert) | ≤2.5°, ±30 d | ≤5°, ±60 d | ≤10°, ±90 d |
| P4 | Jupiter und Mars unsichtbar (Bogensicht) | AV−2° | AV | AV+2° |
| ΔT | Modellintervall | ±1σ | ±2σ | ±3σ |

Zusatzkriterien werden nur berichtet, nicht zur Auswahl genutzt:

* S2: Dauer 1.→4. Kontakt = 35 UŠ (BM 45745);
* S4: Dauer 1. Kontakt → Totalität = 18 UŠ (BM 34034);
* P1B: Merkur 4 Ellen nördlich des Sterns;
* P1V: Merkur am Abend sichtbar;
* P2E: Venus östlich der Sonne;
* P5: Venus, Merkur, Jupiter und Mars während der Finsternis über dem Horizont;
* X2: Mond 3½ Ellen westlich von α Lib;
* X3: Mond 3½ Ellen unterhalb von β Lib.

## 5. Ergebnisse

### 5.1 Globale Übersicht
* 37 118 Neumonde, davon 7 670 mit |β| < 1.6°.
* 7 333 Finsternisgeometrien mit |γ| < 1.6, davon 2 266 total, 2 350
  ringförmig und 2 717 partiell. Hybride Finsternisse sind T oder A zugeordnet.
* 3 814 dieser Finsternisse sind am Breitenkreis Babylons bei Tag für
  irgendein ΔT sichtbar.
* **578** können dort total sein (S1).
* Alle Einzelwerte stehen in `results/all_eclipses_criteria.csv` bzw.
  `results/candidates_all.csv`. Die Ablehnungsgründe stehen je Toleranz in der
  Spalte `failed_<tol>`. Abgelehnte Kandidaten sind damit vollständig
  veröffentlicht.

### 5.2 Eindeutigkeit (kumulativ, modellfrei bezüglich ΔT)

Anzahl Finsternisse, die die Kriterien bis zur jeweiligen Zeile gemeinsam
erfüllen (`results/uniqueness_counts.csv`):

| bis Kriterium | streng | nominal | großzügig |
|---|---|---|---|
| S1 (total für irgendein ΔT) | 578 | 578 | 578 |
| + S3 (Zeitangabe) | 50 | 83 | 136 |
| + L1, L2 | 20 | 35 | 62 |
| + J (gemeinsames ΔT) | 12 | 22 | 41 |
| + P1 Merkur–α Tau | 1 | 4 | 8 |
| + P2 Venus–β Tau, stationär | 1 | 1 | 1 |
| + P3 Saturn–δ Sco | 0 | 1 | 1 |
| + P4 Jupiter, Mars unsichtbar | 0 | **1** | **1** |
| nur ΔT-freie Kriterien (L1, P1, P2, P3, P4) | 0 | 1 | 1 |
| alle außer P3 | 0 | 1 | 1 |

Einzeln erfüllen bei nominaler Toleranz: P1 151, P2 7, P3 301 und P4 97
Finsternisse. Die verbleibende Finsternis ist in allen Fällen **E02094**.

### 5.3 Robustheit: Kriterien weglassen
Daten: `results/uniqueness_leave_one_out.csv` und eigene Kombinationen.

| Kriterienmenge | streng | nominal | großzügig |
|---|---|---|---|
| alle (J, L1, P1, P2, P3, P4) | 0 | 1 | 1 |
| ohne P3 (Saturn) | 0 | 1 | 1 |
| ohne P4 und ohne P3 | 1 | 1 | 1 |
| ohne P2 (Venus) und ohne P3 | 0 | 2 (E02094, −193-05-27) | 3 (+ −99-05-07) |
| J, L1, P4 (ohne Merkur, Venus, Saturn) | 0 | 2 | 3 |
| J, L1 (keine Planeten) | 12 | 22 | 41 |
| nur Planeten P1 ∧ P2 (ohne jede Finsternisbedingung) | 1 | 3 | 6 |
| „Magnitude ≥ 0.95" statt Totalität | 0 | 1 | 1 |

**Wertung:** Die Eindeutigkeit ist robust gegen den Wegfall des nicht belegten
Saturn-Kriteriums, des Planeten-Sichtbarkeitsmodells und der Totalitätsbedingung
(Magnitude ≥ 0.95 genügt). Ohne ΔT-Modell hängt sie wesentlich an der
Venus-Angabe P2. Ohne P2 bleibt bei nominaler Toleranz −193-05-27 (E01949) als
Konkurrent. E01949 verlangt aber ΔT ≈ −13 990 … −13 810 s, also einen
**negativen** Wert, der von allen ΔT-Modellen um ~26 000 s (> 80σ) abweicht.
Ebenso verlangt −99-05-07 (E02182) ΔT ≈ 63 500 s.

### 5.4 ΔT-Modelle
Daten: `results/model_summary.csv` und `results/dt_model_evaluation.csv`.

| Modell | streng (±1σ) | nominal (±2σ) | großzügig (±3σ) |
|---|---|---|---|
| SMHZ2021 | J: E02094 | J: E02094 | J: E02094, +484-01-14 |
| SMH2016-Parabel | E02094 | E02094 | E02094, +484-01-14 |
| MS2004-Parabel | E02094 | E02094 | E02094, +484-01-14 |
| EM2006 (mit/ohne ṅ) | E02094 | E02094 | E02094, +484-01-14 |

Die Tabelle zeigt, welche Finsternisse innerhalb des Modellintervalls in
Babylon total sind, zur Zeitangabe passen und eine sichtbare Mondfinsternis
haben. Mit jedem Gezeitenmodell ist das schon **ohne Planetenkriterien** nur
E02094. Bei ±3σ kommt +484-01-14 hinzu; diese Finsternis verfehlt P1, P2 und
P4 deutlich: Merkur steht 141° von α Tau entfernt, Venus 115° von β Tau.

Für E02094 ergeben die Modelle (Zentralwert, Ergebnis am Zentralwert):

| Modell | ΔT | in Babylon | 1. Kontakt |
|---|---|---|---|
| SMHZ2021 | 11 968 s | total, Magnitude 1.012 | 27.0 UŠ nach Sonnenaufgang |
| EM2006 | 12 025 s | total, 1.008 | 26.8 UŠ |
| SMH2016-Parabel | 12 161 s | nicht ganz total, 0.999 | 25.9 UŠ |
| MS2004-Parabel | 12 206 s | nicht ganz total, 0.999 | 25.9 UŠ |

Die beiden Parabeln liegen 4–50 s außerhalb des Totalitätsfensters. Ihre
±1σ-Intervalle überdecken es.

### 5.5 Variante „ΔT ändert sich nur sehr gering (wie seit 1700)"

| Band (um −135) | ΔT-Intervall | Finsternisse mit J (nominal) | davon mit Planetenkriterien |
|---|---|---|---|
| LowDrift_const | −5 … 64 s | −728-03-03 | 0 |
| LowDrift_mean | −290 … 318 s | −728-03-03 | 0 |
| LowDrift_max | −2 663 … 2 691 s | −728-03-03, +484-01-14 | 0 |

Bei großzügiger Toleranz kommt +400-07-08 hinzu. −728-03-03 und +400-07-08
verfehlen P1 bis P4 (Merkur 80–82° von α Tau entfernt). **Unter der
Low-Drift-Hypothese gibt es im Zeitraum −1000 … +2000 keine Sonnenfinsternis,
die mit dem Text vereinbar ist.** Für E02094 ergäbe ΔT ≈ 0 … 65 s in Babylon nur
eine Magnitude von 0.15, mit Beginn rund 99 UŠ nach Sonnenaufgang.

### 5.6 Der verbleibende Kandidat E02094 im Detail
Feinprofil mit 10 s ΔT-Raster: `results/dt_profile_E02094.csv/.png`.

| Größe | Text | Rechnung (E02094) |
|---|---|---|
| Totalität bei Tag in Babylon | total (BM 34034) | für ΔT = 11 257 … 12 157 s; Totalität bis 201 s |
| 1. Kontakt nach Sonnenaufgang | 24 UŠ | 26.1–30.2 UŠ im Totalitätsfenster; 27.0 UŠ bei SMHZ |
| Beginn → Totalität | 18 UŠ (BM 34034) | 15.7–16.3 UŠ |
| Gesamtdauer | 35 UŠ (BM 45745) | 33.4–34.1 UŠ |
| ΔT-Fenster J (±4 / ±8 / ±15 UŠ) | – | 11 737–12 157 / 11 257–12 157 / 11 257–12 157 s |
| Mondfinsternis am 15. | beobachtet | −135-04-01, Mitte 03:34 TT, Kernschatten-Magnitude 0.72 (partiell), Abstand 14.2 d, im ganzen Fenster in Babylon sichtbar |
| Mond „3½ Ellen vor α Lib" | 3½ KÙŠ westlich | Δλ = −7.6° (= 3.5 × 2.17°) |
| Mond „3½ Ellen unter β Lib" | 3½ KÙŠ südlich | Δβ = −9.3° (= 3.5 × 2.65°; nur mit Zusatzspielraum) |
| Merkur, Nacht des 25. | 4 KÙŠ oberhalb [α Tau] | Bei −3.5 d: Δλ = −0.86°, Δβ = +8.3° (= 4 × 2.08°); engste Länge bei −2.4 d; Elongation 21° O, abends sichtbar |
| Venus, Nacht des 29. | stationär, nahe β Tau | 0.30° von β Tau entfernt; Stillstand (Beginn der Rückläufigkeit) 2.4 d **nach** der Finsternis; 31° östlich der Sonne |
| Saturn | (nicht belegt) nahe δ Sco | 4.2° (min. ±60 d), 4.9° am Finsternistag |
| Jupiter | unsichtbar | 1.1° von der Sonne entfernt: unsichtbar |
| Mars | unsichtbar | 18.5° westlich der Sonne: unsichtbar bei AV = 11.5°, **sichtbar bei AV = 9.5°** (streng) |
| Planeten während der Finsternis | sichtbar | Venus 20°, Merkur 26°, Jupiter 35°, Mars 44° über dem Horizont |

Zwei weitere Angaben, die nicht als Kriterium verwendet wurden, sind
qualitativ ebenfalls vereinbar:

* BM 34034 „machte 8 Finger": Bei 12 Fingern = voller Durchmesser entspricht
  das ≈ 0.67, gerechnet sind 0.72.
* „1 bēru (2 h) vor Sonnenaufgang": Mit ΔT ≈ 12 000 s liegt die
  Finsternismitte bei ≈ 03:10 Ortszeit.

### 5.7 Knappste übrige Kandidaten
Daten: `results/finalists.csv`.

| ID | Datum (TT) | erfüllt (streng/nominal/großzügig, von 9) | scheitert nominal an |
|---|---|---|---|
| E01949 | −193-05-27 | 5 / 7 / 8 | P2 (Venus 41° von β Tau), P3; benötigt ΔT ≈ −13 900 s |
| E02182 | −99-05-07 | 4 / 4 / 7 | S3, J, P1, P2, P3; benötigt ΔT ≈ 63 500 s |
| E03610 | +484-01-14 | 5 / 6 / 6 | P1, P2, P4 |
| E02138 | −117-04-26 | 4 / 6 / 6 | P2, P3, P4 |
| E06597 | +1706-05-12 | 4 / 6 / 6 | P2, P3, P4 |

Die Übersicht über alle Finsternisse zeigt `results/criteria_timeline.png`.

### 5.8 Unter welchen Annahmen kämen +400-07-08 oder +484-01-14 in Frage?
Detailprüfung mit `scripts/inspect_candidates.py`: Stellung aller Planeten und
des Mondes zu allen 32 Normalsternen, feines ΔT-Profil. Daten:
`results/candidate_inspection_*.csv`. Die Tabelle nennt, was man jeweils
zusätzlich annehmen müsste.

| Textangabe | +400-07-08 (E03404) | +484-01-14 (E03610) |
|---|---|---|
| Totalität in Babylon | nur für ΔT = −300 … +530 s, also nur unter der Low-Drift-Hypothese; Gezeitenmodelle (6 270–6 690 s): Magnitude 0.74, Beginn vor Sonnenaufgang | für ΔT = 1 370 … 6 610 s; Gezeitenmodelle (5 520–5 870 s) liegen darin |
| 1. Kontakt 24 UŠ nach Aufgang | 11–14 UŠ | 9–11 UŠ bei den Gezeitenmodellen; 24 ± 8 UŠ nur für ΔT ≤ 4 500 s (≥ 7σ unter den Modellen) |
| Dauern 18 / 35 UŠ | 14.0–14.6 / 29.9–30.7 UŠ | 17–21 / 37–42 UŠ |
| Venus, Merkur, Mars während der Finsternis sichtbar | Venus −13°, Merkur −3°, Mars −26° **unter** dem Horizont | Venus, Merkur, Mars über dem Horizont |
| Jupiter und Mars unsichtbar, während der Finsternis sichtbar | Jupiter 26° W und Mars 50° O, beide sichtbar | Jupiter in Opposition (die ganze Nacht sichtbar) und während der Finsternis 33° **unter** dem Horizont; Mars 31° O, sichtbar |
| Mondfinsternis am 15. (Max.-Phase 15 UŠ, Aufhellung 18 UŠ; BM 34034 „8 Finger") | Kernschatten-Magnitude nur 0.018, Kernschattenphase insgesamt 32 min | Magnitude 0.71, passend |
| Mond 3½ Ellen vor α Lib | Mond bei β Cap, 68° von α Lib entfernt | Mond bei η/θ Cnc, 104° von α Lib entfernt |
| Merkur 4 Ellen oberhalb [Stern], Abend des 25. | Merkur bei α Leo (Δλ −0.1°), aber 2.0° **unterhalb**, 5 d vor der Finsternis | Merkur Morgenstern (25° W); kein Normalstern näher als 15° in Länge |
| Venus stationär nahe β Tau | Venus 80° von β Tau entfernt (nächster Normalstern θ Leo, 8° südlich); kein Stillstand innerhalb ±60 d | Venus 115° von β Tau entfernt (bei δ/γ Cap, 9° nördlich), 9° von der Sonne; Stillstand 15 d vorher |
| (Saturn nahe δ Sco, unbelegt) | Saturn 53° entfernt | erfüllt (5.0°; nahe α Sco) |

**Folgerung:** Für keine der beiden Finsternisse genügt es, nur die
Merkur- oder Venus-Angabe anders zu lesen oder zu verwerfen.

* **+400-07-08** setzt die Low-Drift-Hypothese voraus (ΔT ≈ 0 statt
  ≈ 6 500 s). Zusätzlich müsste man mehrere Angaben für falsch halten:
  * die Sichtbarkeit von Venus, Merkur und Mars während der Finsternis,
  * die Unsichtbarkeit von Jupiter und Mars,
  * die Venus-Angabe,
  * die Lage des Mondes bei α Lib,
  * Größe und Phasendauern der Mondfinsternis.
  Ein Detail passt auffällig: Merkur steht in Länge genau bei Regulus. Das
  setzt aber eine andere Ergänzung des abgebrochenen Sternnamens voraus und
  widerspricht „4 Ellen oberhalb".
* **+484-01-14** verträgt sich mit den Gezeitenmodellen nur bei großzügiger
  Toleranz (±3σ, ±15 UŠ). Es scheitert unabhängig von Merkur und Venus an zwei
  weiteren Stellen:
  * Jupiter steht in Opposition und ist während der Finsternis unter dem
    Horizont.
  * Bei der Mondfinsternis steht der Mond im Krebs statt bei α Lib.
  Beide Angaben stehen im erhaltenen Text von BM 45745 (Rev. 6'–8' und 14').
  Sie gehen nicht auf die Lesung von Stephenson & Steele zurück.

## 6. Abschließender Vergleich mit historischen Datierungen

Dieser Vergleich wurde erst nach der blinden Auswertung durchgeführt
(`scripts/compare_historical.py`).

| Hypothese | Finsternis | erfüllt (s/n/g) | Rang (nominal) | Ergebnis |
|---|---|---|---|---|
| Etabliert: 15. April 136 v. Chr. | E02094, −135-04-15 09:28 TT | 7 / 9 / 9 | **1 von 7 333** (einzig) | identisch mit dem blind gefundenen Kandidaten |
| Hunnivári 2011: 21. April 125 n. Chr. | E02761, +125-04-21 10:04 TT | 3 / 3 / 3 | 53 (400 Finsternisse gleich gut oder besser) | scheitert an S3/J, P1, P2, P3, P4 |

Zur Alternative 125 n. Chr. im Einzelnen:

* Total in Babylon nur für ΔT = 8 388 … 8 448 s; alle Modelle liegen bei
  9 069 … 9 353 s.
* Der erste Kontakt läge rund 52 UŠ nach Sonnenaufgang statt 24 UŠ.
* Merkur stünde 30° von α Tau entfernt, Venus 12.5° von β Tau, ohne
  Stillstand innerhalb von ±45 d.
* Saturn stünde 58° von δ Sco entfernt; Jupiter wäre 29° westlich und
  Mars 32° östlich der Sonne, also beide sichtbar.

Die etablierte Datierung ist also das Ergebnis der Suche, nicht ihre
Voraussetzung. Das Ergebnis ist aber nicht völlig unabhängig von früherer
Forschung (siehe 7.2).

## 7. Was berechnet und validiert wurde – und was nicht

### 7.1 Tatsächlich ausgeführt
* Download und Prüfsummen aller Eingangsdaten.
* DE441-Validierung gegen `testpo.441` (17 900 Werte).
* NASA-Abgleich für 234 Sonnen- und 149 Mondfinsternisse aus 1901–2003.
* Vollständige Suche über 7 333 Finsternisse ohne Fehler.
* Lückenlose ΔT-Abtastung; Auswertung von acht ΔT-Modellen bzw. -Bändern.
* Leave-one-out-Sensitivität und drei Toleranzsätze.
* 295 automatisierte Tests, alle bestanden (`python -m pytest`).

### 7.2 Nicht ausgeführt / Grenzen
1. **Kein Zugriff auf die Primäreditionen** (ADART III und VI) und auf
   Stephenson & Steele (2006). Die Zeilenangaben stammen aus
   Sekundärwiedergaben und sind nicht kollationiert.
2. **Mögliche Zirkularität:** Zwei Angaben wurden von Forschern ergänzt bzw.
   zusammengefasst, die die Datierung 136 v. Chr. bereits kannten: der Stern
   α Tau bei Merkur und die Venus-Angabe (Stephenson & Steele). Abschnitt 5.3
   beziffert, wie viel Eindeutigkeit ohne diese Angaben übrig bleibt. Mit
   ΔT-Modellen reichen Sonne, Zeitangabe und Mondfinsternis; ganz ohne
   ΔT-Modell braucht es die Venus-Angabe oder das unbelegte Saturn-Kriterium.
3. **Saturn nahe δ Sco** ist nicht belegt (P3). Auch die Lage „östlich" der
   Venus ist im zugänglichen Text nicht belegt; sie ist rechnerisch
   erfüllt (31° O).
4. **Vereinfachtes Sichtbarkeitsmodell** (feste Bogensicht, keine Extinktion
   und keine Helligkeitsabhängigkeit). Das Mars-Ergebnis für E02094 hängt
   daran: unsichtbar bei 11.5°, sichtbar bei 9.5°.
5. **Ellen in Grad** (2.0–2.5°) sind Literaturwerte, die nicht an der Quelle
   geprüft wurden. Richtungsbegriffe („vor/oberhalb") sind ekliptikal
   interpretiert.
6. **ΔT-Unsicherheiten:** Die σ-Werte von MS2004 wurden für alle
   Gezeitenmodelle verwendet; vor −500 gilt die Faustregel 0.8 u². Eine
   eventuelle ṅ-Differenz zwischen DE441 und den ΔT-Modellen wurde nur für
   EM2006 (NASA-Korrektur) berücksichtigt; ihr Effekt (~60 s um −135) ist
   kleiner als σ.
7. Babylon wurde als Punkt angenommen (32.55° N, 44.42° E). Die Ausdehnung
   der Stadt (wenige km) wurde nicht variiert; sie ist klein gegen die Breite
   der ΔT-Fenster (900 s ≙ 3.8° Länge).
8. **Raster:** ΔT-Fenster im Hauptlauf sind auf ±30 s genau, Feinprofile auf
   ±5 s. Hybride Finsternisse werden global nicht gesondert klassifiziert; für
   die lokale Auswertung spielt das keine Rolle.
9. Die Mondfinsternis-Größe und die Zeitangaben der Mondfinsternis wurden
   nicht als Kriterien verwendet, weil die beiden Texte hier schwer vereinbar
   bzw. beschädigt sind.

## 8. Reproduktion

```bash
.venv/bin/python scripts/download_data.py
.venv/bin/python -m pytest
.venv/bin/python scripts/run_search.py
.venv/bin/python scripts/analyze_results.py
.venv/bin/python scripts/compare_historical.py
.venv/bin/python scripts/make_report_tables.py
```

Softwareversionen: Python 3.9.6, numpy 2.0.2, scipy 1.13.1, pandas 2.3.3,
skyfield 1.55, jplephem 2.24 (`requirements.txt`).

## Literatur

* Espenak, F. & Meeus, J. (2006): *Five Millennium Canon of Solar Eclipses*. NASA/TP-2006-214141; ΔT-Polynome: eclipse.gsfc.nasa.gov/SEcat5/deltatpoly.html
* Hunger, H. (2006): *Astronomical Diaries and Related Texts from Babylonia* VI. Wien. (nicht eingesehen)
* Hunnivári, Z. (2011): Astronomical dating of Babylonian texts describing the total solar eclipse of „AE 175/SE 239". seleucidcode.com (PDF).
* Morrison, L. V. & Stephenson, F. R. (2004): Historical values of the Earth's clock error ΔT and the calculation of eclipses. *JHA* 35, 327–336.
* Morrison, L. V., Stephenson, F. R., Hohenkerk, C. Y. & Zawilski, M. (2021): Addendum 2020 to „Measurement of the Earth's rotation: 720 BC to AD 2015". *Proc. R. Soc. A* 477: 20200776. (Spline über Skyfield verwendet; Publikation nicht eingesehen)
* Park, R. S., Folkner, W. M., Williams, J. G. & Boggs, D. H. (2021): The JPL Planetary and Lunar Ephemerides DE440 and DE441. *AJ* 161, 105.
* Sachs, A. J. & Hunger, H. (1996): *Astronomical Diaries and Related Texts from Babylonia* III. Wien. (nicht eingesehen)
* Stephenson, F. R. (1997): *Historical Eclipses and Earth's Rotation*. Cambridge. (nicht eingesehen)
* Stephenson, F. R. & Steele, J. M. (2006): Astronomical dating of Babylonian texts describing the total solar eclipse of S.E. 175. *JHA* 37, 55–69. (nicht eingesehen)
* Stephenson, F. R., Morrison, L. V. & Hohenkerk, C. Y. (2016): Measurement of the Earth's rotation: 720 BC to AD 2015. *Proc. R. Soc. A* 472: 20160404.
* van Leeuwen, F. (2007): Validation of the new Hipparcos reduction. *A&A* 474, 653.
* Zawilski, M. (2023): Ancient Reports of Eclipses and Occultations. *Journal for Occultation Astronomy* 2023-2, 7–9.
