# Zwei weitere babylonische Sonnenfinsternisberichte mit Planetenangaben

**Ergänzungsbericht** zu [`REPORT.md`](REPORT.md) · 2026-11-20

Die Analyse folgt demselben Verfahren wie für BM 45745:

* alle 7 333 Sonnenfinsternisse von −1000 bis +2000 auf DE441-Basis,
* keine Jahreszahlen oder Daten in den Suchkriterien,
* lückenlose ΔT-Abtastung (Raster 60 s),
* danach Prüfung gegen acht ΔT-Modelle bzw. -Bänder, einschließlich der
  Low-Drift-Variante,
* erst am Ende der Vergleich mit den etablierten Datierungen.

Code: `bm45745/events.py`, `scripts/run_events.py`, `scripts/analyze_events.py`,
`scripts/compare_events_historical.py`. Ergebnisse liegen in
`results/events/B_LBAT1438/` und `results/events/C_SH1_313/`.

## Zusammenfassung

| | Bericht B: LBAT 1438 (+ Mondfinsternis LBAT 1437) | Bericht C: Tagebuch SH1,313 |
|---|---|---|
| Etablierte Datierung | 14. März 190 v. Chr. (−189-03-14) | 30. Januar 281 v. Chr. (−280-01-30) |
| Erfüllen alle Primärkriterien, ΔT frei (streng / nominal / großzügig) | 1 / 10 / 42 | 159 / 539 / 1 120 |
| Davon mit Gezeiten-ΔT-Modell (±1σ / ±2σ / ±3σ, SMHZ2021) | 0 / **1** / 2 | 4 / 14 / 38 |
| Etablierte Datierung darunter? | ja; bei nominaler Toleranz und Gezeitenmodell **als einzige** | ja, aber **nicht eindeutig** |
| Mit den Zusatzangaben des Textes | eindeutig, auch ohne ΔT-Modell (Mond 2 Ellen vor γ Vir) | 3 / 8 / 17 Kandidaten bleiben |
| Low-Drift-Hypothese (ΔT nur so variabel wie seit 1700) | würde **+759-04-02** ergeben; das widerspricht allen drei Zusatzangaben zur Mondfinsternis | würde u. a. +1622-11-03 und +1872-06-06 ergeben; −280 ist dann ausgeschlossen |

**Wertung:**

* Bericht B wird durch die Rechnung **bestätigt**, sofern man ein
  Gezeiten-ΔT-Modell zugrunde legt oder die Angaben zur Mondfinsternis
  14 Tage zuvor mit einbezieht. Strenge Toleranzen erfüllt das Datum
  −189-03-14 nicht. Die gerechnete Größe ist 0.78 statt „über ein Drittel“,
  Mars geht schon im Anstieg auf, nicht erst gegen Ende der Aufhellung.
  Dasselbe stellen Huber & De Meis fest.
* Bericht C ist allein **nicht trennscharf**. Er ist mit −280-01-30 sehr gut
  vereinbar (Bedeckung bei Sonnenaufgang 0.17 ≙ 2 Finger), datiert sich aber
  nicht selbst. Die Datierung dieses Tagebuchs beruht daher auf dem
  Kalenderdatum und dem übrigen Tagebuchinhalt, nicht auf der Finsternis.

---

## 1. Quellen

Den Wortlaut beider Berichte liefert **Huber & De Meis (2004)**, *Babylonian
Eclipse Observations from 750 BC to 1 BC* (frei als PDF; Kopie in
`data/sources_raw/huber_de_meis_2004.pdf`). Das Buch enthält Transliteration,
Übersetzung und Zeilennummern, gestützt auf die Editionen Sachs & Hunger
(ADART I–III) und Hunger (ADART V).

Stephenson (1997, S. 133/135), die Seitenangaben aus der Anfrage, war nicht
zugänglich. Die Primäreditionen wurden ebenfalls nicht eingesehen.
Beobachtungskataloge:
[`data/observations_event_B_lbat1438.csv`](data/observations_event_B_lbat1438.csv) und
[`data/observations_event_C_sh1_313.csv`](data/observations_event_C_sh1_313.csv).

**Nebenergebnis für BM 45745:** Huber & De Meis bestätigen die Gleichsetzung
BM 34034 = LBAT 1285. Die Sonnenfinsternis steht dort auf Rev. 24–28; der
Tagebuchtext steht in SH3,185, Z. 13'–15', mit „[dele]-bat" (Venus,
teilweise ergänzt). Beides ist im Katalog von BM 45745 nachgetragen.

### Bericht B: LBAT 1438 (= ADART V S. 63), Parallele SH2,315
| Zeile | Inhalt (Paraphrase) | Kriterium |
|---|---|---|
| 1–2 | Jahr 121, König Antiochos, Monat XII 29: Sonnenfinsternis | nicht verwendet |
| 3 | Beginn auf der Nordwestseite | PA (Zusatz) |
| 4 | in 15 UŠ … über ein Drittel der Scheibe verfinstert | S1 (Größe), O (Zusatz) |
| 5–6 | Aufhellung in 15 UŠ von Nordwest nach Ost | C (Zusatz) |
| 7 | 30 UŠ Gesamtdauer | D |
| 9 | Venus, Merkur und Saturn [standen da] (Verb ergänzt) | PV |
| 10 | gegen Ende der Aufhellung ging Mars auf (SH2,315: „während der Aufhellung") | PM |
| 11–12 | die übrigen Planeten (also Jupiter) standen nicht da | PJ |
| 12–13 | 30 UŠ (1 bēru) nach Sonnenaufgang | S3 |
| LBAT 1437 Obv. 1–6 | XII 15: Mondfinsternis, nach 20 UŠ ganz bedeckt | L1 (total), L2 |
| LBAT 1437 Obv. 12 – Rev. 2 | Jupiter, Venus, [Saturn] standen da; Merkur ging während des Anstiegs auf; die übrigen nicht | X2 (Zusatz) |
| LBAT 1437 Rev. 3–5 | 2 Ellen vor γ Vir verfinstert; 1 bēru vor Sonnenaufgang; ging verfinstert unter | X1, X3 (Zusatz) |

„Standen da" bedeutet über dem Horizont, nicht gesehen. Huber merkt an, dass
die Planeten bei Tag natürlich unsichtbar waren. LBAT 1437 nennt er „schlecht
erhalten, Lesungen unsicher".

### Bericht C: Tagebuch SH1,313 (ADART I S. 313)
| Zeile | Inhalt (Paraphrase) | Kriterium |
|---|---|---|
| 9 | 29.: Sonnen[finsternis]; als sie aufging, waren 2 Finger auf der Südseite verfinstert | S1 (Größe bei Aufgang 2/12), PA (Zusatz) |
| 9–10 | in 6 UŠ Tageszeit [machte sie …] (Ergänzung) | S3 (größte Phase 6 UŠ nach Aufgang, Deutung nach Huber) |
| 10 | … 20 UŠ Tageszeit Anstieg und Aufhellung | S4 (Ende 20 UŠ nach Aufgang) |
| 10 | während der Finsternis Mars, Venus … [abgebrochen] | P (über dem Horizont) |
| SH1,309+311, Z. 5 | 15.: Wolken, nicht beobachtet; „Mondfinsternis, die vorüberging" | L0 (Zusatz, nur Existenz) |

## 2. Kriterien und Toleranzen

Alle zeitabhängigen Angaben werden bei **einem gemeinsamen ΔT** verknüpft
(Fenster J).

**Bericht B:**

| | streng | nominal | großzügig |
|---|---|---|---|
| S1: größte Phase | 1/3 … 2/3 | 1/3 … < 1 | 0.25 … < 1 |
| Zeiten (S3, D) | ±4 UŠ | ±8 UŠ | ±15 UŠ |
| PV, PJ: Planeten-Horizont | zu Beginn, Maximum und Ende | im Maximum | zu irgendeinem dieser Zeitpunkte |
| PM: Marsaufgang | in der Aufhellung | während der Finsternis | ±7.5 UŠ um die Finsternis |
| L1: Mondfinsternis | total | total | Kernschatten ≥ 0.5 |

**Bericht C:**

| | streng | nominal | großzügig |
|---|---|---|---|
| S1: Bedeckung bei Sonnenaufgang | 1.5 … 2.5 Finger | 1 … 3 Finger | > 0 … 4 Finger |
| Zeiten (S3, S4) | ±4 UŠ | ±8 UŠ | ±15 UŠ |
| P: Mars und Venus über dem Horizont | bei Aufgang und Ende | zur Mitte | irgendwann |

Für ΔT gilt wie bei BM 45745: ±1σ / ±2σ / ±3σ, dazu die Low-Drift-Bänder.

## 3. Ergebnisse Bericht B (LBAT 1438)

### 3.1 Kumulative Eindeutigkeit (ΔT frei; `uniqueness_cumulative.csv`)
| bis Kriterium | streng | nominal | großzügig |
|---|---|---|---|
| S1 partiell, Größe passend | 2 956 | 2 971 | 3 191 |
| + S3 Beginn 30 UŠ nach Aufgang | 950 | 1 793 | 2 156 |
| + D Dauer 30 UŠ | 471 | 1 176 | 2 038 |
| + PV Venus, Merkur, Saturn oben | 165 | 596 | 1 396 |
| + PJ Jupiter unten | 68 | 300 | 870 |
| + PM Mars geht auf | 8 | 72 | 259 |
| + L1 Mondfinsternis total, 14 d zuvor | 1 | 10 | 50 |
| + L2 diese in Babylon sichtbar | 1 | **10** | 42 |

Die 10 nominalen Treffer verlangen sehr unterschiedliche ΔT-Werte. Nur einer
liegt innerhalb von 3σ eines Gezeitenmodells: **E01959 = −189-03-14**,
ΔT-Fenster 11 499 … 14 491 s (SMHZ2021: 12 631 ± 326 s). Die nächsten
Kandidaten liegen 20σ, 31σ und 45σ daneben:

* −873-12-07,
* +759-04-02 (bei ΔT ≈ 0),
* −930-01-17.

Der einzige strenge Treffer, +1468-02-23, verlangt ΔT ≈ 51 000 s.

### 3.2 ΔT-Modelle (`model_summary.csv`)
| Modell | streng | nominal | großzügig |
|---|---|---|---|
| SMHZ2021, SMH2016, MS2004, EM2006 (±ṅ) | – | **−189-03-14** | −189-03-14, −804-04-02 |
| LowDrift_const / _mean | – | +759-04-02 | +759-04-02 |
| LowDrift_max | – | +759-04-02, −930-01-17 | + −898-04-21, +484-01-14 |

Zu −804-04-02 bei großzügiger Toleranz: Die Mondfinsternis ist nicht ganz
total (0.97), der Mond steht 18° von γ Vir entfernt, und Jupiter ist zu
Beginn über dem Horizont.

### 3.3 Zusatzangaben aus LBAT 1437 (Mondfinsternis)
Von den 10 nominalen Treffern erfüllt **nur −189-03-14** zusätzlich:

* X1: Mond 4.3° westlich von γ Vir, also 2 Ellen „vor" γ Vir;
* X2: Jupiter, Venus und Saturn über dem Horizont, Mars darunter, Merkur geht
  während des Anstiegs auf;
* X3: der Mond geht verfinstert unter.

X1 ist ΔT-unabhängig. Damit ist Bericht B **auch ohne ΔT-Modell eindeutig**.
Das gilt bei nominaler Toleranz; bei großzügiger Toleranz bleiben mit X1 vier
Kandidaten.

### 3.4 Der Kandidat −189-03-14 im Detail
Werte im Zentrum des Fensters, ΔT ≈ 13 000 s.

| Text | Rechnung |
|---|---|
| Beginn 30 UŠ nach Sonnenaufgang | 29.5 UŠ |
| über ein Drittel verfinstert | Größe 0.80 (bei den Modellwerten 0.78) |
| 15 UŠ Anstieg / 15 UŠ Aufhellung / 30 UŠ gesamt | 17.7 / 19.1 / 36.7 UŠ |
| Beginn auf der Nordwestseite | Positionswinkel 246° (Südwest), **nicht erfüllt** |
| Venus, Merkur, Saturn standen da | Höhe zu Beginn / Ende: 37°/35°, 29°/43°, 31°/12° |
| Jupiter nicht | −18° / −45° |
| Mars ging gegen Ende der Aufhellung auf | Mars geht zwischen Beginn (−7°) und Ende (+23°) auf, aber schon im **Anstieg**; streng nicht erfüllt (so auch Huber: Aufgang 8.59 Ortszeit) |
| Mondfinsternis XII 15, ganz bedeckt | −189-02-28 06:24 TT, Kernschatten 1.04 (Totalität 34 min), 14.2 d vorher, sichtbar |

Unter der Low-Drift-Hypothese (ΔT ≈ 0) wäre am −189-03-14 in Babylon keine
Finsternis zu sehen gewesen.

## 4. Ergebnisse Bericht C (SH1,313)

### 4.1 Kumulative Eindeutigkeit (ΔT frei)
| bis Kriterium | streng | nominal | großzügig |
|---|---|---|---|
| S1 Sonne geht verfinstert auf, Bedeckung passend | 2 212 | 2 319 | 2 506 |
| + S3 größte Phase 6 UŠ nach Aufgang | 1 053 | 2 258 | 2 506 |
| + S4 Ende 20 UŠ nach Aufgang | 755 | 1 668 | 2 442 |
| + P Mars und Venus über dem Horizont | 159 | 539 | 1 120 |

Insgesamt können 2 531 Finsternisse in Babylon bei Sonnenaufgang bereits im
Gang sein, je nach ΔT.

### 4.2 Mit ΔT-Modellen
Mit SMHZ2021 erfüllen alle Kriterien: 4 / 14 / 38 Finsternisse (streng /
nominal / großzügig). Die übrigen Gezeitenmodelle liefern ähnliche Zahlen.
Bei strenger Toleranz sind das:

* −280-01-30,
* −114-08-19,
* +705-02-28,
* +1622-11-03.

Mit den Zusatzangaben „Südseite“ und „Mondfinsternis 14 d zuvor vorhanden“
bleiben bei strenger Toleranz **3** (+705 fällt heraus, weil der bedeckte Teil
im Norden liegt). Bei nominaler Toleranz bleiben 8, bei großzügiger 17.
**Bericht C ist damit nicht eindeutig datierbar.**

### 4.3 Der Kandidat −280-01-30 im Detail
| Text | Rechnung (ΔT ≈ 13 700 s; SMHZ2021 13 811 ± 354 s) |
|---|---|
| ging verfinstert auf, 2 Finger (≈ 0.17) | Bedeckung bei Sonnenaufgang 0.173 |
| Südseite | Positionswinkel 180° (Süd) |
| 6 UŠ (größte Phase) | 3.7 UŠ |
| 20 UŠ Tageszeit (Ende) | 15.9 UŠ |
| Mars, Venus während der Finsternis | Mars 15°–24°, Venus 30°–36° über dem Horizont |
| Mondfinsternis „vorübergehend", nicht beobachtet | −280-01-16: Kernschatten 0.09, Halbschatten 1.10 |
| ΔT-Fenster (streng / nominal) | 13 294 … 13 713 / 12 935 … 14 551 s; alle Gezeitenmodelle liegen innerhalb ±2σ |

Bei ΔT ≈ 0 (Low-Drift) wäre die Finsternis am −280-01-30 bei Sonnenaufgang
nicht im Gang gewesen (größte Phase bei Tag 0.50). Der Text wäre dann nicht
erfüllt.

## 5. Grenzen
* Primäreditionen und Stephenson (1997) nicht eingesehen; Text nach Huber &
  De Meis (2004).
* Deutungen, die das Ergebnis beeinflussen:
  * „standen da" = über dem Horizont;
  * „30 UŠ nach Sonnenaufgang" = Beginnzeit;
  * „in 6 UŠ" = größte Phase (ergänzte Stelle);
  * „20 UŠ Tageszeit" = Ende nach Sonnenaufgang;
  * Finger = 1/12 des Durchmessers.
* Richtungsangaben werden äquatorial gedeutet (Positionswinkel); ihr
  babylonischer Bezug ist unsicher. Deshalb sind sie nur Zusatzkriterien.
* Planetenhöhen werden mit festen RA/Dec zum Finsterniszeitpunkt und
  Sternzeit-Fortschreibung gerechnet. Test gegen Skyfield: Abweichung
  < 0.15° innerhalb von 2 h.
* Bei Bericht B ist die Größenangabe der härteste Widerspruch: gerechnet 0.78
  statt „über ein Drittel". Babylonische Größenschätzungen bei
  Sonnenfinsternissen gelten als grob.
* 299 automatisierte Tests bestehen, darunter neue Tests für
  Sonnenaufgangsgrößen, Positionswinkel und Planetenhöhen.

## 6. Reproduktion
```bash
.venv/bin/python scripts/run_events.py          # ~12 min mit 8 Kernen
.venv/bin/python scripts/analyze_events.py
.venv/bin/python scripts/compare_events_historical.py
```
Voraussetzung: Die Ergebnisse von `scripts/run_search.py` liegen vor
(globale Finsternisliste und Mondphasen).

## Literatur (zusätzlich)
* Huber, P. J. & De Meis, S. (2004): *Babylonian Eclipse Observations from 750 BC to 1 BC*. IsIAO / Mimesis, Rom/Mailand. PDF: webspace.science.uu.nl/~gent0113/eclipse/downloads/huber_de_meis_2004.pdf
* Hunger, H. (2001): *Astronomical Diaries and Related Texts from Babylonia* V. Wien. (nicht eingesehen)
* Sachs, A. J. & Hunger, H. (1988, 1989): *Astronomical Diaries …* I, II. Wien. (nicht eingesehen)
* Stephenson, F. R. (1997): *Historical Eclipses and Earth's Rotation*, S. 133, 135. (nicht eingesehen)
