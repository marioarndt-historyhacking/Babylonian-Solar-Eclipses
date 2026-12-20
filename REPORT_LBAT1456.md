# LBAT 1456 – vierter Sonnenfinsternisbericht mit Planetenangaben

**Ergänzungsbericht** zu [`REPORT.md`](REPORT.md) und
[`ZUSAMMENFASSUNG_SOFI_PLANETEN.md`](ZUSAMMENFASSUNG_SOFI_PLANETEN.md) · 2026-12-20

Das Verfahren ist dasselbe wie bei BM 45745, LBAT 1438, SH1,313 und BM 34034:

* alle 7 333 Sonnenfinsternisse von −1000 bis +2000 auf DE441-Basis,
* keine Jahreszahl in den Suchkriterien,
* lückenlose ΔT-Abtastung von −20 000 bis +66 164 s (Raster 60 s),
* danach Prüfung gegen acht ΔT-Modelle bzw. -Bänder, einschließlich der
  Low-Drift-Variante,
* erst am Ende der Vergleich mit der Datierung von Steele (2000): 30. Juni
  10 v. Chr. (−9-06-30).

Code:
- `bm45745/events.py` (`evaluate_event_e`, `sirius_visible`, `kur_values`);
- `scripts/run_events.py --event E_LBAT1456`;
- `scripts/analyze_events.py E_LBAT1456`;
- `scripts/compare_events_historical.py E_LBAT1456`.

Ergebnisse liegen in `results/events/E_LBAT1456/`.

## Zusammenfassung

| | Ergebnis |
|---|---|
| Erfüllen alle Primärkriterien, ΔT frei (streng / nominal / großzügig) | 43 / 193 / 498 |
| zusätzlich Sirius unsichtbar, ΔT frei | 6 / 35 / 87 |
| mit Gezeiten-ΔT-Modell | 1 (+349-04-04) / 4–5 / 16–19 |
| mit Gezeiten-ΔT-Modell **und** Sirius unsichtbar | 0 / **1 (−9-06-30)** / 3–4 |
| Low-Drift-Hypothese (ΔT so wenig variabel wie seit 1700) | streng: **−754-07-16** (ringförmig) erfüllt alle Primärkriterien und Sirius |
| −9-06-30 bei strenger Toleranz | scheitert an der Gesamtdauer (40 statt 48 UŠ) |

**Wertung.**

1. **LBAT 1456 lässt sich ohne ΔT-Modell nicht datieren.** Wie bei LBAT 1438
   und SH1,313 nennt der Text nur, welche Planeten **über dem Horizont**
   standen, also Venus, Merkur und vielleicht Mars. Ob ein Planet über dem
   Horizont steht, hängt von der Erdrotation und damit von ΔT ab.
   - Ohne ΔT-Modell sondert die Sirius-Angabe nur die Jahreszeit aus. Die 35
     nominalen Treffer liegen alle zwischen Mai und Juli.
2. **Mit Gezeiten-ΔT-Modell, nominaler Toleranz und Sirius bleibt allein
   −9-06-30.** Das ist Steeles Datum. Ohne die Sirius-Angabe bleiben vier bis
   fünf Kandidaten.
3. **Bei strenger Toleranz besteht −9-06-30 nicht.**
   - Die gerechnete Gesamtdauer beträgt etwa 40 UŠ statt 48 UŠ. Ebenso Huber:
     39 UŠ.
   - Die Dauer der größten Phase liegt deutlich unter 2 UŠ. Dieses Kriterium ist
  aber nur ein Zusatzkriterium.
4. **Die Low-Drift-Hypothese führt hier schon bei strenger Toleranz auf einen
   Kandidaten, der auch die meisten Zusatzangaben erfüllt: −754-07-16.** Bei
   den übrigen Berichten traf das nicht zu.
   - Diese Finsternis wäre in Babylon ringförmig gewesen, bei ΔT um 0 s.
   - Sie erfüllt bei strenger Toleranz alle Primärkriterien sowie Sirius,
     Anstieg, Aufhellung, Richtung und KUR.
   - Sie verfehlt Mars über dem Horizont und die Dauer der größten Phase.
   - Die unsichere Lesung „Arsakes(?)“ in Z. 1' spräche gegen dieses Datum,
     denn arsakidische Jahreszählung gibt es erst ab 247 v. Chr. Jahreszahlen
     und Königsnamen werden in der Suche aber bewusst nicht verwendet.

---

## 1. Quelle und Kriterien

**Quelle.** Den Wortlaut liefert Huber & De Meis (2004, S. 174–175):
- Transliteration und Übersetzung nach Hunger, ADART V Nr. 79;
- Huber kommentiert das Datum mit „date?“;
- Steele (2000) hat das Datum bestimmt; seine Arbeit wurde nicht eingesehen.

Den Beobachtungskatalog enthält
[`data/observations_event_E_lbat1456.csv`](data/observations_event_E_lbat1456.csv).

**Primärkriterien** (alle für dasselbe ΔT):

| Kriterium | Text | streng | nominal | großzügig |
|---|---|---|---|---|
| S1 tiefe Finsternis bei Tag | keine Größe erhalten; Planeten, Sirius und „größte Phase“ | total oder ringförmig | Größe ≥ 0.95 | ≥ 0.90 |
| S3 Beginn 1,30 = 90 UŠ vor Sonnenuntergang | Z. 12' | ±4 UŠ | ±8 UŠ | ±15 UŠ |
| D Gesamtdauer 48 UŠ | Z. 10' | ±4 UŠ | ±8 UŠ | ±15 UŠ |
| PV Venus und Merkur über dem Horizont | Z. 5' | zu C1, Maximum und C4 | im Maximum | zu einem dieser Zeitpunkte |

**Zusatzkriterien** (`uniqueness_secondary.csv`):

| Kriterium | Text | Prüfung |
|---|---|---|
| SIR | Z. 6' „Sirius, der untergegangen war, in seiner Nicht-[…]“ | Sirius morgens und abends unsichtbar, Bogensicht 7° / 8.5° / 10°; **ΔT-unabhängig** |
| PM | Z. 5' „Mars (?)“ | Mars über dem Horizont, wie PV |
| O, C | Z. 3' und 9' | Anstieg bzw. Aufhellung je 23 UŠ |
| MX | Z. 4' „2 UŠ [größte Phase]“ | zentrale Phase 2 UŠ ± 0.5 / 1 / 1.5 UŠ |
| PA | Z. 9'–10' „von Nord und West nach Süd und Ost hell“ | Positionswinkel am 4. Kontakt 90–180° (großzügig 45–225°) |
| KUR | Z. 12' „am 28.: 17;30 KUR“ | Sonnenaufgang − Mondaufgang am Morgen des Finsternistages oder am Morgen davor, ±2 / 4 / 6 UŠ |

Dass der Tag „28“ ist, wird nicht ausgewertet.

**Sirius** steht nicht im Sternkatalog des Projekts. Er wird mit den Werten
von HIP 32349 (Hipparcos-Neureduktion) als Skyfield-Stern geführt; die Werte
stehen in `SIRIUS` in `events.py`. Ein Test prüft, dass Sirius in Babylon Ende
Juni unsichtbar und im Januar sichtbar ist.

**Offenlegung.** Die Kriterien wurden nach dem Lesen von Hubers Kommentar
festgelegt. Dieser nennt seine gerechneten Kontaktzeiten für −9-06-30. Die
Toleranzen folgen aber unverändert dem Schema der übrigen Berichte (±4 / 8 /
15 UŠ). Am Zielkandidaten wurde vorab nichts getestet; der Funktionstest lief
an fremden Finsternissen. Dass −9-06-30 bei strenger Toleranz scheitert,
zeigt, dass die Toleranzen nicht auf dieses Datum zugeschnitten sind.

## 2. Ergebnisse

### 2.1 Kumulativ, ΔT frei (`uniqueness_cumulative.csv`)
| bis Kriterium | streng | nominal | großzügig |
|---|---|---|---|
| S1 tiefe Finsternis bei Tag | 1 261 | 1 398 | 1 527 |
| + S3 Beginn 90 UŠ vor Untergang | 116 | 246 | 509 |
| + D Dauer 48 UŠ | 49 | 193 | 498 |
| + PV Venus, Merkur oben | **43** | **193** | **498** |
| + SIR Sirius unsichtbar | 6 | 35 | 87 |
| alle Zusatzkriterien (SEC) | 0 | 6 | 35 |

Die sechs strengen Treffer mit Sirius:
- −754-07-16, −686-05-17, −642-07-09,
- −129-06-08, +1137-05-21, +1712-07-03.

Die sechs nominalen SEC-Treffer verlangen ΔT-Werte, die alle weit außerhalb
der Gezeitenmodelle liegen:
- −780-06-04: −12 600 s;
- −129-06-08: 50 000 s;
- +1137-05-21: 21 000 s;
- +1590-07-31: −8 000 s;
- +1712-07-03: 42 000 s;
- +1730-07-15: 64 000 s.

### 2.2 Mit ΔT-Modellen (`model_summary.csv`, `uniqueness_secondary.csv`)
| | streng | nominal | großzügig |
|---|---|---|---|
| Gezeitenmodelle (SMHZ2021, MS2004, EM2006 ±ṅ) | +349-04-04 | −9-06-30, +29-11-24, +349-04-04, +1750-01-08 | 16–19 |
| SMH2016 | – | statt +1750: +1419-03-26 | 16 |
| Gezeitenmodelle + Sirius | – | **−9-06-30** | −9-06-30, +418-07-19, +1748-07-25 (SMHZ2021 und EM2006 mit ṅ auch −856-07-04) |
| LowDrift_const / _mean | −754-07-16 (_mean auch +464-07-20) | 6 bzw. 8 | 18 bzw. 21 |
| LowDrift + Sirius | **−754-07-16** | −754-07-16 (_mean, _max auch −548-06-19) | 4–8 |

Die nominalen Konkurrenten im Gezeitenmodell scheitern an Sirius:
- +29-11-24 fällt in den November;
- +349-04-04 in den April;
- +1750-01-08 in den Januar;
- +1419-03-26 in den März.

### 2.3 Der Kandidat −9-06-30 im Detail
Werte im Zentrum des nominalen Fensters bei ΔT ≈ 11 000 s. Das modellfreie
Fenster ist nominal 10 841 … 11 140 s und großzügig 7 610 … 12 217 s. Zum
Vergleich SMHZ2021: 10 532 ± 263 s.

| Text | Rechnung |
|---|---|
| tiefe Finsternis | Größe 0.994; total für ΔT um die Modellwerte (bei 10 532 s Größe 1.007) |
| Beginn 90 UŠ vor Sonnenuntergang | 96.9 UŠ |
| Anstieg 23 / Aufhellung 23 / gesamt 48 UŠ | 21.1 / 19.1 / 40.2 UŠ |
| größte Phase 2 UŠ | im nominalen ΔT-Fenster unter 1 UŠ (Huber: Totalität 258 s ≈ 1.1 UŠ); nominal nicht erfüllt |
| Venus, Merkur (Mars?) standen da | Höhen im Maximum: Venus 68°, Merkur 77°, Mars 24° |
| Sirius unsichtbar | ja (Ende Juni) |
| zuletzt im Südosten hell | Positionswinkel am 4. Kontakt 91° |
| KUR 17;30 am 28. | Morgen des Finsternistages 4.1 UŠ, Morgen davor 17.9 UŠ |

Mit den Low-Drift-Bändern (ΔT ≈ 0) wäre am −9-06-30 in Babylon nur eine
Bedeckung von 0.59 zu sehen gewesen.

### 2.4 Der Low-Drift-Kandidat −754-07-16
Werte bei ΔT ≈ 0 s. Das nominale Fenster ist −827 … 968 s; es liegt
vollständig in allen drei Low-Drift-Bändern.

| Text | Rechnung |
|---|---|
| tiefe Finsternis | ringförmig, Größe 0.987 |
| Beginn 90 UŠ vor Sonnenuntergang | 91.9 UŠ |
| Dauer 48 UŠ | 45.0 UŠ |
| Venus, Merkur oben; Mars? | Venus 68°, Merkur 63°, Mars −13° (unter dem Horizont) |
| größte Phase 2 UŠ | Ringphase 0.15 UŠ |
| Sirius unsichtbar, Südost, KUR | erfüllt (Positionswinkel 101°, KUR am Morgen davor 16.7 UŠ) |

## 3. Einordnung im Vergleich der vier Berichte

| Bericht | eindeutig ohne ΔT-Modell? | eindeutig mit Gezeitenmodell? |
|---|---|---|
| BM 45745 + BM 34034 (136 v. Chr.) | ja, nominal und großzügig | ja |
| LBAT 1438 (190 v. Chr.) | nein (mit LBAT 1437: nominal ja) | nominal ja |
| SH1,313 (281 v. Chr.) | nein | nein |
| **LBAT 1456 (10 v. Chr.?)** | **nein** (35 Kandidaten auch mit Sirius) | **nur mit Sirius, nominal** |

LBAT 1456 bestätigt das Muster der anderen Berichte:
- Planetenangaben der Art „stand über dem Horizont“ trennen nur bei bekanntem
  ΔT.
- Die einzige ΔT-unabhängige Angabe ist hier Sirius. Sie schränkt nur die
  Jahreszeit ein.
- Bei BM 45745 dagegen sind es Planetenörter relativ zu Normalsternen und ein
  Venus-Stillstand. Diese grenzen das Datum ohne ΔT ein.

## 4. Grenzen

* Der Text ist stark beschädigt, mehrere Lesungen sind unsicher („Mars“,
  „2 UŠ“, „Sirius … Nicht-[Sichtbarkeit]“). Huber zweifelt am Datum und an
  der Deutung.
* Ob die Zeitangabe in Z. 12' den Beginn meint, ist eine Annahme. Sie folgt
  Huber.
* Die Bogensicht für Sirius (7° / 8.5° / 10°) ist eine Näherung.
* Die Primäredition (ADART V) und Steele (2000) wurden nicht eingesehen.

## 5. Reproduktion

```bash
.venv/bin/python scripts/run_events.py --event E_LBAT1456      # ~12 min mit 8 Kernen
.venv/bin/python scripts/analyze_events.py E_LBAT1456
.venv/bin/python scripts/compare_events_historical.py E_LBAT1456
```

Log-Dateien:
- `results/events/run_events_E.log`;
- `analyze_events_E.log`;
- `historical_comparison_E.log`.
