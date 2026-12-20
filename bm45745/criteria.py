"""Kriterien und Toleranzsätze.

Die Kriterien sind aus dem Beobachtungskatalog
(``data/observations_bm45745_bm34034.csv``) abgeleitet. *Primärkriterien*
sind die im Auftrag genannten; *Zusatzkriterien* stammen aus weiteren
Textstellen und werden nur berichtet.

Jedes Kriterium wird mit drei Toleranzsätzen ausgewertet (streng, nominal,
großzügig). Kein Toleranzsatz wurde an ein bestimmtes Datum angepasst: die
Werte sind vor der Suche aus Texteigenschaften und Literaturbereichen
festgelegt (siehe Bericht, Abschnitt Kriterien).
"""
from __future__ import annotations

from dataclasses import dataclass

from . import units

#: Beobachtete Werte (aus dem Text)
US_C1_AFTER_SUNRISE = 24.0       # D09, G06
US_C1_TO_TOTAL = 18.0            # G06 (BM 34034)
US_C1_TO_C4 = 35.0               # D09 (BM 45745)
MERCURY_DAY_OFFSET = -3.5        # Abend des 25. relativ zum Morgen des 29. (D08)
VENUS_DAY_OFFSET = -0.5          # Nacht des 29. (D10)
MOON_ALPHA_LIB_CUBITS = 3.5      # D04: 3½ KÙŠ „vor" (westlich) α Lib
MOON_BETA_LIB_CUBITS = 3.5       # D05: 3½ KÙŠ unterhalb β Lib
MERCURY_ABOVE_CUBITS = 4.0       # D08: 4 KÙŠ oberhalb (Bezugsstern ergänzt)
LUNAR_GAP_DAYS = (13.0, 16.5)    # Vollmond „etwa 14 Tage" vor der Sonnenfinsternis


@dataclass(frozen=True)
class Tolerance:
    name: str
    us_tol: float            # ± UŠ für Zeitangaben
    day_window: float        # ± Tage um Mercury/Venus-Termin
    p1_dlon: float           # |Δλ| Merkur – α Tau (Grad)
    p2_sep: float            # Abstand Venus – β Tau (Grad)
    p2_station_days: float   # Stillstand Venus innerhalb ± Tage
    p3_sep: float            # Abstand Saturn – δ Sco (Grad)
    p3_window_days: float    # Saturn-Fenster ± Tage
    av_delta: float          # Änderung der Bogensicht (Grad) für Jupiter/Mars
    k_sigma: float           # ΔT-Modelle: zulässig ΔT ± k·σ
    extra_deg: float         # Zusatzspielraum für Ellen-Angaben (Grad)


TOLERANCES = {
    "strict": Tolerance("strict", us_tol=4, day_window=1.0, p1_dlon=1.25, p2_sep=2.5,
                        p2_station_days=5, p3_sep=2.5, p3_window_days=30, av_delta=-2.0,
                        k_sigma=1.0, extra_deg=1.0),
    "nominal": Tolerance("nominal", us_tol=8, day_window=1.5, p1_dlon=2.5, p2_sep=5.0,
                         p2_station_days=10, p3_sep=5.0, p3_window_days=60, av_delta=0.0,
                         k_sigma=2.0, extra_deg=2.0),
    "lenient": Tolerance("lenient", us_tol=15, day_window=2.5, p1_dlon=5.0, p2_sep=10.0,
                         p2_station_days=20, p3_sep=10.0, p3_window_days=90, av_delta=2.0,
                         k_sigma=3.0, extra_deg=3.0),
}

PRIMARY = {
    "S1": "Totale Sonnenfinsternis bei Tag in Babylon für irgendein ΔT (modellfrei)",
    "S3": "1. Kontakt 24 UŠ nach Sonnenaufgang (±Toleranz), gleiches ΔT wie S1",
    "L1": "Kernschatten-Mondfinsternis beim Vollmond 13–16.5 Tage zuvor",
    "L2": "Kernschattenphase in Babylon sichtbar, gleiches ΔT",
    "J": "S1 ∧ S3 ∧ L2 für ein gemeinsames ΔT (modellfreies ΔT-Fenster nicht leer)",
    "P1": "Merkur nahe α Tau (|Δλ| ≤ Tol.) am Abend ≈3.5 d vor der Finsternis (± Fenster)",
    "P2": "Venus nahe β Tau (Abstand ≤ Tol.) um die Nacht des 29. UND Venus-Stillstand innerhalb ± Tage",
    "P3": "Saturn nahe δ Sco (Abstand ≤ Tol.) innerhalb ± Fenster  [Textbasis nicht verifiziert]",
    "P4": "Jupiter und Mars in ihrer Unsichtbarkeitsperiode (Bogensicht-Modell)",
}

SECONDARY = {
    "S2": "Dauer 1.→4. Kontakt 35 UŠ (BM 45745) ± Toleranz",
    "S4": "Dauer 1. Kontakt → Totalität 18 UŠ (BM 34034) ± Toleranz",
    "P2E": "Venus östlich der Sonne (Abendstern) – Angabe des Auftrags",
    "P1B": "Merkur 4 Ellen nördlich des Bezugssterns (Δβ)",
    "P1V": "Merkur am Abend sichtbar (Bogensicht)",
    "X2": "Mond bei der Mondfinsternis 3½ Ellen westlich ('vor') α Lib",
    "X3": "Mond 3½ Ellen südlich ('unterhalb') β Lib, bis 1.5 d nach Finsternismitte",
    "P5": "Venus, Merkur, Jupiter, Mars während der Finsternis über dem Horizont",
}


def cubit_interval(n: float, tol: Tolerance) -> tuple[float, float]:
    return units.cubit_range_deg(n, tol.extra_deg)
