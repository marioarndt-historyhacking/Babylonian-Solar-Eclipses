"""Babylonische Maßeinheiten und ihre Unsicherheit.

* **UŠ** (Zeitgrad): 1/360 Tag = 4 min. In den Texten werden Zeitintervalle
  (z. B. „24 UŠ nach Sonnenaufgang") in UŠ angegeben. Es wird mit mittlerer
  Sonnenzeit gerechnet (1 UŠ = 1° Stundenwinkel der Sonne).
* **KÙŠ** (Elle) und **SI** (Finger), 1 KÙŠ = 24 SI, sind Winkelabstände bei
  Planet–Normalstern-Angaben. Die Umrechnung in Grad ist nicht exakt bekannt:
  in der Sekundärliteratur werden Werte von etwa 2° bis 2.5° je Elle genannt
  (Sachs & Hunger, ADART I; empirische Studien z. B. Jones 2004). Diese Werte
  konnten im Projekt **nicht** an der Primärliteratur verifiziert werden; sie
  werden daher als Unsicherheitsbereich mit zusätzlichem Spielraum geführt.
* „Vor" (ina IGI) = westlich (kleinere Länge), „hinter" (ár) = östlich,
  „oberhalb/unterhalb" = nördlich/südlich (übliche Deutung nach
  Sachs & Hunger; die Bezugsrichtung ist nicht streng ekliptikal).
"""
from __future__ import annotations

US_MINUTES = 4.0
CUBIT_DEG_MIN = 2.0
CUBIT_DEG_MAX = 2.5
CUBIT_DEG_NOMINAL = 2.25
FINGERS_PER_CUBIT = 24


def cubits_to_deg(n: float, which: str = "nominal") -> float:
    c = {"min": CUBIT_DEG_MIN, "max": CUBIT_DEG_MAX, "nominal": CUBIT_DEG_NOMINAL}[which]
    return n * c


def fingers_to_deg(n: float, which: str = "nominal") -> float:
    return cubits_to_deg(n / FINGERS_PER_CUBIT, which)


def cubit_range_deg(n: float, extra_deg: float = 0.0) -> tuple[float, float]:
    """(min, max) in Grad für n Ellen, optional mit zusätzlichem Spielraum."""
    return n * CUBIT_DEG_MIN - extra_deg, n * CUBIT_DEG_MAX + extra_deg
