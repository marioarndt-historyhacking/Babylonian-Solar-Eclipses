"""Unabhängige astronomische Datierung der babylonischen Tafel BM 45745.

Paketstruktur
-------------
config      Konstanten (Ort Babylon, Radien, Pfade)
timeutil    Zeitskalen, astronomische Jahreszählung, Kalenderumrechnung
deltat      ΔT-Modelle (SMHZ 2021, SMH 2016, MS 2004, EM 2006, Low-Drift)
ephemeris   Laden der JPL-DE441-Ephemeride, Positionsvektoren
stars       Normalsterne (Hipparcos I/311) mit Präzession und Eigenbewegung
units       Babylonische Maße (Elle/KÙŠ, Finger/SI, UŠ)
geometry    Beobachterposition, Sternzeit, Λ_eff ↔ ΔT
solar       Globale Suche nach Sonnenfinsternissen, lokale Umstände in Babylon
lunar       Mondfinsternisse und ihre Sichtbarkeit in Babylon
planets     Planet–Stern-Abstände, Stillstände, Sichtbarkeit
observations  Beobachtungskatalog der Tafeln (CSV) und Kriteriendefinitionen
criteria    Bewertung aller Kandidaten
"""
__version__ = "1.0.0"
