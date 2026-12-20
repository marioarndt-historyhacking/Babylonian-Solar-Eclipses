"""Der Suchcode darf keine historischen Datierungen enthalten (Auftrag, Punkt 7)."""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SEARCH_CODE = list((ROOT / "bm45745").glob("*.py")) + [ROOT / "scripts" / "run_search.py",
                                                      ROOT / "scripts" / "run_events.py"]
# Jahreszahlen der etablierten (−135 = 136 v. Chr.) und einer alternativen Datierung
# (125 n. Chr.) sowie die Tafel-Jahreszahlen 175/194 – als ganze Zahlen, nicht als Dezimalstellen.
FORBIDDEN = [r"(?<![\d.])[-−]0*135(?![\d.])", r"(?<![\d.])136(?![\d.])", r"(?<![\d.])175(?![\d.])",
             r"(?<![\d.])194(?![\d.])", r"(?<![\d.])125(?![\d.])",
             # weitere Berichte: −189 (190 v. Chr.) und −280 (281 v. Chr.), Tafeljahre 121 und 30
             r"(?<![\d.])[-−]0*189(?![\d.])", r"(?<![\d.])190(?![\d.])", r"(?<![\d.])[-−]0*280(?![\d.])",
             r"(?<![\d.])281(?![\d.])", r"(?<![\d.])121(?![\d.])"]


def test_no_historical_years_in_search_code():
    for p in SEARCH_CODE:
        txt = p.read_text()
        for pat in FORBIDDEN:
            assert not re.search(pat, txt), f"{p.name}: Muster {pat}"
