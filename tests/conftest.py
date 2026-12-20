"""Gemeinsame Test-Einstellungen."""
import sys
import warnings
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
warnings.filterwarnings("ignore")

from bm45745 import config  # noqa: E402

needs_ephemeris = pytest.mark.skipif(not config.EPHEMERIS_FILE.exists(),
                                     reason="DE441-Auszug fehlt (scripts/download_data.py)")
