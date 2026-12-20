"""DE441-Auszug gegen die offiziellen JPL-Testpunkte (testpo.441)."""
import numpy as np
import pytest
from jplephem.spk import SPK

from bm45745 import config
from bm45745.validation import read_testpo
from bm45745.validation import testpo_state as state_of
from conftest import needs_ephemeris

AU_KM = 149597870.700  # DE441-Konstante AU


@needs_ephemeris
def test_testpo_points_in_range():
    rows = read_testpo(jd_min=1355010.0, jd_max=2452990.0)
    spk = SPK.open(str(config.EPHEMERIS_FILE))
    n, worst_p, worst_v = 0, 0.0, 0.0
    jd_seen = []
    for jd, tgt, ctr, coord, value in rows:
        a = state_of(spk, tgt, jd)
        b = state_of(spk, ctr, jd)
        if a is None or b is None:
            continue
        if coord <= 3:
            calc = (a[0] - b[0])[coord - 1] / AU_KM
            err = abs(calc - value); worst_p = max(worst_p, err)
            assert err < 1e-12, (jd, tgt, ctr, coord, calc, value)
        else:
            calc = (a[1] - b[1])[coord - 4] / AU_KM
            err = abs(calc - value); worst_v = max(worst_v, err)
            assert err < 1e-13, (jd, tgt, ctr, coord, calc, value)
        n += 1
        jd_seen.append(jd)
    spk.close()
    print(f"testpo: {n} Werte, max. Fehler Position {worst_p:.2e} AU, Geschwindigkeit {worst_v:.2e} AU/d")
    assert n > 300
    # beide DE441-Teile (vor/nach 1969-07-29) müssen geprüft worden sein
    assert min(jd_seen) < 2440432.5 < max(jd_seen)


@needs_ephemeris
def test_skyfield_uses_correct_segment_after_1969():
    from bm45745.ephemeris import ephemeris, timescale
    spk = SPK.open(str(config.EPHEMERIS_FILE))
    eph, ts = ephemeris(), timescale()
    for jd in (1500000.5, 2440000.5, 2440500.5, 2452000.5):
        t = ts.tdb_jd(jd)
        sky = eph["moon"].at(t).position.km - eph["earth barycenter"].at(t).position.km
        seg = [s for s in spk.segments if s.target == 301 and s.start_jd <= jd <= s.end_jd]
        assert len(seg) == 1
        assert np.max(np.abs(sky - seg[0].compute(jd))) < 1e-6
    spk.close()
