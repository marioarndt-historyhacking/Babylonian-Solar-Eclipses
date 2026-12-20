#!/usr/bin/env python
"""Lädt alle externen Eingangsdaten des Projekts reproduzierbar herunter.

Alle Dateien landen unter ``data/``. Für jede Datei wird ein SHA-256-Hash in
``data/DATA_MANIFEST.csv`` geschrieben, damit spätere Läufe prüfen können, ob
exakt dieselben Eingangsdaten verwendet wurden.

Inhalte
-------
1. JPL DE441 – Auszug (Excerpt) für -1002 … +2003 (JD 1355000 … 2453000)
   aus der offiziellen Datei ``de441.bsp`` des JPL-SSD-Servers. Es werden nur
   die benötigten Segmente geladen (HTTP-Range-Requests über ``jplephem``).
   Die Chebyshev-Koeffizienten werden dabei unverändert kopiert, der Auszug
   ist numerisch identisch mit der Originaldatei innerhalb des Zeitraums.
2. JPL ``testpo.441`` – offizielle Testpunkte von JPL zur Validierung.
3. Hipparcos New Reduction (van Leeuwen 2007, CDS I/311) – nur die im Text
   genannten Normalsterne, über den VizieR-Mirror der CfA.
4. NASA/GSFC-Finsterniskataloge 1901–2100 (Espenak) als *moderne*
   Validierungsreferenz (keine historische Information).

Aufruf::

    python scripts/download_data.py            # alles
    python scripts/download_data.py --only de441
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"

DE441_URL = "https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de441.bsp"
TESTPO_URL = "https://ssd.jpl.nasa.gov/ftp/eph/planets/Linux/de441/testpo.441"
VIZIER_URL = ("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=I/311/hip2"
              "&-out=HIP,RArad,DErad,Plx,pmRA,pmDE,e_RArad,e_DErad,e_Plx,e_pmRA,e_pmDE,Hpmag"
              "&HIP={hips}")
NASA_URLS = {
    "SE1901-2000.html": "https://eclipse.gsfc.nasa.gov/SEcat5/SE1901-2000.html",
    "LE1901-2000.html": "https://eclipse.gsfc.nasa.gov/LEcat5/LE1901-2000.html",
    "SE2001-2100.html": "https://eclipse.gsfc.nasa.gov/SEcat5/SE2001-2100.html",
    "LE2001-2100.html": "https://eclipse.gsfc.nasa.gov/LEcat5/LE2001-2100.html",
    "nasa_deltatpoly.html": "https://eclipse.gsfc.nasa.gov/SEcat5/deltatpoly.html",
    "nasa_deltat.html": "https://eclipse.gsfc.nasa.gov/SEcat5/deltat.html",
}

# NAIF-IDs der benötigten Segmente: Merkur, Venus, Erde-Mond-Baryzentrum,
# Mars-, Jupiter-, Saturn-Baryzentrum, Sonne, Mond, Erde.
DE441_TARGETS = "1,2,3,4,5,6,10,301,399"
DE441_JD_START = 1355000.0   # ≈ -1002 Jan (julianisch)
DE441_JD_END = 2453000.0     # ≈ +2003 Dez

# Im Text genannte bzw. für die Kriterien benötigte Sterne (HIP-Nummern).
STARS_HIP = {
    21421: "alpha Tau (Aldebaran)",
    25428: "beta Tau (Elnath)",
    78401: "delta Sco (Dschubba)",
    72622: "alpha2 Lib (Zubenelgenubi)",
    72603: "alpha1 Lib",
    74785: "beta Lib (Zubeneschamali)",
    61941: "gamma Vir (Porrima)",
}

USER_AGENT = "bm45745-research-script/1.0 (python urllib)"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(url: str, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=300) as r, open(dest, "wb") as f:
        while True:
            chunk = r.read(1 << 20)
            if not chunk:
                break
            f.write(chunk)
    print(f"  -> {dest.relative_to(ROOT)} ({dest.stat().st_size} Bytes)")


def fix_segment_bounds(path: Path) -> int:
    """Setzt Start/Ende jeder Segment-Summary auf den *tatsächlichen* Datenbereich.

    ``jplephem.excerpter.write_excerpt`` (v2.24) trägt in die Summaries den
    angeforderten Zeitraum ein, auch wenn ein Segment (DE441 Teil 1 endet
    1969-07-29, Teil 2 beginnt dort) nur einen Teil davon abdeckt. Skyfield
    würde dann für Daten nach 1969 das falsche Segment wählen. Hier werden die
    Grenzen auf den Schnitt aus angefordertem Zeitraum und den im Segment
    gespeicherten Chebyshev-Records (init, intlen, n) gesetzt. Die
    Koeffizienten selbst bleiben unverändert.
    """
    from jplephem.daf import DAF

    n_fixed = 0
    with open(path, "r+b") as f:
        daf = DAF(f)
        step = daf.summary_step
        size = daf.summary_control_struct.size
        for record_number, n_summaries, data in list(daf.summary_records()):
            data = bytearray(data)
            for i in range(0, int(n_summaries) * step, step):
                j = size + i
                vals = list(daf.summary_struct.unpack(data[j:j + daf.summary_length]))
                start_s, end_s, target, center, frame, dtype, start_i, end_i = vals
                init, intlen, rsize, n = daf.read_array(end_i - 3, end_i)
                data_start, data_end = init, init + n * intlen
                new_start, new_end = max(start_s, data_start), min(end_s, data_end)
                if (new_start, new_end) != (start_s, end_s):
                    vals[0], vals[1] = new_start, new_end
                    data[j:j + daf.summary_length] = daf.summary_struct.pack(*vals)
                    n_fixed += 1
            daf.write_record(record_number, bytes(data))
    return n_fixed


def get_de441() -> Path:
    from jplephem.daf import DAF
    from jplephem.excerpter import RemoteFile, write_excerpt
    from jplephem.spk import SPK

    out = DATA / "ephemeris" / "de441_excerpt_m1002_p2003.bsp"
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists():
        print(f"  vorhanden: {out.relative_to(ROOT)}")
        n = fix_segment_bounds(out)
        if n:
            print(f"  Segmentgrenzen korrigiert: {n}")
        return out
    print(f"DE441-Auszug von {DE441_URL} (Segmente {DE441_TARGETS}) …")
    wanted = set(DE441_TARGETS.split(","))
    tmp = out.with_suffix(".part")
    with RemoteFile(DE441_URL) as f:
        spk = SPK(DAF(f))
        summaries = [s for s, seg in zip(spk.daf.summaries(), spk.segments)
                     if str(seg.target) in wanted]
        with open(tmp, "w+b") as o:
            write_excerpt(spk, o, DE441_JD_START, DE441_JD_END, summaries)
    n = fix_segment_bounds(tmp)
    print(f"  Segmentgrenzen korrigiert: {n}")
    tmp.rename(out)
    print(f"  -> {out.relative_to(ROOT)} ({out.stat().st_size} Bytes)")
    return out


def get_testpo() -> Path:
    out = DATA / "validation" / "testpo.441"
    if not out.exists():
        print(f"JPL-Testpunkte {TESTPO_URL} …")
        fetch(TESTPO_URL, out)
    return out


def get_stars() -> Path:
    out = DATA / "catalogs" / "hip2_selected.tsv"
    if not out.exists():
        hips = ",".join(str(h) for h in STARS_HIP)
        url = VIZIER_URL.format(hips=hips)
        print(f"Hipparcos (I/311) über VizieR: {url}")
        fetch(url, out)
    return out


def get_nasa() -> list[Path]:
    outs = []
    for name, url in NASA_URLS.items():
        out = DATA / "validation" / name
        if not out.exists():
            print(f"NASA-Katalog {url} …")
            fetch(url, out)
        outs.append(out)
    return outs


def write_manifest(paths: list[Path], urls: list[str]) -> None:
    man = DATA / "DATA_MANIFEST.csv"
    rows = {}
    if man.exists():
        with open(man) as f:
            for row in csv.DictReader(f):
                rows[row["file"]] = row
    for p, u in zip(paths, urls):
        rows[str(p.relative_to(ROOT))] = {
            "file": str(p.relative_to(ROOT)), "source_url": u,
            "bytes": p.stat().st_size, "sha256": sha256(p)}
    with open(man, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["file", "source_url", "bytes", "sha256"])
        w.writeheader()
        for k in sorted(rows):
            w.writerow(rows[k])
    print(f"Manifest: {man.relative_to(ROOT)}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", choices=["de441", "testpo", "stars", "nasa"])
    a = ap.parse_args(argv)
    paths, urls = [], []
    if a.only in (None, "stars"):
        paths.append(get_stars()); urls.append(VIZIER_URL.format(hips=",".join(map(str, STARS_HIP))))
    if a.only in (None, "nasa"):
        ps = get_nasa(); paths += ps; urls += list(NASA_URLS.values())
    if a.only in (None, "testpo"):
        paths.append(get_testpo()); urls.append(TESTPO_URL)
    if a.only in (None, "de441"):
        paths.append(get_de441()); urls.append(DE441_URL + f" [excerpt JD {DE441_JD_START}-{DE441_JD_END}, targets {DE441_TARGETS}]")
    write_manifest(paths, urls)
    return 0


if __name__ == "__main__":
    sys.exit(main())
