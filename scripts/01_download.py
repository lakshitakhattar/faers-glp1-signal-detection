"""Step 1: download FAERS quarterly ASCII zips and extract them.

Downloads 2023 Q1 through 2026 Q3 from the FDA FAERS public dashboard export site,
skips quarters already on disk, and extracts:
  - data tables (DEMO, DRUG, REAC, OUTC, RPSR, THER, INDI) to data/ASCII/ (uppercase names)
  - deleted-case lists to data/deleted/
Folder casing inside FDA zips varies (ASCII/ascii, Deleted/deleted), so we flatten everything.

Run:  python scripts/01_download.py
"""
import re
import sys
import time
import zipfile
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
ZIP_DIR = ROOT / "data" / "zips"
ASCII_DIR = ROOT / "data" / "ASCII"
DEL_DIR = ROOT / "data" / "deleted"
URL = "https://fis.fda.gov/content/Exports/faers_ascii_{y}q{q}.zip"
TABLES = ("DEMO", "DRUG", "REAC", "OUTC", "RPSR", "THER", "INDI")


def quarters(start=(2023, 1), end=(2026, 3)):
    y, q = start
    while (y, q) <= end:
        yield y, q
        q += 1
        if q == 5:
            y, q = y + 1, 1


def already_extracted(tag):
    return all((ASCII_DIR / f"{t}{tag}.txt").exists() for t in ("DEMO", "DRUG", "REAC"))


def download(url, dest, tries=3):
    for attempt in range(1, tries + 1):
        try:
            with requests.get(url, stream=True, timeout=120) as r:
                r.raise_for_status()
                tmp = dest.with_suffix(".part")
                with open(tmp, "wb") as fh:
                    for chunk in r.iter_content(1 << 20):
                        fh.write(chunk)
            tmp.replace(dest)
            return True
        except Exception as e:  # network errors: retry, then give up on this quarter
            print(f"   attempt {attempt} failed: {e}")
            time.sleep(5 * attempt)
    return False


def extract(zip_path, tag):
    n = 0
    with zipfile.ZipFile(zip_path) as z:
        for info in z.infolist():
            name = Path(info.filename).name
            if not name.lower().endswith(".txt"):
                continue
            upper = Path(name).stem.upper() + ".txt"
            if upper.startswith("DELETE") or "/deleted/" in info.filename.lower():
                out = DEL_DIR / upper
            elif any(upper.startswith(t) for t in TABLES):
                out = ASCII_DIR / upper
            else:
                continue  # README / stats files
            with z.open(info) as src, open(out, "wb") as dst:
                dst.write(src.read())
            n += 1
    return n


def main():
    for d in (ZIP_DIR, ASCII_DIR, DEL_DIR):
        d.mkdir(parents=True, exist_ok=True)
    failed = []
    for y, q in quarters():
        tag = f"{str(y)[2:]}Q{q}"
        if already_extracted(tag):
            print(f"{tag}: already extracted, skipping")
            continue
        zip_path = ZIP_DIR / f"faers_ascii_{y}q{q}.zip"
        if not zip_path.exists():
            print(f"{tag}: downloading ...")
            if not download(URL.format(y=y, q=q), zip_path):
                failed.append(tag)
                continue
        n = extract(zip_path, tag)
        print(f"{tag}: extracted {n} files")
    if failed:
        print("FAILED quarters:", ", ".join(failed))
        sys.exit(1)
    print("All quarters present.")


if __name__ == "__main__":
    main()
