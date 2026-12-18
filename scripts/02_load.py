"""Step 2: load raw FAERS ASCII files for all quarters into DuckDB (raw_* tables).

Every column is read as text (all_varchar) so nothing is silently coerced. A `quarter`
column (e.g. 26Q3) is parsed from each file name. Row counts per file are compared with
the line count of the file and written to outputs/load_log.csv.

Run:  python scripts/02_load.py
"""
import re
from pathlib import Path

import duckdb
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
ASCII_DIR = ROOT / "data" / "ASCII"
DEL_DIR = ROOT / "data" / "deleted"
DB = ROOT / "faers.duckdb"
OUT = ROOT / "outputs"
TABLES = ["DEMO", "DRUG", "REAC", "OUTC", "RPSR", "THER", "INDI"]


def count_lines(path):
    with open(path, "rb") as fh:
        n = sum(buf.count(b"\n") for buf in iter(lambda: fh.read(1 << 24), b""))
    return n - 1  # minus header


def main():
    OUT.mkdir(exist_ok=True)
    con = duckdb.connect(str(DB))
    log = []
    for t in TABLES:
        files = sorted(ASCII_DIR.glob(f"{t}[0-9][0-9]Q[0-9].txt"))
        if not files:
            print(f"{t}: no files found, skipping")
            continue
        file_list = ", ".join(f"'{f.as_posix()}'" for f in files)
        con.execute(f"""
            CREATE OR REPLACE TABLE raw_{t.lower()} AS
            SELECT * EXCLUDE (filename),
                   regexp_extract(upper(filename), '([0-9]{{2}}Q[0-9])\\.TXT$', 1) AS quarter
            FROM read_csv([{file_list}], delim='$', header=true, quote='', escape='',
                          all_varchar=true, ignore_errors=true, union_by_name=true,
                          filename=true)
        """)
        loaded = dict(con.execute(
            f"SELECT quarter, COUNT(*) FROM raw_{t.lower()} GROUP BY 1").fetchall())
        for f in files:
            q = re.search(r"(\d{2}Q\d)\.txt$", f.name, re.I).group(1)
            lines = count_lines(f)
            got = loaded.get(q, 0)
            log.append({"table": t, "file": f.name, "quarter": q,
                        "lines_in_file": lines, "rows_loaded": got,
                        "rows_rejected": lines - got})
        print(f"{t}: {sum(loaded.values()):,} rows from {len(files)} files")

    # FDA-deleted case ids (one per line, blank lines skipped)
    ids = []
    for f in sorted(DEL_DIR.glob("*.txt")):
        for line in f.read_text(errors="ignore").splitlines():
            line = line.strip().strip("$")
            if line.isdigit():
                ids.append((line, f.name))
    df = pd.DataFrame(ids, columns=["caseid", "source_file"]).drop_duplicates("caseid")
    con.execute("CREATE OR REPLACE TABLE deleted_cases AS SELECT * FROM df")
    print(f"deleted_cases: {len(df):,} distinct caseids")

    pd.DataFrame(log).to_csv(OUT / "load_log.csv", index=False)
    con.close()


if __name__ == "__main__":
    main()
