"""Step 3: clean FAERS into analysis tables.

Builds (in faers.duckdb):
  cases        one row per surviving case (latest version, FDA-deleted removed), patient fields cleaned
  drug_map     raw (prod_ai, drugname) -> ingredient, with method and flags
  drug_clean   DRUG rows for surviving cases with ingredient + flags
  case_drug    distinct (primaryid, ingredient) for SUSPECT drugs (PS/SS) of interest
  case_pt      distinct (primaryid, pt) for surviving cases
  pt_flags     noise / intended-effect / indication flags per PT
Writes outputs/cleaning_log.csv and outputs/drug_map_glp1.csv (spot-check file).

Run:  python scripts/03_clean.py
"""
from pathlib import Path

import duckdb
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DB = ROOT / "faers.duckdb"
OUT = ROOT / "outputs"

GLP1 = ["SEMAGLUTIDE", "TIRZEPATIDE", "LIRAGLUTIDE", "DULAGLUTIDE", "EXENATIDE", "LIXISENATIDE"]

# Ingredient regex (catches INN spellings incl. Spanish/Portuguese SEMAGLUTIDA etc.) and brand regex.
ING_RE = {
    "SEMAGLUTIDE": r"SEMAGLUT", "TIRZEPATIDE": r"TIRZEPAT", "LIRAGLUTIDE": r"LIRAGLUT",
    "DULAGLUTIDE": r"DULAGLUT", "EXENATIDE": r"EXENAT", "LIXISENATIDE": r"LIXISEN",
}
BRAND_RE = {
    "SEMAGLUTIDE": r"OZEMPIC|WEGOVY|RYBELSUS",
    "TIRZEPATIDE": r"MOUNJARO|ZEPBOUND",
    "LIRAGLUTIDE": r"VICTOZA|SAXENDA|XULTOPHY",
    "DULAGLUTIDE": r"TRULICITY",
    "EXENATIDE": r"BYETTA|BYDUREON",
    "LIXISENATIDE": r"ADLYXIN|LYXUMIA|SOLIQUA|SULIQUA",
}
COMBO_RE = r"XULTOPHY|SOLIQUA|SULIQUA|INSULIN"
COMPOUND_RE = (r"COMPOUND|CMPOUND|COMPND|SODIUM|ACETATE|CYANOCOBALAMIN|METHYLCOBALAMIN|"
               r"GLYCINE|PYRIDOXINE|CARNITINE|NADIDE|NIACINAMIDE|\bB12\b|\bB6\b")
SGLT2_RE = (r"GLIFLOZIN|INVOKANA|INVOKAMET|FARXIGA|FORXIGA|XIGDUO|JARDIANCE|SYNJARDY|GLYXAMBI|"
            r"TRIJARDY|STEGLATRO|SEGLUROMET|STEGLUJAN|QTERN|INPEFA|BRENZAVVY")
DPP4_RE = (r"GLIPTIN|JANUVIA|JANUMET|ONGLYZA|KOMBIGLYZE|TRADJENTA|TRAJENTA|JENTADUETO|NESINA|"
           r"KAZANO|OSENI|ZITUVIO")

# Non-clinical PTs (medication errors, product issues, use context). Excluded from signal ranking.
# Finalised after grepping the actual PT list (see docs/decisions.md).
NOISE_EXACT = [
    "Off label use", "Product use in unapproved indication", "Drug ineffective",
    "Incorrect dose administered", "Product storage error", "Drug dose omission",
    "Drug dose omission by device", "Inappropriate schedule of product administration",
    "Wrong technique in product usage process", "Product use issue", "No adverse event",
    "Intentional product use issue", "Extra dose administered", "Expired product administered",
    "Product dose omission issue", "Product dose omission in error", "Underdose", "Overdose",
    "Accidental overdose", "Intentional overdose", "Wrong dose", "Wrong drug",
    "Incorrect drug administration duration", "Incorrect product administration duration",
    "Product prescribing error", "Prescribed overdose", "Prescribed underdose",
    "Product administered at inappropriate site", "Product quality issue",
    "Product availability issue", "Product supply issue", "Drug effect less than expected",
    "Therapeutic response decreased", "Therapeutic product effect incomplete",
    "Therapeutic response unexpected", "Drug interaction", "Treatment noncompliance",
    "Product communication issue", "Product label issue", "Product packaging issue",
    "Product formulation issue", "Product contamination", "Product counterfeit",
    "Intercepted product administration error", "Medication error", "Exposure during pregnancy",
    "Maternal exposure during pregnancy", "Paternal exposure during pregnancy",
    "Exposure via breast milk", "Drug exposure during pregnancy", "Inappropriate affect",
    "Unevaluable event", "Condition aggravated", "Therapy interrupted", "Therapy cessation",
    "Therapy change", "Treatment failure", "Drug intolerance", "Insurance issue",
    "Product dispensing error", "Wrong product administered", "Wrong patient received product",
    "Product prescribing issue", "Drug use disorder", "Inappropriate product use",
    "Product use complaint", "Liquid product physical issue", "Device use error",
    "Intentional dose omission", "Product temperature excursion issue", "Poor quality product administered",
    "Wrong schedule", "Dose calculation error", "Product administration error", "Drug administration error",
    "Product leakage", "Needle issue", "Illness", "Adverse event", "Adverse drug reaction",
    "Drug effective for unapproved indication", "Therapeutic product effect decreased",
]
NOISE_REGEX = (r"(?i)^(?:device (?!related infection)|injection device |product |incorrect |wrong |intercepted )|"
               r"^accidental (?:overdose|underdose|exposure)|"
               r"device (?:issue|malfunction|failure|breakage|use|leakage|deployment|delivery)|"
               r"pen (?:malfunction|issue)|use error|dose omission|administration error|dispensing error|"
               r"misuse|drug delivery system|^exposure (?:via|to|during)|contraindicated product|"
               r"associated with device|^intercepted|^accidental exposure|^therapeutic (?:response|product effect)|"
               r"titration|^drug effect|^drug (?:ineffective|intolerance|interaction)")
FLAG_INTENDED = ["Weight decreased", "Decreased appetite"]
# "Weight loss poor" is lack of efficacy for the intended effect: treat as non-clinical noise
NOISE_EXACT.append("Weight loss poor")
FLAG_INDICATION = ["Blood glucose increased", "Glycosylated haemoglobin increased",
                   "Blood glucose abnormal", "Weight increased", "Diabetes mellitus inadequate control",
                   "Hyperglycaemia", "Obesity", "Type 2 diabetes mellitus", "Diabetes mellitus"]


def sql_any(col, pattern):
    return f"regexp_matches({col}, '{pattern}')"


def main(db=DB, out=OUT):
    out = Path(out)
    out.mkdir(exist_ok=True)
    con = duckdb.connect(str(db))
    log = []

    def n(sql):
        return con.execute(sql).fetchone()[0]

    def step(name, table, before, after, note=""):
        log.append({"step": name, "table": table, "rows_before": before,
                    "rows_after": after, "removed": before - after, "note": note})
        print(f"{name:55s} {table:10s} {before:>12,} -> {after:>12,}")

    # ---------- 1. Deduplicate versions: one row per caseid ----------
    raw_demo = n("SELECT COUNT(*) FROM raw_demo")
    raw_cases = n("SELECT COUNT(DISTINCT caseid) FROM raw_demo")
    con.execute("""
        CREATE OR REPLACE TABLE demo_dedup AS
        SELECT * FROM raw_demo
        WHERE caseid IS NOT NULL AND primaryid IS NOT NULL
        QUALIFY ROW_NUMBER() OVER (
            PARTITION BY caseid
            ORDER BY fda_dt DESC NULLS LAST, TRY_CAST(primaryid AS BIGINT) DESC) = 1
    """)
    dedup = n("SELECT COUNT(*) FROM demo_dedup")
    step("1 Deduplicate: keep latest version per caseid", "DEMO", raw_demo, dedup,
         f"{raw_cases:,} distinct caseids in raw DEMO")

    # ---------- 2. Remove FDA-deleted cases ----------
    con.execute("""
        CREATE OR REPLACE TABLE demo_kept AS
        SELECT d.* FROM demo_dedup d
        WHERE d.caseid NOT IN (SELECT caseid FROM deleted_cases)
    """)
    kept = n("SELECT COUNT(*) FROM demo_kept")
    step("2 Remove FDA-deleted caseids", "DEMO", dedup, kept,
         f"{n('SELECT COUNT(*) FROM deleted_cases'):,} caseids in deletion files")

    # ---------- 6/7. Patient + report fields ----------
    con.execute("""
        CREATE OR REPLACE TABLE cases AS
        WITH x AS (
          SELECT primaryid, caseid, quarter, caseversion, fda_dt, init_fda_dt, event_dt,
                 upper(trim(sex)) AS sex,
                 TRY_CAST(age AS DOUBLE) AS age_raw, upper(trim(age_cod)) AS age_cod,
                 TRY_CAST(wt AS DOUBLE) AS wt_raw, upper(trim(wt_cod)) AS wt_cod,
                 upper(trim(occp_cod)) AS occp_cod, upper(trim(rept_cod)) AS rept_cod,
                 upper(trim(reporter_country)) AS reporter_country,
                 upper(trim(occr_country)) AS occr_country
          FROM demo_kept)
        SELECT *,
          CASE age_cod WHEN 'YR' THEN age_raw WHEN 'DEC' THEN age_raw*10
                       WHEN 'MON' THEN age_raw/12 WHEN 'WK' THEN age_raw/52.1775
                       WHEN 'DY' THEN age_raw/365.25 WHEN 'HR' THEN age_raw/8766 END AS age_yr0,
          CASE WHEN age_yr0 BETWEEN 0 AND 120 THEN round(age_yr0, 2) END AS age_yr,
          CASE wt_cod WHEN 'KG' THEN wt_raw WHEN 'LBS' THEN wt_raw*0.45359237
                      WHEN 'GMS' THEN wt_raw/1000 END AS wt_kg0,
          CASE WHEN wt_kg0 > 0 AND wt_kg0 <= 400 THEN round(wt_kg0, 2) END AS wt_kg,
          -- FAERS dates come as YYYYMMDD, YYYYMM or YYYY; keep the year for trends
          TRY_CAST(substr(event_dt, 1, 4) AS INT) AS event_year,
          TRY_STRPTIME(fda_dt, '%Y%m%d')::DATE AS fda_date
        FROM x
    """)
    con.execute("ALTER TABLE cases DROP COLUMN age_yr0; ALTER TABLE cases DROP COLUMN wt_kg0;")
    implausible_age = n("SELECT COUNT(*) FROM cases WHERE age_raw IS NOT NULL AND age_yr IS NULL")
    log.append({"step": "6 Age converted to years; implausible (>120 or unknown unit) set to null",
                "table": "DEMO", "rows_before": kept, "rows_after": kept, "removed": 0,
                "note": f"{implausible_age:,} ages nulled"})

    # ---------- 3. Drug normalization ----------
    ing_case = "CASE\n" + "\n".join(
        f"  WHEN regexp_matches(txt, '{ING_RE[g]}|{BRAND_RE[g]}') THEN '{g}'" for g in GLP1
    ) + "\n  END"
    con.execute(f"""
        CREATE OR REPLACE TABLE drug_map AS
        WITH raw AS (
          SELECT upper(trim(prod_ai)) AS ai, upper(trim(drugname)) AS dn, COUNT(*) AS n_rows
          FROM raw_drug GROUP BY 1, 2),
        t AS (SELECT *, coalesce(ai, '') || ' | ' || coalesce(dn, '') AS txt FROM raw)
        SELECT ai AS raw_prod_ai, dn AS raw_drugname, n_rows,
          {ing_case} AS glp1_ingredient,
          regexp_matches(txt, '{SGLT2_RE}') AS is_sglt2,
          regexp_matches(txt, '{DPP4_RE}') AS is_dpp4,
          regexp_matches(txt, '{COMBO_RE}') AS is_combo_raw,
          regexp_matches(txt, '{COMPOUND_RE}') AS is_compounded_or_salt_raw,
          -- general ingredient: prod_ai if present, else drugname with dose/form text stripped
          coalesce(nullif(ai, ''),
                   nullif(trim(regexp_replace(dn, '\\s*([0-9(.,/;]|\\bMG\\b|\\bTAB|\\bINJ|\\bCAP).*$', '')), ''),
                   dn) AS ingredient_general
        FROM t
    """)
    con.execute(f"""
        CREATE OR REPLACE TABLE drug_map AS
        SELECT raw_prod_ai, raw_drugname, n_rows,
          coalesce(glp1_ingredient, ingredient_general) AS ingredient,
          glp1_ingredient IS NOT NULL AS is_glp1,
          CASE
            WHEN glp1_ingredient IS NULL THEN CASE WHEN nullif(raw_prod_ai,'') IS NOT NULL
                                                   THEN 'prod_ai' ELSE 'drugname_stripped' END
            WHEN regexp_matches(coalesce(raw_prod_ai,''), '{"|".join(ING_RE.values())}') THEN 'prod_ai_ingredient'
            WHEN regexp_matches(coalesce(raw_drugname,''), '{"|".join(ING_RE.values())}') THEN 'drugname_ingredient'
            ELSE 'brand_map' END AS method,
          coalesce(glp1_ingredient IS NOT NULL AND is_combo_raw, false) AS is_combo,
          coalesce(glp1_ingredient IS NOT NULL AND is_compounded_or_salt_raw, false) AS is_compounded_or_salt,
          is_sglt2, is_dpp4
        FROM drug_map
    """)
    con.execute("""
        COPY (SELECT * FROM drug_map WHERE is_glp1 ORDER BY ingredient, n_rows DESC)
        TO 'outputs/drug_map_glp1.csv' (HEADER)
    """.replace("outputs/", (out.as_posix() + "/")))

    raw_drug = n("SELECT COUNT(*) FROM raw_drug")
    con.execute("""
        CREATE OR REPLACE TABLE drug_clean AS
        SELECT d.primaryid, d.caseid, d.quarter, TRY_CAST(d.drug_seq AS INT) AS drug_seq,
               upper(trim(d.role_cod)) AS role_cod, d.drugname, d.prod_ai, d.route,
               m.ingredient, m.is_glp1, m.method, m.is_combo, m.is_compounded_or_salt,
               m.is_sglt2, m.is_dpp4
        FROM raw_drug d
        JOIN cases c ON c.primaryid = d.primaryid
        LEFT JOIN drug_map m
          ON m.raw_prod_ai IS NOT DISTINCT FROM upper(trim(d.prod_ai))
         AND m.raw_drugname IS NOT DISTINCT FROM upper(trim(d.drugname))
    """)
    dc = n("SELECT COUNT(*) FROM drug_clean")
    step("1b Keep DRUG rows of surviving case versions", "DRUG", raw_drug, dc)

    # ---------- 4. Drug role: suspect only ----------
    sus = n("SELECT COUNT(*) FROM drug_clean WHERE role_cod IN ('PS','SS')")
    step("4 Keep suspect drugs only (role_cod PS/SS; drop C, I, DN)", "DRUG", dc, sus)
    con.execute("""
        CREATE OR REPLACE TABLE case_drug AS
        SELECT primaryid, ingredient AS drug,
               bool_or(is_compounded_or_salt) AS any_compounded_or_salt,
               bool_or(is_combo) AS any_combo
        FROM drug_clean WHERE role_cod IN ('PS','SS') AND is_glp1
        GROUP BY 1, 2
        UNION ALL
        SELECT primaryid, 'GLP-1 RA (class)', bool_or(is_compounded_or_salt), bool_or(is_combo)
        FROM drug_clean WHERE role_cod IN ('PS','SS') AND is_glp1 GROUP BY 1
        UNION ALL
        SELECT primaryid, 'SGLT2i (comparator)', false, false
        FROM drug_clean WHERE role_cod IN ('PS','SS') AND is_sglt2 GROUP BY 1
        UNION ALL
        SELECT primaryid, 'DPP-4i (comparator)', false, false
        FROM drug_clean WHERE role_cod IN ('PS','SS') AND is_dpp4 GROUP BY 1
    """)
    glp1_rows = n("SELECT COUNT(*) FROM drug_clean WHERE role_cod IN ('PS','SS') AND is_glp1")
    glp1_cases = n("SELECT COUNT(*) FROM case_drug WHERE drug='GLP-1 RA (class)'")
    step("3 GLP-1 RA suspect rows collapsed to case level", "DRUG", glp1_rows, glp1_cases,
         "distinct cases with any GLP-1 RA as suspect")

    # ---------- 5. Reactions ----------
    raw_reac = n("SELECT COUNT(*) FROM raw_reac")
    con.execute("""
        CREATE OR REPLACE TABLE reac_norm AS
        SELECT r.primaryid, regexp_replace(trim(r.pt), '\\s+', ' ', 'g') AS pt_raw
        FROM raw_reac r JOIN cases c ON c.primaryid = r.primaryid
        WHERE r.pt IS NOT NULL AND trim(r.pt) <> ''
    """)
    rn = n("SELECT COUNT(*) FROM reac_norm")
    step("1c Keep REAC rows of surviving case versions", "REAC", raw_reac, rn)
    # canonical display form = most frequent spelling of each lower-cased PT
    con.execute("""
        CREATE OR REPLACE TABLE case_pt AS
        WITH canon AS (
          SELECT lower(pt_raw) AS k, arg_max(pt_raw, cnt) AS pt FROM (
            SELECT pt_raw, COUNT(*) cnt FROM reac_norm GROUP BY 1) GROUP BY 1)
        SELECT DISTINCT r.primaryid, c.pt
        FROM reac_norm r JOIN canon c ON c.k = lower(r.pt_raw)
    """)
    cp = n("SELECT COUNT(*) FROM case_pt")
    step("5 Normalise PT case/whitespace; distinct case-PT pairs", "REAC", rn, cp,
         "duplicate PT rows within a case collapsed")

    # restrict analysis population to cases that have at least one reaction
    before = n("SELECT COUNT(*) FROM cases")
    con.execute("DELETE FROM cases WHERE primaryid NOT IN (SELECT primaryid FROM case_pt)")
    after = n("SELECT COUNT(*) FROM cases")
    step("5b Drop cases with no reaction recorded", "DEMO", before, after)

    # PT flags
    pts = con.execute("SELECT pt, COUNT(*) n FROM case_pt GROUP BY 1").df()
    noise_set = {p.lower() for p in NOISE_EXACT}
    pts["is_noise"] = pts.pt.str.lower().isin(noise_set) | pts.pt.str.contains(NOISE_REGEX, regex=True)
    pts["is_intended_effect"] = pts.pt.isin(FLAG_INTENDED)
    pts["is_indication_related"] = pts.pt.isin(FLAG_INDICATION)
    con.execute("CREATE OR REPLACE TABLE pt_flags AS SELECT pt, is_noise, is_intended_effect, "
                "is_indication_related FROM pts")
    pts[pts.is_noise].sort_values("n", ascending=False).to_csv(out / "noise_pts.csv", index=False)
    print(f"noise PTs flagged: {pts.is_noise.sum():,} of {len(pts):,} distinct PTs")

    # compounded / salt counts
    comp = con.execute("""
        SELECT drug, COUNT(*) AS cases, SUM(any_compounded_or_salt::INT) AS compounded_or_salt_cases,
               SUM(any_combo::INT) AS fixed_combo_cases
        FROM case_drug GROUP BY 1 ORDER BY 2 DESC""").df()
    comp.to_csv(out / "drug_case_counts.csv", index=False)
    print(comp.to_string(index=False))

    pd.DataFrame(log).to_csv(out / "cleaning_log.csv", index=False)
    for t in ("demo_dedup", "demo_kept", "reac_norm"):
        con.execute(f"DROP TABLE IF EXISTS {t}")
    con.execute("CHECKPOINT")
    con.close()


if __name__ == "__main__":
    main()
