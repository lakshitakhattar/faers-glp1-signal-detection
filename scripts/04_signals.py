"""Step 4: disproportionality analysis (case-level) + events of special interest + sensitivity.

For each (drug, term) with a >= 1, using case-level counts from case_drug / case_pt:
    a = cases with drug and term      b = cases with drug, without term
    c = cases without drug, with term d = all other cases
Methods: PRR (95% CI), ROR (95% CI), Yates chi-square, BCPNN Information Component (IC, IC025).
Signal rules: Evans (PRR>=2, chi2>=4, a>=3); ROR025>1 and a>=3; IC025>0.
Final signal = flagged by at least 2 of the 3 rules.

Outputs: outputs/signals_all.csv, signals_esi.csv, sensitivity_summary.csv, sensitivity_detail.csv,
         sensitivity_esi.csv, trend_quarterly.csv
Run:  python scripts/04_signals.py
"""
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd
from scipy.stats import chi2 as chi2_dist, norm

ROOT = Path(__file__).resolve().parents[1]
DB = ROOT / "faers.duckdb"
OUT = ROOT / "outputs"

DRUGS = ["SEMAGLUTIDE", "TIRZEPATIDE", "LIRAGLUTIDE", "DULAGLUTIDE", "EXENATIDE",
         "LIXISENATIDE", "GLP-1 RA (class)"]
DRUG_LABEL = {"TIRZEPATIDE": "TIRZEPATIDE (GIP/GLP-1 dual agonist)"}

# Events of special interest: group -> exact MedDRA PTs (confirmed against the PT list in the data)
ESI = {
    "Pancreatitis": ["Pancreatitis", "Pancreatitis acute", "Pancreatitis necrotising",
                     "Pancreatitis haemorrhagic", "Oedematous pancreatitis",
                     "Haemorrhagic necrotic pancreatitis", "Pancreatitis relapsing"],
    "Gastroparesis": ["Gastroparesis", "Diabetic gastroparesis", "Impaired gastric emptying"],
    "Intestinal obstruction / ileus": ["Intestinal obstruction", "Small intestinal obstruction",
                                       "Large intestinal obstruction", "Ileus", "Ileus paralytic",
                                       "Mechanical ileus", "Intestinal pseudo-obstruction",
                                       "Gastrointestinal obstruction"],
    "Cholelithiasis / cholecystitis": ["Cholelithiasis", "Cholecystitis", "Cholecystitis acute",
                                       "Cholecystitis chronic", "Cholelithiasis obstructive",
                                       "Biliary colic", "Cholecystitis infective"],
    "NAION / optic ischaemic neuropathy": ["Optic ischaemic neuropathy",
                                           "Non-arteritic anterior ischaemic optic neuropathy",
                                           "Ischaemic optic neuropathy"],
    "Suicidal ideation / behaviour": ["Suicidal ideation", "Suicide attempt", "Completed suicide",
                                      "Suicidal behaviour", "Depression suicidal"],
    "Thyroid cancer / neoplasm": ["Medullary thyroid cancer", "Thyroid cancer",
                                  "Papillary thyroid cancer", "Thyroid neoplasm",
                                  "Follicular thyroid cancer", "Thyroid C-cell hyperplasia",
                                  "Thyroid cancer metastatic"],
    "Pulmonary aspiration": ["Aspiration", "Pneumonia aspiration", "Pulmonary aspiration"],
    "Hypoglycaemia": ["Hypoglycaemia", "Hypoglycaemic unconsciousness", "Hypoglycaemic seizure",
                      "Hypoglycaemic coma", "Blood glucose decreased"],
    "Acute kidney injury": ["Acute kidney injury", "Renal failure acute", "Prerenal failure"],
    "Alopecia": ["Alopecia"],
}

ANALYSES = {
    "main": "SELECT primaryid FROM cases",
    "hcp_only": "SELECT primaryid FROM cases WHERE occp_cod IN ('MD','PH','OT','HP')",
    "exclude_lawyer": "SELECT primaryid FROM cases WHERE coalesce(occp_cod,'') <> 'LW'",
    "us_only": "SELECT primaryid FROM cases WHERE reporter_country = 'US'",
}


# ---------------------------------------------------------------- statistics
def disproportionality(a, b, c, d):
    """Vectorised PRR / ROR / chi2 / IC from 2x2 counts. Returns dict of arrays.

    Haldane correction (+0.5 to every cell) is applied to PRR/ROR only for rows where
    any cell is zero, so ratios and CIs stay finite.
    """
    a, b, c, d = (np.asarray(x, dtype=float) for x in (a, b, c, d))
    zero = (a == 0) | (b == 0) | (c == 0) | (d == 0)
    aa, bb, cc, dd = (np.where(zero, x + 0.5, x) for x in (a, b, c, d))
    n = a + b + c + d

    prr = (aa / (aa + bb)) / (cc / (cc + dd))
    se_prr = np.sqrt(1 / aa - 1 / (aa + bb) + 1 / cc - 1 / (cc + dd))
    ror = (aa * dd) / (bb * cc)
    se_ror = np.sqrt(1 / aa + 1 / bb + 1 / cc + 1 / dd)

    num = n * (np.maximum(np.abs(a * d - b * c) - n / 2, 0)) ** 2
    den = (a + b) * (c + d) * (a + c) * (b + d)
    chi2 = np.where(den > 0, num / np.where(den > 0, den, 1), 0.0)
    p = chi2_dist.sf(chi2, 1)
    # chi2 with 1 df = Z^2, so p = 2*P(Z > sqrt(chi2)); norm.logsf stays finite for huge chi2
    neg_log10_p = -(np.log(2) + norm.logsf(np.sqrt(chi2))) / np.log(10)

    # BCPNN Information Component with the Noren et al. (2013) shrinkage and credibility interval
    expected = (a + b) * (a + c) / n
    ic = np.log2((a + 0.5) / (expected + 0.5))
    ic025 = ic - 3.3 * (a + 0.5) ** -0.5 - 2 * (a + 0.5) ** -1.5
    ic975 = ic + 2.4 * (a + 0.5) ** -0.5 - 0.5 * (a + 0.5) ** -1.5

    return {
        "expected": expected,
        "prr": prr, "prr_lci": np.exp(np.log(prr) - 1.96 * se_prr),
        "prr_uci": np.exp(np.log(prr) + 1.96 * se_prr),
        "ror": ror, "ror_lci": np.exp(np.log(ror) - 1.96 * se_ror),
        "ror_uci": np.exp(np.log(ror) + 1.96 * se_ror),
        "chi2_yates": chi2, "p_value": p, "neg_log10_p": neg_log10_p,
        "ic": ic, "ic025": ic025, "ic975": ic975,
    }


def add_signal_flags(df):
    df["sig_evans"] = (df.prr >= 2) & (df.chi2_yates >= 4) & (df.a >= 3)
    df["sig_ror"] = (df.ror_lci > 1) & (df.a >= 3)
    df["sig_ic"] = df.ic025 > 0
    df["n_methods"] = df[["sig_evans", "sig_ror", "sig_ic"]].sum(axis=1)
    df["signal"] = df.n_methods >= 2
    return df


# ---------------------------------------------------------------- counting
def counts(con, drug, pop_sql, term_table, comparator_only=False):
    """Case-level a/b/c/d for one drug against every term, within a population.

    comparator_only: population = drug cases + SGLT2i/DPP-4i cases with no GLP-1 RA suspect
    (active-comparator design), intersected with pop_sql.
    """
    if comparator_only:
        pop = f"""
          SELECT primaryid FROM case_drug WHERE drug = '{drug}'
          UNION
          SELECT primaryid FROM case_drug WHERE drug IN ('SGLT2i (comparator)','DPP-4i (comparator)')
            AND primaryid NOT IN (SELECT primaryid FROM case_drug WHERE drug = 'GLP-1 RA (class)')"""
        pop = f"SELECT primaryid FROM ({pop}) WHERE primaryid IN ({pop_sql})"
    else:
        pop = pop_sql
    con.execute(f"CREATE OR REPLACE TEMP TABLE pop AS {pop}")
    N = con.execute("SELECT COUNT(*) FROM pop").fetchone()[0]
    n_drug = con.execute(
        f"SELECT COUNT(*) FROM case_drug JOIN pop USING (primaryid) WHERE drug = '{drug}'"
    ).fetchone()[0]
    df = con.execute(f"""
        WITH dcases AS (SELECT primaryid FROM case_drug JOIN pop USING (primaryid)
                        WHERE drug = '{drug}'),
             t AS (SELECT t.* FROM {term_table} t JOIN pop USING (primaryid)),
             a AS (SELECT pt, COUNT(*) AS a FROM t JOIN dcases USING (primaryid) GROUP BY pt),
             m AS (SELECT pt, COUNT(*) AS n_term FROM t GROUP BY pt)
        SELECT a.pt, a.a, m.n_term FROM a JOIN m USING (pt)
    """).df()
    df["drug"] = drug
    df["n_drug"] = n_drug
    df["N"] = N
    df["b"] = n_drug - df.a
    df["c"] = df.n_term - df.a
    df["d"] = N - df.a - df.b - df.c
    stats = disproportionality(df.a, df.b, df.c, df.d)
    for k, v in stats.items():
        df[k] = v
    return add_signal_flags(df)


def run(con, analysis, pop_sql, term_table, comparator_only=False):
    frames = [counts(con, d, pop_sql, term_table, comparator_only) for d in DRUGS]
    df = pd.concat(frames, ignore_index=True)
    df.insert(0, "analysis", analysis)
    return df


def main():
    con = duckdb.connect(str(DB))
    flags = con.execute("SELECT * FROM pt_flags").df()

    # ESI pseudo-terms: case has any PT in the group
    rows = [(g, p) for g, pts in ESI.items() for p in pts]
    esi_map = pd.DataFrame(rows, columns=["esi_group", "pt"])
    con.execute("CREATE OR REPLACE TABLE esi_map AS SELECT * FROM esi_map")
    con.execute("""CREATE OR REPLACE TABLE case_esi AS
                   SELECT DISTINCT primaryid, esi_group AS pt
                   FROM case_pt JOIN esi_map USING (pt)""")
    present = set(con.execute("SELECT DISTINCT pt FROM case_pt").df().pt)
    missing = [p for p in esi_map.pt if p not in present]
    print("ESI PTs not present in data (ignored):", missing)

    # ---------------- main analysis, PT level
    main_pt = run(con, "main", ANALYSES["main"], "case_pt")
    main_pt = main_pt.merge(flags, on="pt", how="left")
    main_pt["drug_label"] = main_pt.drug.map(lambda d: DRUG_LABEL.get(d, d))
    main_pt["signal_ranked"] = main_pt.signal & ~main_pt.is_noise.fillna(False)
    main_pt = main_pt.sort_values(["drug", "signal_ranked", "a"], ascending=[True, False, False])
    main_pt.to_csv(OUT / "signals_all.csv", index=False, float_format="%.4g")
    print("\nSignals per drug (non-noise PTs, >=2 of 3 methods):")
    print(main_pt.groupby("drug").agg(pairs=("pt", "size"), signals=("signal_ranked", "sum"),
                                      evans=("sig_evans", "sum"), ror=("sig_ror", "sum"),
                                      ic=("sig_ic", "sum")).to_string())

    # ---------------- ESI: group level + PT level
    esi_grp = run(con, "main", ANALYSES["main"], "case_esi")
    esi_grp.insert(1, "level", "ESI group")
    esi_grp = esi_grp.rename(columns={"pt": "term"})
    esi_pt = main_pt[main_pt.pt.isin(esi_map.pt)].merge(esi_map, on="pt")
    esi_pt = esi_pt.rename(columns={"pt": "term"})
    esi_pt.insert(1, "level", "PT")
    keep = ["analysis", "level", "drug", "term"] + (["esi_group"]) + [
        "a", "b", "c", "d", "n_drug", "N", "expected", "prr", "prr_lci", "prr_uci", "ror",
        "ror_lci", "ror_uci", "chi2_yates", "p_value", "ic", "ic025", "ic975",
        "sig_evans", "sig_ror", "sig_ic", "n_methods", "signal"]
    esi_grp["esi_group"] = esi_grp.term
    esi = pd.concat([esi_grp[keep], esi_pt[keep]], ignore_index=True)
    esi.to_csv(OUT / "signals_esi.csv", index=False, float_format="%.4g")
    print("\nESI group signals:")
    print(esi_grp.pivot_table(index="term", columns="drug", values="ror", aggfunc="first")
          .round(2).to_string())

    # ---------------- sensitivity analyses
    sens_pt, sens_esi = [main_pt[["analysis", "drug", "pt", "a", "ror", "ror_lci", "signal"]]], [esi_grp]
    for name, sql in ANALYSES.items():
        if name == "main":
            continue
        sens_pt.append(run(con, name, sql, "case_pt")[["analysis", "drug", "pt", "a", "ror", "ror_lci", "signal"]])
        sens_esi.append(run(con, name, sql, "case_esi").rename(columns={"pt": "term"}))
    sens_pt.append(run(con, "active_comparator", ANALYSES["main"], "case_pt", True)
                   [["analysis", "drug", "pt", "a", "ror", "ror_lci", "signal"]])
    sens_esi.append(run(con, "active_comparator", ANALYSES["main"], "case_esi", True)
                    .rename(columns={"pt": "term"}))
    allsens = pd.concat(sens_pt, ignore_index=True)

    base = main_pt[main_pt.signal_ranked][["drug", "pt", "a", "ror"]]
    wide = allsens.pivot_table(index=["drug", "pt"], columns="analysis", values="signal",
                               aggfunc="first").reset_index()
    detail = base.merge(wide, on=["drug", "pt"], how="left").fillna(
        {c: False for c in wide.columns if c not in ("drug", "pt")})
    sens_cols = ["hcp_only", "exclude_lawyer", "us_only", "active_comparator"]
    for col in sens_cols:
        detail[col] = detail[col].astype(bool)
    detail["survives_all"] = detail[sens_cols].all(axis=1)
    detail.to_csv(OUT / "sensitivity_detail.csv", index=False, float_format="%.4g")

    summ = []
    for drug, g in detail.groupby("drug"):
        for col in sens_cols + ["survives_all"]:
            summ.append({"drug": drug, "analysis": col, "main_signals": len(g),
                         "retained": int(g[col].sum()),
                         "pct_retained": round(100 * g[col].mean(), 1)})
    summ = pd.DataFrame(summ)

    esi_s = pd.concat(sens_esi, ignore_index=True)
    esi_s = esi_s[["analysis", "drug", "term", "a", "n_drug", "N", "ror", "ror_lci", "ror_uci",
                   "prr", "ic025", "n_methods", "signal"]]
    esi_s.to_csv(OUT / "sensitivity_esi.csv", index=False, float_format="%.4g")
    esi_wide = esi_s.pivot_table(index=["drug", "term"], columns="analysis", values="signal",
                                 aggfunc="first").reset_index()
    esi_wide = esi_wide[esi_wide["main"] == True]  # noqa: E712
    for col in sens_cols:
        summ = pd.concat([summ, pd.DataFrame([{
            "drug": "ESI groups (all drugs)", "analysis": col,
            "main_signals": len(esi_wide), "retained": int(esi_wide[col].fillna(False).astype(bool).sum()),
            "pct_retained": round(100 * esi_wide[col].fillna(False).astype(bool).mean(), 1)
            if len(esi_wide) else np.nan}])], ignore_index=True)
    summ.to_csv(OUT / "sensitivity_summary.csv", index=False)
    print("\nSensitivity retention:")
    print(summ.pivot_table(index="drug", columns="analysis", values="pct_retained").to_string())

    # ---------------- quarterly trend (by initial FDA receipt quarter)
    con.execute("""
        CREATE OR REPLACE TEMP TABLE cq AS
        SELECT primaryid,
               CAST(year(d) AS VARCHAR) || '-Q' || CAST(quarter(d) AS VARCHAR) AS rq
        FROM (SELECT primaryid, TRY_STRPTIME(init_fda_dt, '%Y%m%d')::DATE AS d FROM cases)
        WHERE d >= DATE '2023-01-01'
    """)
    terms = pd.concat([
        main_pt[main_pt.signal_ranked & ~main_pt.is_intended_effect.fillna(False)
                & (main_pt.drug != "GLP-1 RA (class)")]
        .nlargest(5, "a")[["drug", "pt"]].assign(source="top5_signal", table="case_pt"),
        esi_grp[esi_grp.drug == "GLP-1 RA (class)"][["drug", "term"]]
        .rename(columns={"term": "pt"}).assign(source="esi_class", table="case_esi"),
    ])
    trend = []
    for _, r in terms.iterrows():
        q = con.execute(f"""
            WITH dc AS (SELECT primaryid FROM case_drug WHERE drug = '{r.drug}'),
                 tot AS (SELECT rq, COUNT(*) AS drug_cases FROM cq JOIN dc USING (primaryid) GROUP BY rq),
                 hit AS (SELECT rq, COUNT(*) AS cases FROM cq JOIN dc USING (primaryid)
                         JOIN {r.table} t USING (primaryid) WHERE t.pt = '{r.pt.replace("'", "''")}' GROUP BY rq)
            SELECT tot.rq AS quarter, coalesce(hit.cases, 0) AS cases, tot.drug_cases
            FROM tot LEFT JOIN hit USING (rq) ORDER BY 1
        """).df()
        q["drug"], q["term"], q["source"] = r.drug, r.pt, r.source
        trend.append(q)
    trend = pd.concat(trend, ignore_index=True)
    trend["pct_of_drug_cases"] = 100 * trend.cases / trend.drug_cases
    trend.to_csv(OUT / "trend_quarterly.csv", index=False, float_format="%.4g")
    con.close()


if __name__ == "__main__":
    main()
