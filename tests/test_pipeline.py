"""Tests: signal math on hand-computed 2x2 tables, dedup keeps the latest version,
deleted cases are removed, and case-level counting does not double count."""
import importlib.util
import math
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]


def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


signals = load("04_signals")
clean = load("03_clean")


# ------------------------------------------------------------------ math
def test_prr_ror_chi2_ic_hand_computed():
    # a=20, b=80, c=100, d=9800 (N=10,000)
    r = signals.disproportionality([20], [80], [100], [9800])
    prr = (20 / 100) / (100 / 9900)                       # 19.8
    ror = (20 * 9800) / (80 * 100)                        # 24.5
    se_ror = math.sqrt(1 / 20 + 1 / 80 + 1 / 100 + 1 / 9800)
    se_prr = math.sqrt(1 / 20 - 1 / 100 + 1 / 100 - 1 / 9900)
    chi2 = 10000 * (abs(20 * 9800 - 80 * 100) - 5000) ** 2 / (100 * 9900 * 120 * 9880)
    expected = 100 * 120 / 10000                          # 1.2
    ic = math.log2(20.5 / 1.7)
    assert r["prr"][0] == pytest.approx(prr)
    assert r["ror"][0] == pytest.approx(ror)
    assert r["ror_lci"][0] == pytest.approx(math.exp(math.log(ror) - 1.96 * se_ror))
    assert r["ror_uci"][0] == pytest.approx(math.exp(math.log(ror) + 1.96 * se_ror))
    assert r["prr_lci"][0] == pytest.approx(math.exp(math.log(prr) - 1.96 * se_prr))
    assert r["chi2_yates"][0] == pytest.approx(chi2)
    assert r["expected"][0] == pytest.approx(expected)
    assert r["ic"][0] == pytest.approx(ic)
    assert r["ic025"][0] == pytest.approx(ic - 3.3 * 20.5 ** -0.5 - 2 * 20.5 ** -1.5)


def test_no_disproportionality_gives_ratio_one():
    # drug reports the event at exactly the background rate
    r = signals.disproportionality([10], [90], [100], [900])
    assert r["prr"][0] == pytest.approx(1.0)
    assert r["ror"][0] == pytest.approx(1.0)
    assert r["chi2_yates"][0] == pytest.approx(0.0)


def test_zero_cell_uses_haldane_and_stays_finite():
    r = signals.disproportionality([5], [10], [0], [1000])
    assert np.isfinite(r["ror"][0]) and np.isfinite(r["ror_lci"][0])
    assert r["ror"][0] == pytest.approx((5.5 * 1000.5) / (10.5 * 0.5))


def test_signal_rules():
    df = pd.DataFrame({"a": [3, 2], "b": [10, 10], "c": [5, 5], "d": [10000, 10000]})
    for k, v in signals.disproportionality(df.a, df.b, df.c, df.d).items():
        df[k] = v
    df = signals.add_signal_flags(df)
    assert df.signal.tolist() == [True, False]            # a=2 fails Evans and ROR rule
    assert not df.sig_evans[1] and not df.sig_ror[1]


# ------------------------------------------------------------------ cleaning
DEMO_COLS = ["primaryid", "caseid", "caseversion", "fda_dt", "init_fda_dt", "event_dt", "sex",
             "age", "age_cod", "wt", "wt_cod", "occp_cod", "rept_cod", "reporter_country",
             "occr_country", "quarter"]


@pytest.fixture()
def toy_db(tmp_path):
    db = tmp_path / "toy.duckdb"
    con = duckdb.connect(str(db))
    demo = pd.DataFrame([
        # case 1 has two versions: v2 (later fda_dt) must win
        ["11", "1", "1", "20230105", "20230105", "", "F", "50", "YR", "70", "KG", "MD", "EXP", "US", "US", "23Q1"],
        ["12", "1", "2", "20230410", "20230105", "", "F", "50", "YR", "70", "KG", "MD", "EXP", "US", "US", "23Q2"],
        # case 2: same fda_dt twice -> highest primaryid wins
        ["21", "2", "1", "20230301", "20230301", "", "M", "600", "MON", "150", "LBS", "LW", "EXP", "US", "US", "23Q1"],
        ["22", "2", "2", "20230301", "20230301", "", "M", "600", "MON", "150", "LBS", "LW", "EXP", "US", "US", "23Q1"],
        # case 3: deleted by FDA
        ["31", "3", "1", "20230301", "20230301", "", "M", "40", "YR", "", "", "MD", "EXP", "US", "US", "23Q1"],
        # case 4: background case, implausible age
        ["41", "4", "1", "20230301", "20230301", "", "M", "200", "YR", "", "", "CN", "EXP", "GB", "GB", "23Q1"],
    ], columns=DEMO_COLS)
    drug = pd.DataFrame([
        # old version of case 1 lists a different drug: must be ignored
        ["11", "1", "1", "PS", "METFORMIN", "METFORMIN", "", "23Q1"],
        # current version of case 1: Ozempic on two rows (PS and SS) -> one case
        ["12", "1", "1", "PS", "OZEMPIC", "SEMAGLUTIDE", "", "23Q2"],
        ["12", "1", "2", "SS", "OZEMPIC 0.5MG PEN", "", "", "23Q2"],
        ["22", "2", "1", "PS", "MOUNJARO", "TIRZEPATIDE", "", "23Q1"],
        ["31", "3", "1", "PS", "WEGOVY", "SEMAGLUTIDE", "", "23Q1"],
        ["41", "4", "1", "PS", "ASPIRIN", "ASPIRIN", "", "23Q1"],
        ["41", "4", "2", "C", "TRULICITY", "DULAGLUTIDE", "", "23Q1"],  # concomitant only
    ], columns=["primaryid", "caseid", "drug_seq", "role_cod", "drugname", "prod_ai", "route", "quarter"])
    reac = pd.DataFrame([
        ["11", "1", "Headache", "23Q1"],
        ["12", "1", "Pancreatitis", "23Q2"],
        ["12", "1", "pancreatitis ", "23Q2"],                 # duplicate, different case/space
        ["12", "1", "Nausea", "23Q2"],
        ["22", "2", "Nausea", "23Q1"],
        ["31", "3", "Pancreatitis", "23Q1"],
        ["41", "4", "Pancreatitis", "23Q1"],
    ], columns=["primaryid", "caseid", "pt", "quarter"])
    con.execute("CREATE TABLE raw_demo AS SELECT * FROM demo")
    con.execute("CREATE TABLE raw_drug AS SELECT * FROM drug")
    con.execute("CREATE TABLE raw_reac AS SELECT * FROM reac")
    con.execute("CREATE TABLE deleted_cases AS SELECT '3' AS caseid, 'x' AS source_file")
    con.close()
    clean.main(db=db, out=tmp_path / "out")
    return duckdb.connect(str(db))


def test_dedup_keeps_latest_version(toy_db):
    got = dict(toy_db.execute("SELECT caseid, primaryid FROM cases").fetchall())
    assert got["1"] == "12"          # later fda_dt
    assert got["2"] == "22"          # tie on fda_dt -> highest primaryid


def test_deleted_case_removed(toy_db):
    assert toy_db.execute("SELECT COUNT(*) FROM cases WHERE caseid='3'").fetchone()[0] == 0
    assert toy_db.execute("SELECT COUNT(*) FROM cases").fetchone()[0] == 3


def test_case_level_counting_no_double_count(toy_db):
    # case 1 has semaglutide on two rows and pancreatitis on two rows -> one case-PT pair
    a = toy_db.execute("""SELECT COUNT(*) FROM case_drug JOIN case_pt USING (primaryid)
                          WHERE drug='SEMAGLUTIDE' AND pt='Pancreatitis'""").fetchone()[0]
    assert a == 1
    assert toy_db.execute("SELECT COUNT(*) FROM case_drug WHERE drug='SEMAGLUTIDE'").fetchone()[0] == 1
    df = signals.counts(toy_db, "SEMAGLUTIDE", "SELECT primaryid FROM cases", "case_pt")
    row = df[df.pt == "Pancreatitis"].iloc[0]
    assert (row.a, row.b, row.c, row.d) == (1, 0, 1, 1)   # N = 3 surviving cases


def test_old_version_drug_and_concomitant_ignored(toy_db):
    drugs = set(toy_db.execute("SELECT drug FROM case_drug").df().drug)
    assert "DULAGLUTIDE" not in drugs                     # role C only
    assert {"SEMAGLUTIDE", "TIRZEPATIDE", "GLP-1 RA (class)"} <= drugs


def test_patient_field_conversion(toy_db):
    r = dict(toy_db.execute("SELECT caseid, age_yr FROM cases").fetchall())
    assert r["2"] == pytest.approx(50.0)                  # 600 months
    assert r["4"] is None                                  # 200 years is implausible
    wt = toy_db.execute("SELECT wt_kg FROM cases WHERE caseid='2'").fetchone()[0]
    assert wt == pytest.approx(68.04, abs=0.01)
