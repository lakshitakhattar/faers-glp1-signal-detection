"""Tests for the Phase 2 NLP helpers: entity scoring, BIO decoding, sentence splitting,
spelling normalisation, GLP-1 drug detection, and the PMID-level split (no leakage)."""
import importlib.util
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts" / "nlp"))
import common  # noqa: E402


def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / "nlp" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_entity_prf_exact_span():
    gold = [{(0, 5, "DRUG"), (10, 20, "AE")}]
    pred = [{(0, 5, "DRUG"), (10, 19, "AE"), (30, 35, "AE")}]   # AE boundary off by one = miss
    r = common.entity_prf(gold, pred)
    assert r["DRUG"]["f1"] == 1.0
    assert r["AE"]["precision"] == 0.0 and r["AE"]["recall"] == 0.0
    assert r["micro"]["precision"] == pytest.approx(1 / 3)
    assert r["micro"]["recall"] == pytest.approx(1 / 2)


def test_glp1_detection():
    assert common.glp1_ingredient("Ozempic-induced pancreatitis") == "SEMAGLUTIDE"
    assert common.glp1_ingredient("treated with Mounjaro") == "TIRZEPATIDE"
    assert common.glp1_ingredient("metformin") is None


@pytest.fixture(scope="module")
def train_mod():
    pytest.importorskip("torch")
    pytest.importorskip("transformers")
    return load("12_train")


def test_decode_ner_merges_wordpieces_and_strips_punct(train_mod):
    text = "Exenatide-induced pancreatitis."
    # tokens: [CLS] exen ##atide - induced pan ##creatitis . [SEP]
    offsets = [(0, 0), (0, 4), (4, 9), (9, 10), (10, 17), (18, 21), (21, 30), (30, 31), (0, 0)]
    L = common.LABELS
    ids = [0, L.index("B-DRUG"), L.index("I-DRUG"), 0, 0, L.index("B-AE"), L.index("B-AE"),
           0, 0]  # second piece wrongly tagged B: contiguous piece must still extend the span
    spans = train_mod.decode_ner(offsets, ids, text)
    assert spans == {(0, 9, "DRUG"), (18, 30, "AE")}


def test_encode_ner_labels(train_mod):
    from transformers import AutoTokenizer
    try:
        tok = AutoTokenizer.from_pretrained(str(common.MODELS / "ner"))
    except Exception:
        pytest.skip("trained NER model not available")
    rec = {"text": "Liraglutide caused nausea.",
           "entities": [{"start": 0, "end": 11, "type": "DRUG"}, {"start": 19, "end": 25, "type": "AE"}]}
    enc, labels = train_mod.encode_ner(tok, rec, 64)
    named = [common.LABELS[l] for l in labels if l != -100]
    assert named[0] == "B-DRUG" and "B-AE" in named
    assert all(x in ("B-DRUG", "I-DRUG") for x in named[:named.index("O")])


def test_sentence_splitter():
    ex = load("14_extract_pairs")
    s = ex.split_sentences("A 54-year-old woman (i.e. the patient) received 0.5 mg semaglutide. "
                           "She developed pancreatitis et al. reported. Lipase was 900 U/L.")
    assert len(s) == 3
    assert s[0].endswith("semaglutide.")


def test_uk_spelling():
    norm = load("15_normalize_ae")
    assert norm.uk("Hypoglycemia") == "hypoglycaemia"
    assert norm.uk("Diarrhea") == "diarrhoea"
    assert norm.uk("Esophagitis") == "oesophagitis"
    assert norm.uk("Edema peripheral") == "oedema peripheral"
    assert norm.uk("Glycemic control") == "glycaemic control"
    assert norm.uk("Angioedema") == "angioedema"
    assert norm.uk("Lymphedema") == "lymphoedema"


def test_split_is_document_level():
    files = [common.PROC / f"{s}.jsonl" for s in ("train", "dev", "test")]
    if not all(f.exists() for f in files):
        pytest.skip("run scripts/nlp/10_prepare_ade.py first")
    pmids = [{json.loads(l)["pmid"] for l in open(f, encoding="utf-8")} for f in files]
    assert not pmids[0] & pmids[1]
    assert not pmids[0] & pmids[2]
    assert not pmids[1] & pmids[2]
