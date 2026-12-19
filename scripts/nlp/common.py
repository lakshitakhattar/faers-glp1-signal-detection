"""Shared helpers for the Phase 2 NLP scripts."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PROC = ROOT / "data" / "ade" / "processed"
OUT = ROOT / "outputs" / "nlp"
MODELS = ROOT / "models"
LABELS = ["O", "B-DRUG", "I-DRUG", "B-AE", "I-AE"]

GLP1_TERMS = {
    "SEMAGLUTIDE": ["semaglutide", "ozempic", "wegovy", "rybelsus"],
    "TIRZEPATIDE": ["tirzepatide", "mounjaro", "zepbound"],
    "LIRAGLUTIDE": ["liraglutide", "victoza", "saxenda", "xultophy"],
    "DULAGLUTIDE": ["dulaglutide", "trulicity"],
    "EXENATIDE": ["exenatide", "byetta", "bydureon"],
    "LIXISENATIDE": ["lixisenatide", "adlyxin", "lyxumia", "soliqua"],
}


def read_split(name):
    with open(PROC / f"{name}.jsonl", encoding="utf-8") as fh:
        return [json.loads(line) for line in fh]


def glp1_ingredient(text):
    t = text.lower()
    for ing, terms in GLP1_TERMS.items():
        if any(term in t for term in terms):
            return ing
    return None


def entity_prf(gold, pred, types=("DRUG", "AE")):
    """Exact-span entity-level precision / recall / F1.

    gold, pred: lists (one per sentence) of iterables of (start, end, type).
    Returns {type: {precision, recall, f1, support}} plus 'micro'.
    """
    res = {}
    for t in list(types) + ["micro"]:
        tp = fp = fn = 0
        for g, p in zip(gold, pred):
            gs = {x for x in g if t == "micro" or x[2] == t}
            ps = {x for x in p if t == "micro" or x[2] == t}
            tp += len(gs & ps)
            fp += len(ps - gs)
            fn += len(gs - ps)
        prec = tp / (tp + fp) if tp + fp else 0.0
        rec = tp / (tp + fn) if tp + fn else 0.0
        f1 = 2 * prec * rec / (prec + rec) if prec + rec else 0.0
        res[t] = {"precision": prec, "recall": rec, "f1": f1, "support": tp + fn}
    return res


def gold_spans(rec):
    return {(e["start"], e["end"], e["type"]) for e in rec["entities"]}
