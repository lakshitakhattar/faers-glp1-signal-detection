"""Phase 2, step 11: simple baselines, so the fine-tuned model's gain can be measured.

(a) ADE sentence classification: TF-IDF (word 1-2 grams) + logistic regression, class-weighted.
(b) Drug / AE entity extraction: dictionary lookup of every DRUG and AE string seen in the
    training set (longest match first, case-insensitive, word boundaries).

Writes outputs/nlp/metrics_baseline.json.  Run:  python scripts/nlp/11_baselines.py
"""
import json
import warnings
import re
import sys
from pathlib import Path

import numpy as np
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import precision_recall_fscore_support

sys.path.insert(0, str(Path(__file__).parent))
from common import OUT, entity_prf, gold_spans, read_split  # noqa: E402

warnings.filterwarnings("ignore", category=FutureWarning)


def classify(train, dev, test):
    vec = TfidfVectorizer(ngram_range=(1, 2), min_df=2, sublinear_tf=True)
    Xtr = vec.fit_transform([r["text"] for r in train])
    ytr = np.array([r["label"] for r in train])
    best = None
    for C in (0.5, 1, 2, 4, 8):  # tune C on dev
        clf = LogisticRegression(C=C, class_weight="balanced", max_iter=2000).fit(Xtr, ytr)
        f1 = precision_recall_fscore_support(
            [r["label"] for r in dev], clf.predict(vec.transform([r["text"] for r in dev])),
            average="binary")[2]
        if best is None or f1 > best[0]:
            best = (f1, C, clf)
    _, C, clf = best
    yte = [r["label"] for r in test]
    p, r, f, _ = precision_recall_fscore_support(
        yte, clf.predict(vec.transform([x["text"] for x in test])), average="binary")
    return {"model": "TF-IDF + logistic regression", "C": C,
            "precision": p, "recall": r, "f1": f}


def dictionary_ner(train, test):
    lex = {}
    for rec in train:
        for e in rec["entities"]:
            lex.setdefault(rec["text"][e["start"]:e["end"]].lower(), e["type"])
    terms = sorted(lex, key=len, reverse=True)
    pattern = re.compile(r"(?<!\w)(" + "|".join(re.escape(t) for t in terms) + r")(?!\w)", re.I)
    preds = []
    for rec in test:
        preds.append({(m.start(), m.end(), lex[m.group(0).lower()])
                      for m in pattern.finditer(rec["text"])})
    return entity_prf([gold_spans(r) for r in test], preds)


def main():
    train, dev, test = (read_split(s) for s in ("train", "dev", "test"))
    cls = classify(train, dev, test)
    # NER is evaluated on ADE-positive test sentences (the corpus only annotates entities there)
    ner_test = [r for r in test if r["label"] == 1]
    ner = dictionary_ner([r for r in train if r["label"] == 1], ner_test)
    out = {"classification": cls, "ner_dictionary": ner}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "metrics_baseline.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
