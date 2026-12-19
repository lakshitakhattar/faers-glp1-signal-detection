"""Phase 2, step 10: prepare the ADE Corpus v2 with a document-level (PMID) split.

Uses the original corpus files (Gurulingappa et al. 2012), which keep the PubMed ID of every
sentence, so we can split by source document instead of by sentence:
  DRUG-AE.rel   PMID|sentence|AE|begin|end|drug|begin|end   (one line per drug-AE pair)
  ADE-NEG.txt   PMID NEG sentence                           (sentences with no ADE)

Outputs data/ade/processed/{train,dev,test}.jsonl with
  pmid, text, label (1 = sentence describes an ADE), entities [{start, end, type DRUG|AE}],
  pairs [{drug, ae}]
and outputs/nlp/ade_split_summary.csv. Also measures how much leakage a naive
sentence-level split would create (outputs/nlp/leakage_check.csv).

Run:  python scripts/nlp/10_prepare_ade.py
"""
import json
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.model_selection import GroupShuffleSplit, train_test_split

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "ade"
PROC = RAW / "processed"
OUT = ROOT / "outputs" / "nlp"
URL = "https://raw.githubusercontent.com/trunghlt/AdverseDrugReaction/master/ADE-Corpus-V2/{}"
SEED = 42


def fetch():
    import requests
    RAW.mkdir(parents=True, exist_ok=True)
    for f in ("DRUG-AE.rel", "ADE-NEG.txt"):
        if not (RAW / f).exists():
            r = requests.get(URL.format(f), timeout=60)
            r.raise_for_status()
            (RAW / f).write_bytes(r.content)


def find_all(text, term):
    """All character spans of `term` in `text` (case-sensitive, then case-insensitive)."""
    spans = [(m.start(), m.end()) for m in re.finditer(re.escape(term), text)]
    if not spans:
        spans = [(m.start(), m.end()) for m in re.finditer(re.escape(term), text, re.I)]
    return spans


def load():
    pos = defaultdict(lambda: {"pairs": set()})
    for line in (RAW / "DRUG-AE.rel").read_text(encoding="utf-8").splitlines():
        p = line.split("|")
        if len(p) < 8:
            continue
        pmid, sent, ae, drug = p[0], p[1], p[2], p[5]
        pos[(pmid, sent)]["pairs"].add((drug, ae))
    rows, missing = [], 0
    for (pmid, sent), v in pos.items():
        ents = set()
        for drug, ae in v["pairs"]:
            for typ, term in (("DRUG", drug), ("AE", ae)):
                spans = find_all(sent, term)
                missing += not spans
                ents.update((s, e, typ) for s, e in spans)
        rows.append({"pmid": pmid, "text": sent, "label": 1,
                     "entities": [{"start": s, "end": e, "type": t} for s, e, t in sorted(ents)],
                     "pairs": [{"drug": d, "ae": a} for d, a in sorted(v["pairs"])]})
    pos_texts = {r["text"] for r in rows}
    neg_seen, dropped = set(), 0
    for line in (RAW / "ADE-NEG.txt").read_text(encoding="utf-8").splitlines():
        m = re.match(r"(\d+)\s+NEG\s+(.*)$", line)
        if not m:
            continue
        pmid, sent = m.group(1), m.group(2).strip()
        if sent in pos_texts or (pmid, sent) in neg_seen:
            dropped += 1  # sentence also annotated positive, or duplicate
            continue
        neg_seen.add((pmid, sent))
        rows.append({"pmid": pmid, "text": sent, "label": 0, "entities": [], "pairs": []})
    print(f"positives {len(pos):,}, negatives {len(neg_seen):,}, "
          f"dropped neg duplicates/conflicts {dropped:,}, unmatched entity strings {missing}")
    return pd.DataFrame(rows)


def main():
    fetch()
    PROC.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    df = load()

    # document-level split: 70 / 15 / 15 of PMIDs
    gss = GroupShuffleSplit(n_splits=1, test_size=0.30, random_state=SEED)
    tr_idx, rest_idx = next(gss.split(df, groups=df.pmid))
    rest = df.iloc[rest_idx]
    gss2 = GroupShuffleSplit(n_splits=1, test_size=0.50, random_state=SEED)
    dv_idx, te_idx = next(gss2.split(rest, groups=rest.pmid))
    splits = {"train": df.iloc[tr_idx], "dev": rest.iloc[dv_idx], "test": rest.iloc[te_idx]}
    assert not set(splits["train"].pmid) & set(splits["test"].pmid)
    assert not set(splits["dev"].pmid) & set(splits["test"].pmid)

    summ = []
    for name, d in splits.items():
        with open(PROC / f"{name}.jsonl", "w", encoding="utf-8") as fh:
            for r in d.to_dict("records"):
                fh.write(json.dumps(r) + "\n")
        summ.append({"split": name, "sentences": len(d), "documents": d.pmid.nunique(),
                     "ade_sentences": int(d.label.sum()),
                     "pct_ade": round(100 * d.label.mean(), 1),
                     "drug_mentions": sum(e["type"] == "DRUG" for es in d.entities for e in es),
                     "ae_mentions": sum(e["type"] == "AE" for es in d.entities for e in es)})
    summ = pd.DataFrame(summ)
    summ.to_csv(OUT / "ade_split_summary.csv", index=False)
    print(summ.to_string(index=False))

    # what a naive sentence-level split would have done
    tr, te = train_test_split(df, test_size=0.15, random_state=SEED, stratify=df.label)
    shared = te.pmid.isin(set(tr.pmid))
    leak = pd.DataFrame([{
        "split_type": "sentence-level (naive)",
        "test_sentences": len(te),
        "test_sentences_from_docs_seen_in_train": int(shared.sum()),
        "pct": round(100 * shared.mean(), 1)},
        {"split_type": "document-level (used)", "test_sentences": len(splits["test"]),
         "test_sentences_from_docs_seen_in_train": 0, "pct": 0.0}])
    leak.to_csv(OUT / "leakage_check.csv", index=False)
    print(leak.to_string(index=False))


if __name__ == "__main__":
    main()
