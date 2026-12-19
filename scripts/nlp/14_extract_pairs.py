"""Phase 2, step 14: run the fine-tuned models over the PubMed GLP-1 corpus.

1. Split title + abstract into sentences.
2. ADE classifier on every sentence.
3. NER (DRUG, AE) on sentences classified as ADE.
4. Pair every DRUG with every AE in the same ADE sentence; keep pairs whose drug is a GLP-1 RA
   (ingredient or brand) or the class itself ("GLP-1 receptor agonist").

Outputs: data/pubmed/sentences_scored.parquet, outputs/nlp/lit_pairs_raw.csv
Run:  python scripts/nlp/14_extract_pairs.py
"""
import json
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from transformers import AutoModelForSequenceClassification, AutoModelForTokenClassification, AutoTokenizer

sys.path.insert(0, str(Path(__file__).parent))
from common import MODELS, OUT, ROOT, glp1_ingredient  # noqa: E402

importlib_train = __import__("importlib").import_module
DATA = ROOT / "data" / "pubmed"
ABBR = r"(?:e\.g|i\.e|et al|vs|Dr|Fig|approx|ca|no|Mr|Mrs|Ms|St)\."
CLASS_RE = re.compile(r"glp-?1|glucagon[- ]like peptide|incretin", re.I)


def split_sentences(text):
    """Rule-based splitter: break after . ! ? when followed by space + capital/digit/bracket,
    but not after common abbreviations or inside decimals."""
    protected = re.sub(ABBR, lambda m: m.group(0).replace(".", "<DOT>"), text)
    parts = re.split(r"(?<=[.!?])\s+(?=[A-Z0-9(\[])", protected)
    return [p.replace("<DOT>", ".").strip() for p in parts if len(p.strip()) > 3]


def drug_to_ingredient(span):
    ing = glp1_ingredient(span)
    if ing:
        return ing
    if CLASS_RE.search(span):
        return "GLP-1 RA (class)"
    return None


def main():
    torch.set_num_threads(6)
    sys.path.insert(0, str(Path(__file__).parent))
    train_mod = importlib_train("12_train")
    absd = [json.loads(l) for l in open(DATA / "glp1_abstracts.jsonl", encoding="utf-8")]
    rows = []
    for a in absd:
        sents = [a["title"]] + split_sentences(a["abstract"])
        for k, s in enumerate(sents):
            rows.append({"pmid": a["pmid"], "sent_id": k, "text": s})
    sdf = pd.DataFrame(rows)
    print(f"{len(absd):,} abstracts -> {len(sdf):,} sentences", flush=True)

    # --- classification
    tok = AutoTokenizer.from_pretrained(MODELS / "cls")
    clf = AutoModelForSequenceClassification.from_pretrained(MODELS / "cls").eval()
    probs = np.zeros(len(sdf))
    order = np.argsort(sdf.text.str.len().values)
    t0 = time.time()
    with torch.no_grad():
        for i in range(0, len(order), 64):
            b = order[i:i + 64]
            enc = tok(sdf.text.iloc[b].tolist(), padding=True, truncation=True, max_length=128,
                      return_tensors="pt")
            probs[b] = torch.softmax(clf(**enc).logits, -1)[:, 1].numpy()
            if (i // 64) % 100 == 0:
                print(f"  cls {i:,}/{len(order):,} {time.time() - t0:.0f}s", flush=True)
    sdf["p_ade"] = probs
    sdf["is_ade"] = sdf.p_ade >= 0.5
    print(f"ADE sentences: {sdf.is_ade.sum():,}", flush=True)

    # --- NER on ADE sentences
    tokn = AutoTokenizer.from_pretrained(MODELS / "ner")
    ner = AutoModelForTokenClassification.from_pretrained(MODELS / "ner").eval()
    ade = sdf[sdf.is_ade].reset_index(drop=True)
    data = [{"text": t, "entities": []} for t in ade.text]
    with torch.no_grad():
        spans = train_mod.run_epoch_ner(ner, tokn, data, 64, 128)
    ade["entities"] = [sorted(s) for s in spans]

    pairs = []
    for r in ade.itertuples():
        drugs = [(s, e) for s, e, t in r.entities if t == "DRUG"]
        aes = [(s, e) for s, e, t in r.entities if t == "AE"]
        for ds, de in drugs:
            dtxt = r.text[ds:de]
            ing = drug_to_ingredient(dtxt)
            if not ing:
                continue
            for as_, ae_ in aes:
                pairs.append({"pmid": r.pmid, "sent_id": r.sent_id, "sentence": r.text,
                              "p_ade": round(r.p_ade, 3), "drug_text": dtxt, "ingredient": ing,
                              "ae_text": r.text[as_:ae_]})
    sdf = sdf.merge(ade[["pmid", "sent_id", "entities"]], on=["pmid", "sent_id"], how="left")
    sdf["entities"] = sdf.entities.apply(lambda x: json.dumps(x) if isinstance(x, list) else "[]")
    sdf.to_parquet(DATA / "sentences_scored.parquet", index=False)
    pdf = pd.DataFrame(pairs)
    meta = pd.DataFrame(absd)[["pmid", "year", "pub_types", "title"]]
    meta["is_case_report"] = meta.pub_types.apply(lambda p: "Case Reports" in p)
    pdf = pdf.merge(meta.drop(columns="pub_types"), on="pmid", how="left")
    OUT.mkdir(parents=True, exist_ok=True)
    pdf.to_csv(OUT / "lit_pairs_raw.csv", index=False)  # local only, see .gitignore
    print(f"pairs with a GLP-1 RA drug: {len(pdf):,} from {pdf.pmid.nunique():,} abstracts")
    print(pdf.ingredient.value_counts().to_string())


if __name__ == "__main__":
    main()
