"""Phase 2, step 12: fine-tune a biomedical encoder for (a) ADE sentence classification and
(b) DRUG / AE named entity recognition (BIO tags). CPU-friendly plain PyTorch loop.

Default model: PubMedBERT (microsoft/BiomedNLP-BiomedBERT-base-uncased-abstract), loaded from
its safetensors revision. Length-bucketed batches with dynamic padding keep CPU time down.
The best epoch on the dev set is kept; the test set is scored once at the end.

Usage:
  python scripts/nlp/12_train.py --task cls --epochs 2
  python scripts/nlp/12_train.py --task ner --epochs 4
  python scripts/nlp/12_train.py --task cls --model nlpie/compact-biobert   # faster fallback
Outputs: models/<task>/ , outputs/nlp/metrics_<task>.json, outputs/nlp/errors_<task>.csv
"""
import argparse
import json
import random
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from sklearn.metrics import precision_recall_fscore_support
from transformers import (AutoModelForSequenceClassification, AutoModelForTokenClassification,
                          AutoTokenizer, get_linear_schedule_with_warmup)

sys.path.insert(0, str(Path(__file__).parent))
from common import LABELS, MODELS, OUT, entity_prf, gold_spans, read_split  # noqa: E402

DEFAULT_MODEL = "microsoft/BiomedNLP-BiomedBERT-base-uncased-abstract"
SAFETENSORS_REV = {DEFAULT_MODEL: "refs/pr/5"}  # HF SFconvertbot safetensors conversion
L2I = {l: i for i, l in enumerate(LABELS)}
DEVICE = "cuda" if torch.cuda.is_available() else "cpu"


def seed_all(s=42):
    random.seed(s)
    np.random.seed(s)
    torch.manual_seed(s)


def batches(n_items, lengths, bs, shuffle):
    idx = np.argsort(lengths)
    chunks = [idx[i:i + bs] for i in range(0, n_items, bs)]
    if shuffle:
        random.shuffle(chunks)
    return chunks


# ------------------------------------------------------------------ NER encoding / decoding
def encode_ner(tok, rec, max_len):
    enc = tok(rec["text"], truncation=True, max_length=max_len, return_offsets_mapping=True)
    labels = []
    ents = sorted(rec["entities"], key=lambda e: (e["type"] != "DRUG", e["start"]))
    for (s, e) in enc["offset_mapping"]:
        if s == e:  # special tokens
            labels.append(-100)
            continue
        lab = "O"
        for ent in ents:  # DRUG first: wins when a drug span sits inside an AE span
            if s >= ent["start"] and e <= ent["end"]:
                lab = ("B-" if s == ent["start"] else "I-") + ent["type"]
                break
        labels.append(L2I[lab])
    return enc, labels


def decode_ner(offsets, pred_ids, text):
    spans, cur = [], None
    for (s, e), p in zip(offsets, pred_ids):
        if s == e:
            continue
        lab = LABELS[p]
        if lab == "O":
            if cur:
                spans.append(cur)
            cur = None
            continue
        bio, typ = lab.split("-")
        # a word-piece continuation (no whitespace before it) always extends the current span
        contiguous = cur is not None and cur[1] == s
        if cur and cur[2] == typ and (bio == "I" or contiguous):
            cur = (cur[0], e, typ)
        else:
            if cur:
                spans.append(cur)
            cur = (s, e, typ)
    if cur:
        spans.append(cur)
    # strip trailing punctuation that tokenisation may attach
    out = set()
    for s, e, t in spans:
        while e > s and text[e - 1] in ".,;:)":
            e -= 1
        out.add((s, e, t))
    return out


# ------------------------------------------------------------------ train / eval
def run_epoch_cls(model, tok, data, bs, max_len, opt=None, sched=None, loss_fn=None):
    train = opt is not None
    model.train(train)
    lengths = [len(r["text"]) for r in data]
    preds, probs = np.zeros(len(data), dtype=int), np.zeros(len(data))
    t0 = time.time()
    for k, b in enumerate(batches(len(data), lengths, bs, shuffle=train)):
        enc = tok([data[i]["text"] for i in b], padding=True, truncation=True,
                  max_length=max_len, return_tensors="pt")
        dev_ = next(model.parameters()).device
        enc = enc.to(dev_)
        y = torch.tensor([data[i]["label"] for i in b], device=dev_)
        with torch.set_grad_enabled(train):
            logits = model(**enc).logits
            if train:
                loss = loss_fn(logits, y)
                loss.backward()
                torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
                opt.step()
                sched.step()
                opt.zero_grad()
        pr = torch.softmax(logits.detach(), -1)[:, 1].cpu().numpy()
        probs[b], preds[b] = pr, (pr >= 0.5).astype(int)
        if train and k % 50 == 0:
            print(f"    step {k}  loss {loss.item():.4f}  {time.time() - t0:.0f}s", flush=True)
    return preds, probs


def run_epoch_ner(model, tok, data, bs, max_len, opt=None, sched=None):
    train = opt is not None
    model.train(train)
    encs = [encode_ner(tok, r, max_len) for r in data]
    lengths = [len(e[1]) for e in encs]
    pred_spans = [None] * len(data)
    t0 = time.time()
    for k, b in enumerate(batches(len(data), lengths, bs, shuffle=train)):
        L = max(lengths[i] for i in b)
        ids = torch.full((len(b), L), tok.pad_token_id)
        att = torch.zeros((len(b), L), dtype=torch.long)
        lab = torch.full((len(b), L), -100)
        for j, i in enumerate(b):
            n = lengths[i]
            ids[j, :n] = torch.tensor(encs[i][0]["input_ids"])
            att[j, :n] = 1
            lab[j, :n] = torch.tensor(encs[i][1])
        dev_ = next(model.parameters()).device
        ids, att, lab = ids.to(dev_), att.to(dev_), lab.to(dev_)
        with torch.set_grad_enabled(train):
            out = model(input_ids=ids, attention_mask=att, labels=lab)
            if train:
                out.loss.backward()
                torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
                opt.step()
                sched.step()
                opt.zero_grad()
        pid = out.logits.detach().argmax(-1).cpu().numpy()
        for j, i in enumerate(b):
            n = lengths[i]
            pred_spans[i] = decode_ner(encs[i][0]["offset_mapping"], pid[j, :n], data[i]["text"])
        if train and k % 50 == 0:
            print(f"    step {k}  loss {out.loss.item():.4f}  {time.time() - t0:.0f}s", flush=True)
    return pred_spans


def cls_metrics(data, preds):
    y = [r["label"] for r in data]
    p, r, f, _ = precision_recall_fscore_support(y, preds, average="binary", zero_division=0)
    return {"precision": p, "recall": r, "f1": f}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--task", choices=["cls", "ner"], required=True)
    ap.add_argument("--model", default=DEFAULT_MODEL)
    ap.add_argument("--epochs", type=int, default=None)
    ap.add_argument("--bs", type=int, default=16)
    ap.add_argument("--lr", type=float, default=None)
    ap.add_argument("--max_len", type=int, default=128)
    ap.add_argument("--threads", type=int, default=6)
    ap.add_argument("--limit", type=int, default=0, help="debug: use only N training items")
    a = ap.parse_args()
    seed_all()
    torch.set_num_threads(a.threads)
    epochs = a.epochs or (2 if a.task == "cls" else 4)
    lr = a.lr or (3e-5 if a.task == "cls" else 5e-5)

    train, dev, test = (read_split(s) for s in ("train", "dev", "test"))
    if a.task == "ner":  # entities are only annotated in ADE sentences
        train, dev, test = ([r for r in d if r["label"] == 1] for d in (train, dev, test))
    if a.limit:
        train, dev = train[:a.limit], dev[:max(a.limit // 4, 50)]

    rev = SAFETENSORS_REV.get(a.model)
    tok = AutoTokenizer.from_pretrained(a.model)
    kw = dict(revision=rev, use_safetensors=True) if rev else {}
    if a.task == "cls":
        model = AutoModelForSequenceClassification.from_pretrained(a.model, num_labels=2, **kw)
        pos = np.mean([r["label"] for r in train])
        w = torch.tensor([1 / (1 - pos), 1 / pos], dtype=torch.float)
        loss_fn = torch.nn.CrossEntropyLoss(weight=(w / w.sum() * 2).to(DEVICE))  # class weights
    else:
        model = AutoModelForTokenClassification.from_pretrained(
            a.model, num_labels=len(LABELS), id2label=dict(enumerate(LABELS)), label2id=L2I, **kw)

    model.to(DEVICE)
    steps = epochs * int(np.ceil(len(train) / a.bs))
    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=0.01)
    sched = get_linear_schedule_with_warmup(opt, int(0.1 * steps), steps)
    save_dir = MODELS / a.task
    best, history = -1, []
    t_start = time.time()
    for ep in range(1, epochs + 1):
        print(f"epoch {ep}/{epochs}", flush=True)
        if a.task == "cls":
            run_epoch_cls(model, tok, train, a.bs, a.max_len, opt, sched, loss_fn)
            dp, _ = run_epoch_cls(model, tok, dev, 64, a.max_len)
            m = cls_metrics(dev, dp)
            score = m["f1"]
        else:
            run_epoch_ner(model, tok, train, a.bs, a.max_len, opt, sched)
            m = entity_prf([gold_spans(r) for r in dev], run_epoch_ner(model, tok, dev, 64, a.max_len))
            score = m["micro"]["f1"]
        history.append({"epoch": ep, "dev": m, "minutes": round((time.time() - t_start) / 60, 1)})
        print(f"  dev: {json.dumps(m)}", flush=True)
        if score > best:
            best = score
            model.save_pretrained(save_dir)
            tok.save_pretrained(save_dir)

    # test once with the best checkpoint
    if a.task == "cls":
        model = AutoModelForSequenceClassification.from_pretrained(save_dir).to(DEVICE)
        tp, tprob = run_epoch_cls(model, tok, test, 64, a.max_len)
        test_m = cls_metrics(test, tp)
        err = pd.DataFrame([{"pmid": r["pmid"], "text": r["text"], "gold": r["label"],
                             "pred": int(p), "prob_ade": round(float(q), 3)}
                            for r, p, q in zip(test, tp, tprob) if r["label"] != p])
    else:
        model = AutoModelForTokenClassification.from_pretrained(save_dir).to(DEVICE)
        ps = run_epoch_ner(model, tok, test, 64, a.max_len)
        test_m = entity_prf([gold_spans(r) for r in test], ps)
        rows = []
        for r, p in zip(test, ps):
            g = gold_spans(r)
            if g != p:
                fmt = lambda S: "; ".join(f"{r['text'][s:e]} [{t}]" for s, e, t in sorted(S))  # noqa: E731
                rows.append({"pmid": r["pmid"], "text": r["text"], "missed": fmt(g - p),
                             "spurious": fmt(p - g)})
        err = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    err.to_csv(OUT / f"errors_{a.task}.csv", index=False)
    result = {"task": a.task, "model": a.model, "epochs": epochs, "lr": lr, "batch_size": a.bs,
              "train_size": len(train), "dev_size": len(dev), "test_size": len(test),
              "best_dev": best, "test": test_m, "history": history,
              "train_minutes": round((time.time() - t_start) / 60, 1), "device": DEVICE}
    (OUT / f"metrics_{a.task}.json").write_text(json.dumps(result, indent=2))
    print("TEST:", json.dumps(test_m, indent=2))


if __name__ == "__main__":
    main()
