"""Phase 2, step 16: final literature outputs, ICSR screening flag, model comparison.

- outputs/lit_pairs.csv          one row per (pmid, ingredient, PT) with evidence sentence
- outputs/nlp/lit_pair_summary.csv  per (ingredient, PT): abstracts, case reports, years
- outputs/nlp/icsr_flags.csv     per abstract: ICSR minimum-criteria screening flag
- outputs/nlp/model_comparison.csv  baseline vs fine-tuned metrics on the held-out test set
- outputs/figures/06_nlp_model_vs_baseline.png

ICSR screening (stretch goal): a published case can be an Individual Case Safety Report when
it has the four minimum criteria: an identifiable patient, an identifiable reporter (the authors
of a published article always are), a suspect drug and an adverse event. We flag abstracts where
  patient  = age/sex descriptor or "we report/present/describe a (case|patient|man|woman...)"
  drug     = a GLP-1 RA is named
  event    = the models extracted at least one GLP-1 RA - AE pair
and compare the flag with PubMed's "Case Reports" publication type.

Run:  python scripts/nlp/16_summarize.py
"""
import json
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from common import OUT, ROOT, glp1_ingredient  # noqa: E402

EMB_HIGH = 0.80
PATIENT_RE = re.compile(
    r"\b\d{1,3}[- ](?:year|yr|month|week|day)s?[- ]old\b|"
    r"\bwe (?:report|present|describe)\b[^.]{0,60}\b(?:case|patient|man|woman|male|female|boy|girl)\b|"
    r"\ba (?:case|patient) of\b|\b(?:a|an) (?:\w+ ){0,3}(?:man|woman|male|female|boy|girl)\b", re.I)


def ner_error_analysis():
    """Categorise test-set NER errors from errors_ner.csv by comparing missed and spurious
    strings within each sentence: boundary (same type, one string contains the other),
    type confusion (same text, other type), missed entirely, spurious entirely."""
    e = pd.read_csv(OUT / "errors_ner.csv").fillna("")
    parse = lambda s: [(x.rsplit(" [", 1)[0], x.rsplit(" [", 1)[1].rstrip("]"))  # noqa: E731
                       for x in s.split("; ") if " [" in x]
    cats = {"boundary": 0, "type_confusion": 0, "missed_entirely": 0, "spurious_entirely": 0}
    for _, r in e.iterrows():
        miss, spur = parse(r.missed), parse(r.spurious)
        used = set()
        for mt, mtyp in miss:
            hit = None
            for j, (st, styp) in enumerate(spur):
                if j in used:
                    continue
                if st.lower() == mt.lower() and styp != mtyp:
                    hit = ("type_confusion", j)
                    break
                if styp == mtyp and (st.lower() in mt.lower() or mt.lower() in st.lower()):
                    hit = ("boundary", j)
                    break
            if hit:
                cats[hit[0]] += 1
                used.add(hit[1])
            else:
                cats["missed_entirely"] += 1
        cats["spurious_entirely"] += len(spur) - len(used)
    df = pd.DataFrame([{"error_type": k, "count": v} for k, v in cats.items()])
    df["pct"] = (100 * df["count"] / df["count"].sum()).round(1)
    df.to_csv(OUT / "ner_error_analysis.csv", index=False)
    print(df.to_string(index=False))


def main():
    p = pd.read_csv(OUT / "lit_pairs_normalized.csv")
    p = p[p.pt.notna()].copy()
    # spot-check: embedding mappings below cosine 0.80 were mostly wrong (3/9 correct)
    p["high_confidence"] = (p.method != "embedding") | (p.confidence >= EMB_HIGH)
    p = p.sort_values("p_ade", ascending=False)
    lit = (p.groupby(["pmid", "ingredient", "pt"], as_index=False)
           .agg(year=("year", "first"), is_case_report=("is_case_report", "first"),
                ae_text=("ae_text", "first"), drug_text=("drug_text", "first"),
                method=("method", "first"), confidence=("confidence", "max"),
                p_ade=("p_ade", "max"), high_confidence=("high_confidence", "max"),
                sentence=("sentence", "first"), title=("title", "first")))
    # full evidence sentences stay local (data/ is not committed): abstracts are publisher text
    lit.to_csv(ROOT / "data" / "pubmed" / "lit_pairs_with_evidence.csv", index=False)
    lit.drop(columns=["sentence"]).to_csv(ROOT / "outputs" / "lit_pairs.csv", index=False)
    summ = (lit[lit.high_confidence].groupby(["ingredient", "pt"], as_index=False)
            .agg(n_abstracts=("pmid", "nunique"), n_case_reports=("is_case_report", "sum"),
                 first_year=("year", "min"), last_year=("year", "max"),
                 mean_confidence=("confidence", "mean"))
            .sort_values("n_abstracts", ascending=False))
    summ.to_csv(OUT / "lit_pair_summary.csv", index=False)
    print(f"lit pairs: {len(lit):,} (pmid, ingredient, PT) from {lit.pmid.nunique():,} abstracts; "
          f"high-confidence {int(lit.high_confidence.sum()):,}; "
          f"{len(summ):,} distinct high-confidence ingredient-PT pairs")

    # ---------------- ICSR screening
    absd = pd.read_json(ROOT / "data" / "pubmed" / "glp1_abstracts.jsonl", lines=True,
                        dtype={"pmid": str})
    absd["pmid"] = absd.pmid.astype(str)
    lit["pmid"] = lit.pmid.astype(str)
    has_pair = set(lit.pmid)
    txt = absd.title + " " + absd.abstract
    absd["crit_patient"] = txt.str.contains(PATIENT_RE)
    absd["crit_reporter"] = True  # published article: authors are identifiable reporters
    absd["crit_suspect_drug"] = txt.apply(lambda t: glp1_ingredient(t) is not None)
    absd["crit_event"] = absd.pmid.isin(has_pair)
    absd["icsr_candidate"] = absd[["crit_patient", "crit_reporter", "crit_suspect_drug",
                                   "crit_event"]].all(axis=1)
    absd["pubmed_case_report"] = absd.pub_types.apply(lambda x: "Case Reports" in x)
    absd[["pmid", "year", "title", "pubmed_case_report", "crit_patient", "crit_suspect_drug",
          "crit_event", "icsr_candidate"]].to_csv(OUT / "icsr_flags.csv", index=False)
    tp = int((absd.icsr_candidate & absd.pubmed_case_report).sum())
    fp = int((absd.icsr_candidate & ~absd.pubmed_case_report).sum())
    fn = int((~absd.icsr_candidate & absd.pubmed_case_report).sum())
    icsr = {"abstracts": len(absd), "icsr_candidates": int(absd.icsr_candidate.sum()),
            "pubmed_case_reports": int(absd.pubmed_case_report.sum()),
            "agreement_precision": tp / (tp + fp) if tp + fp else 0,
            "agreement_recall": tp / (tp + fn) if tp + fn else 0}
    (OUT / "icsr_summary.json").write_text(json.dumps(icsr, indent=2))
    print("ICSR:", icsr)

    ner_error_analysis()

    # ---------------- model comparison
    base = json.loads((OUT / "metrics_baseline.json").read_text())
    mc = json.loads((OUT / "metrics_cls.json").read_text())
    mn = json.loads((OUT / "metrics_ner.json").read_text())
    rows = [
        {"task": "ADE sentence classification", "system": base["classification"]["model"],
         **{k: base["classification"][k] for k in ("precision", "recall", "f1")}},
        {"task": "ADE sentence classification", "system": "PubMedBERT fine-tuned",
         **mc["test"]},
    ]
    for t in ("DRUG", "AE", "micro"):
        rows.append({"task": f"NER {t}", "system": "Dictionary lookup (train lexicon)",
                     **{k: base["ner_dictionary"][t][k] for k in ("precision", "recall", "f1")}})
        rows.append({"task": f"NER {t}", "system": "PubMedBERT fine-tuned",
                     **{k: mn["test"][t][k] for k in ("precision", "recall", "f1")}})
    cmp_ = pd.DataFrame(rows)
    cmp_.to_csv(OUT / "model_comparison.csv", index=False, float_format="%.3f")
    print(cmp_.round(3).to_string(index=False))

    tasks = ["ADE sentence classification", "NER DRUG", "NER AE", "NER micro"]
    fig, ax = plt.subplots(figsize=(10, 5))
    w = 0.38
    for j, (sysname, col) in enumerate([("baseline", "#b8b8b8"), ("model", "#257de0")]):
        vals = [cmp_[(cmp_.task == t)].f1.iloc[j] for t in tasks]
        bars = ax.bar([i + (j - 0.5) * w for i in range(len(tasks))], vals, width=w - 0.03,
                      color=col, label="Baseline (TF-IDF+LR / dictionary)" if j == 0
                      else "Fine-tuned PubMedBERT")
        for b_, v in zip(bars, vals):
            ax.text(b_.get_x() + b_.get_width() / 2, v + 0.01, f"{v:.2f}", ha="center",
                    fontsize=10, color="#191919")
    ax.set_xticks(range(len(tasks)), ["ADE sentence\nclassification", "NER: drug", "NER: adverse\nevent", "NER: micro"])
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("F1 on held-out test set (split by PubMed ID)")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#e6e6e6")
    ax.set_axisbelow(True)
    ax.legend(frameon=False, loc="upper left")
    ax.set_title("ADE Corpus v2: fine-tuned model vs simple baselines", loc="left")
    fig.tight_layout()
    fig.savefig(ROOT / "outputs" / "figures" / "06_nlp_model_vs_baseline.png", dpi=150)


if __name__ == "__main__":
    main()
