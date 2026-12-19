"""Phase 2, step 15: normalise extracted AE text to MedDRA Preferred Terms without a MedDRA
licence, using the PTs that already appear in FAERS REAC as the target vocabulary.

Cascade (first hit wins), each with a confidence score:
  1. exact        case-insensitive match, after US -> UK spelling normalisation (FAERS uses UK
                  MedDRA spelling: hypoglycaemia, oedema, diarrhoea ...)      confidence 1.0
  2. fuzzy        rapidfuzz token_sort_ratio >= 92 against all PTs          confidence = ratio/100
  3. embedding    cosine similarity with BioLORD-2023 sentence embeddings   confidence = cosine
                  (kept if >= 0.55, else 'unmapped')
Also writes a 50-row random sample for manual spot-checking (outputs/nlp/normalization_spotcheck.csv).

Run:  python scripts/nlp/15_normalize_ae.py
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rapidfuzz import fuzz, process, utils

sys.path.insert(0, str(Path(__file__).parent))
from common import OUT, ROOT  # noqa: E402

EMB_MODEL = "FremyCompany/BioLORD-2023"
FUZZY_MIN, EMB_MIN = 92, 0.55
SPELL = [(r"(?<![ao])emia\b", "aemia"), (r"(?<!o)edema", "oedema"),
         (r"esophag", "oesophag"), (r"diarrhea", "diarrhoea"), (r"tumor", "tumour"),
         (r"hemorrhag", "haemorrhag"), (r"hematom", "haematom"), (r"\bhemat", "haemat"),
         (r"\bhemo", "haemo"), (r"anemia", "anaemia"), (r"ischemi", "ischaemi"),
         (r"leukocyt", "leucocyt"), (r"\bfetal", "foetal"), (r"orthopedic", "orthopaedic"),
         (r"celiac", "coeliac"), (r"ileus\b", "ileus"), (r"gonorrhea", "gonorrhoea"),
         (r"dyspnea", "dyspnoea"), (r"apnea", "apnoea"), (r"estrogen", "oestrogen"),
         (r"color", "colour"), (r"pediatric", "paediatric"), (r"hypoglycemic", "hypoglycaemic"),
         (r"glycemic", "glycaemic"), (r"cecum", "caecum"), (r"behavior", "behaviour")]


# Common clinical abbreviations / synonyms in GLP-1 literature -> FAERS PT
ABBREV = {"naion": "Optic ischaemic neuropathy",
          "nonarteritic anterior ischemic optic neuropathy": "Optic ischaemic neuropathy",
          "non-arteritic anterior ischemic optic neuropathy": "Optic ischaemic neuropathy",
          "aki": "Acute kidney injury", "dka": "Diabetic ketoacidosis",
          "gerd": "Gastrooesophageal reflux disease", "mtc": "Medullary thyroid cancer",
          "weight loss": "Weight decreased", "gi bleeding": "Gastrointestinal haemorrhage",
          "ap": None, "si": None}
# Generic phrases that name no specific event: kept in the output but not mapped to a PT
GENERIC_RE = re.compile(
    r"^(?:serious |severe |mild |other |any |drug[- ]related |treatment[- ]emergent |gi |"
    r"gastrointestinal )*(?:adverse (?:events?|effects?|reactions?|drug reactions?)|aes?|saes?|teaes?|"
    r"side[- ]effects?|toxicit(?:y|ies)|complications?|events?|symptoms?|disorders?|"
    r"intolerance)$", re.I)


def is_junk(t):
    t = t.strip()
    return len(t) < 3 or not re.search(r"[a-z]{3}", t.lower()) or t.startswith("-")


def uk(s):
    s = s.lower().strip()
    for a, b in SPELL:
        s = re.sub(a, b, s)
    return re.sub(r"\s+", " ", s)


def pt_vocab():
    path = OUT / "faers_pt_vocab.csv"
    if path.exists():
        return pd.read_csv(path)
    import duckdb
    con = duckdb.connect(str(ROOT / "faers.duckdb"), read_only=True)
    v = con.execute("SELECT pt, COUNT(*) AS faers_cases FROM case_pt GROUP BY pt").df()
    v.to_csv(path, index=False)
    return v


def main():
    pairs = pd.read_csv(OUT / "lit_pairs_raw.csv")
    vocab = pt_vocab()
    pts = vocab.pt.tolist()
    key = {}
    for p in pts:  # prefer the PT with the most FAERS cases when keys collide
        k = uk(p)
        if k not in key:
            key[k] = p
    terms = pd.Series(pairs.ae_text.dropna().unique())
    res = {}
    for t in terms:
        if is_junk(t):
            res[t] = (None, "junk_span", 0.0)
        elif t.lower().strip() in ABBREV:
            v = ABBREV[t.lower().strip()]
            res[t] = (v, "abbreviation", 1.0) if v else (None, "ambiguous_abbrev", 0.0)
        elif GENERIC_RE.match(t.strip()):
            res[t] = (None, "generic", 0.0)

    # 1 exact
    for t in terms:
        if t not in res and uk(t) in key:
            res[t] = (key[uk(t)], "exact", 1.0)
    # 2 fuzzy
    keys = list(key)
    for t in terms:
        if t in res:
            continue
        m = process.extractOne(uk(t), keys, scorer=fuzz.token_sort_ratio,
                               processor=utils.default_process, score_cutoff=FUZZY_MIN)
        if m:
            res[t] = (key[m[0]], "fuzzy", m[1] / 100)
    # 3 embedding
    left = [t for t in terms if t not in res]
    if left:
        from sentence_transformers import SentenceTransformer
        model = SentenceTransformer(EMB_MODEL, model_kwargs={"use_safetensors": True})
        pe = model.encode(pts, batch_size=256, normalize_embeddings=True, show_progress_bar=False)
        te = model.encode(left, batch_size=256, normalize_embeddings=True, show_progress_bar=False)
        sims = te @ pe.T
        best = sims.argmax(1)
        for t, j, row in zip(left, best, sims):
            s = float(row[j])
            res[t] = (pts[j], "embedding", s) if s >= EMB_MIN else (None, "unmapped", s)

    m = pd.DataFrame([(t, *v) for t, v in res.items()],
                     columns=["ae_text", "pt", "method", "confidence"])
    out = pairs.merge(m, on="ae_text", how="left")
    out.to_csv(OUT / "lit_pairs_normalized.csv", index=False)
    m.to_csv(OUT / "ae_normalization_map.csv", index=False)
    print(m.method.value_counts().to_string())
    print(f"distinct AE strings: {len(m):,}")

    # 50-row stratified sample for manual review (per distinct string, weighted to methods)
    mapped = m[m.pt.notna()]
    quota = {"exact": 10, "abbreviation": 3, "fuzzy": 12}
    samp = pd.concat([g.sample(min(len(g), quota.get(name, 25)), random_state=42)
                      for name, g in mapped.groupby("method")])
    if len(samp) < 50:
        extra = mapped[~mapped.ae_text.isin(samp.ae_text)]
        samp = pd.concat([samp, extra.sample(min(50 - len(samp), len(extra)), random_state=42)])
    samp = samp.assign(correct="", reviewer_note="")
    sc = OUT / "normalization_spotcheck.csv"
    if not sc.exists():  # never overwrite a completed manual review
        samp.to_csv(sc, index=False)


if __name__ == "__main__":
    main()
