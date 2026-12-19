"""Phase 3: triangulate FAERS signals with literature pairs and current US labels.

Joins at (ingredient, MedDRA PT):
  FAERS   outputs/signals_all.csv       signal_ranked = 2 of 3 methods, non-noise PT
  Lit     outputs/lit_pairs.csv         high-confidence normalised literature pairs
  Label   openFDA drug label API        current US prescribing information text per brand

Evidence class per pair:
  both             FAERS signal AND >= 1 literature abstract
  faers_only       FAERS signal, no literature pair found
  literature_only  literature pair, not a FAERS signal (reported but not disproportionate,
                   or no FAERS case at all)
Label status (separate column): term found in the label's boxed warning, warnings and
precautions, adverse reactions or postmarketing sections (automated text match + snippet).

Also produces an ESI-group view (event groups from 04_signals.py) used in the memo.
Outputs: outputs/triangulation.csv, outputs/phase3/*.csv, outputs/figures/07_triangulation.png
Run:  python scripts/17_triangulate.py
"""
import importlib.util
import json
import re
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import requests  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs"
P3 = OUT / "phase3"
LABELS = ROOT / "data" / "labels"
BRANDS = {
    "SEMAGLUTIDE": ["Ozempic", "Wegovy", "Rybelsus"],
    "TIRZEPATIDE": ["Mounjaro", "Zepbound"],
    "LIRAGLUTIDE": ["Victoza", "Saxenda"],
    "DULAGLUTIDE": ["Trulicity"],
    "EXENATIDE": ["Bydureon BCise", "Byetta"],
    "LIXISENATIDE": ["Soliqua", "Adlyxin"],
}
SECTIONS = ["boxed_warning", "warnings_and_cautions", "warnings", "adverse_reactions",
            "postmarketing_experience"]
# label wording for PTs whose MedDRA name differs from prescribing-information language
SYNONYMS = {
    "Optic ischaemic neuropathy": ["ischemic optic neuropathy", "naion"],
    "Impaired gastric emptying": ["delayed gastric emptying"],  # "delays gastric emptying" = mechanism text
    "Gastroparesis": ["gastroparesis"],
    "Cholelithiasis": ["cholelithiasis", "gallstone"],
    "Cholecystitis": ["cholecystitis"], "Cholecystitis acute": ["cholecystitis"],
    "Gallbladder disorder": ["gallbladder disease", "gallbladder"],
    "Intestinal obstruction": ["intestinal obstruction", "ileus"],
    "Ileus": ["ileus"], "Small intestinal obstruction": ["intestinal obstruction", "ileus"],
    "Medullary thyroid cancer": ["medullary thyroid carcinoma"],
    "Thyroid cancer": ["thyroid c-cell tumor", "thyroid carcinoma", "thyroid cancer"],
    "Thyroid neoplasm": ["thyroid c-cell tumor", "thyroid neoplasm"],
    "Acute kidney injury": ["acute kidney injury", "renal failure", "renal impairment"],
    "Suicidal ideation": ["suicidal ideation", "suicidal thoughts"],
    "Suicide attempt": ["suicide attempt"], "Suicidal behaviour": ["suicidal behavior"],
    "Aspiration": ["pulmonary aspiration", "aspiration"],
    "Pneumonia aspiration": ["aspiration pneumonia", "pulmonary aspiration"],
    "Alopecia": ["alopecia", "hair loss"],
    "Pancreatitis acute": ["acute pancreatitis", "pancreatitis"],
    "Pancreatitis necrotising": ["necrotizing pancreatitis", "pancreatitis"],
    "Weight decreased": ["weight loss", "weight decrease"],
    "Injection site reaction": ["injection site reaction"],
    "Hypersensitivity": ["hypersensitivity"], "Anaphylactic reaction": ["anaphylaxis", "anaphylactic"],
    "Diabetic retinopathy": ["diabetic retinopathy"],
    "Heart rate increased": ["heart rate increase", "increased heart rate", "tachycardia"],
}
PRECAUTION_RE = re.compile(r"(?:not recommended|patients with|history of|pre-?existing|"
                           r"avoid use in)[^.]{0,80}$")
UK_US = [("oedema", "edema"), ("oesophag", "esophag"), ("diarrhoea", "diarrhea"),
         ("aemia", "emia"), ("haem", "hem"), ("tumour", "tumor"), ("ischaem", "ischem"),
         ("dyspnoea", "dyspnea"), ("behaviour", "behavior"), ("glycaem", "glycem"),
         ("necrotising", "necrotizing"), ("leucocyt", "leukocyt"), ("coeliac", "celiac"),
         ("aesthes", "esthes"), ("paed", "ped")]


def us(term):
    t = term.lower()
    for a, b in UK_US:
        t = t.replace(a, b)
    return t


def load_esi():
    spec = importlib.util.spec_from_file_location("sig", ROOT / "scripts" / "04_signals.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.ESI


# ---------------------------------------------------------------- labels
def fetch_labels():
    LABELS.mkdir(parents=True, exist_ok=True)
    rows, text = [], {}
    for ing, brands in BRANDS.items():
        parts = {}
        for b in brands:
            f = LABELS / f"{b.replace(' ', '_')}.json"
            if not f.exists():
                time.sleep(0.3)
                r = requests.get("https://api.fda.gov/drug/label.json",
                                 params={"search": f'openfda.brand_name:"{b}"', "limit": 1},
                                 timeout=60)
                f.write_text(r.text if r.ok else "{}", encoding="utf-8")
            d = json.loads(f.read_text(encoding="utf-8") or "{}")
            if not d.get("results"):
                rows.append({"ingredient": ing, "brand": b, "found": False})
                continue
            res = d["results"][0]
            rows.append({"ingredient": ing, "brand": b, "found": True,
                         "effective_time": res.get("effective_time"),
                         "set_id": res.get("set_id"),
                         "sections": ", ".join(s for s in SECTIONS if s in res)})
            for s in SECTIONS:
                if s in res:
                    parts.setdefault(s, []).append(f"[{b}] " + " ".join(res[s]))
        text[ing] = {s: " ".join(v) for s, v in parts.items()}
    # class = any GLP-1 RA label
    text["GLP-1 RA (class)"] = {s: " ".join(text[i].get(s, "") for i in BRANDS) for s in SECTIONS}
    P3.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(P3 / "label_sources.csv", index=False)
    return text


def label_hit(text_by_section, pt):
    terms = SYNONYMS.get(pt, []) + [us(pt)]
    for s in SECTIONS:
        t = text_by_section.get(s, "")
        tl = t.lower()
        for term in terms:
            for m in re.finditer(r"(?<![a-z])" + re.escape(term) + r"(?![a-z])", tl):
                # skip precaution/contraindication wording, e.g. "not recommended in patients
                # with severe gastroparesis": the condition is a pre-existing state, not a
                # labeled adverse reaction
                if PRECAUTION_RE.search(tl[max(0, m.start() - 130):m.start()]):
                    continue
                a, b = max(0, m.start() - 90), min(len(t), m.end() + 90)
                return True, s, term, re.sub(r"\s+", " ", t[a:b])
    return False, None, None, None


# ---------------------------------------------------------------- triangulation
def main():
    P3.mkdir(parents=True, exist_ok=True)
    sig = pd.read_csv(OUT / "signals_all.csv")
    sig = sig[~sig.is_noise.astype(bool)]
    lit = pd.read_csv(OUT / "lit_pairs.csv")
    lit = lit[lit.high_confidence.astype(bool)]
    # literature at class level = every GLP-1 RA pair (ingredient or class mention)
    lit_cls = lit.assign(ingredient="GLP-1 RA (class)")
    lit_all = pd.concat([lit[lit.ingredient != "GLP-1 RA (class)"], lit_cls])
    lagg = (lit_all.groupby(["ingredient", "pt"], as_index=False)
            .agg(lit_abstracts=("pmid", "nunique"), lit_case_reports=("is_case_report", "sum"),
                 lit_pmids=("pmid", lambda x: ";".join(map(str, sorted(set(x))[:10])))))
    lagg = lagg.rename(columns={"ingredient": "drug"})

    f = sig[["drug", "pt", "a", "ror", "ror_lci", "ror_uci", "prr", "ic025", "n_methods",
             "signal_ranked", "is_intended_effect", "is_indication_related"]]
    t = f.merge(lagg, on=["drug", "pt"], how="outer")
    t["faers_cases"] = t.a.fillna(0).astype(int)
    t["faers_signal"] = t.signal_ranked.fillna(False).astype(bool)
    t["lit_abstracts"] = t.lit_abstracts.fillna(0).astype(int)
    t = t[t.faers_signal | (t.lit_abstracts > 0)].copy()
    t["evidence"] = np.select(
        [t.faers_signal & (t.lit_abstracts > 0), t.faers_signal,
         (t.lit_abstracts > 0) & (t.faers_cases > 0)],
        ["both", "faers_only", "literature_only (in FAERS, not disproportionate)"],
        "literature_only (no FAERS case)")

    text = fetch_labels()
    hits = [label_hit(text.get(d, {}), p) for d, p in zip(t.drug, t.pt)]
    t["on_us_label"] = [h[0] for h in hits]
    t["label_section"] = [h[1] for h in hits]
    t["label_match_term"] = [h[2] for h in hits]
    t["label_snippet"] = [h[3] for h in hits]
    t = t.drop(columns=["a", "signal_ranked"]).sort_values(
        ["drug", "evidence", "lit_abstracts", "faers_cases"], ascending=[True, True, False, False])
    t.to_csv(OUT / "triangulation.csv", index=False, float_format="%.4g")

    summ = (t.groupby(["drug", "evidence"]).size().unstack(fill_value=0))
    summ["labeled_among_both"] = t[t.evidence == "both"].groupby("drug").on_us_label.sum()
    summ = summ.fillna(0).astype(int)
    summ.to_csv(P3 / "triangulation_summary.csv")
    print(summ.to_string())

    # ---------------- ESI group view
    esi = load_esi()
    pt2grp = {p: g for g, ps in esi.items() for p in ps}
    esi_sig = pd.read_csv(OUT / "signals_esi.csv")
    esi_sig = esi_sig[esi_sig.level == "ESI group"][["drug", "term", "a", "ror", "ror_lci",
                                                     "ror_uci", "signal"]]
    esi_sig = esi_sig.rename(columns={"term": "esi_group", "a": "faers_cases",
                                      "signal": "faers_signal"})
    sens = pd.read_csv(OUT / "sensitivity_esi.csv")
    sw = sens.pivot_table(index=["drug", "term"], columns="analysis", values="signal",
                          aggfunc="first").reset_index().rename(columns={"term": "esi_group"})
    sens_cols = [c for c in ["hcp_only", "exclude_lawyer", "us_only", "active_comparator"] if c in sw]
    sw["sensitivity_survived"] = sw[sens_cols].fillna(False).astype(bool).sum(axis=1)
    sw["sensitivity_lost"] = sw[sens_cols].apply(
        lambda r: ", ".join(c for c in sens_cols if not bool(r[c]) and pd.notna(r[c])) or "none", axis=1)
    la = lit_all.assign(esi_group=lit_all.pt.map(pt2grp)).dropna(subset=["esi_group"])
    lg = (la.groupby(["ingredient", "esi_group"], as_index=False)
          .agg(lit_abstracts=("pmid", "nunique"), lit_case_reports=("is_case_report", "sum"))
          .rename(columns={"ingredient": "drug"}))
    e = (esi_sig.merge(sw[["drug", "esi_group", "sensitivity_survived", "sensitivity_lost"]],
                       on=["drug", "esi_group"], how="left")
         .merge(lg, on=["drug", "esi_group"], how="left"))
    e["lit_abstracts"] = e.lit_abstracts.fillna(0).astype(int)
    e["lit_case_reports"] = e.lit_case_reports.fillna(0).astype(int)
    lab = []
    for d, g in zip(e.drug, e.esi_group):
        h = next((label_hit(text.get(d, {}), p) for p in esi[g]
                  if label_hit(text.get(d, {}), p)[0]), (False, None, None, None))
        lab.append(h)
    e["on_us_label_auto"] = [h[0] for h in lab]
    e["label_section"] = [h[1] for h in lab]
    e["label_snippet"] = [h[3] for h in lab]
    e.to_csv(P3 / "esi_triangulation.csv", index=False, float_format="%.4g")
    print(e[e.drug == "GLP-1 RA (class)"][["esi_group", "faers_cases", "ror", "faers_signal",
                                           "sensitivity_survived", "lit_abstracts",
                                           "on_us_label_auto", "label_section"]].to_string(index=False))
    figure(e)


def figure(e):
    drugs = ["SEMAGLUTIDE", "TIRZEPATIDE", "LIRAGLUTIDE", "DULAGLUTIDE", "EXENATIDE", "LIXISENATIDE"]
    groups = list(dict.fromkeys(e.esi_group))
    fig, ax = plt.subplots(figsize=(12.5, 6.8))
    for yi, g in enumerate(groups[::-1]):
        for xi, d in enumerate(drugs):
            r = e[(e.drug == d) & (e.esi_group == g)]
            if r.empty:
                continue
            r = r.iloc[0]
            sigf, lit = bool(r.faers_signal), int(r.lit_abstracts)
            col = "#257de0" if sigf and lit else ("#9ec5f0" if sigf else ("#f2a600" if lit else "#f0f0f0"))
            ax.add_patch(plt.Rectangle((xi + 0.04, yi + 0.06), 0.92, 0.88, color=col, lw=0))
            ax.text(xi + 0.5, yi + 0.5, f"ROR {r.ror:.1f}\n{lit} abs" if pd.notna(r.ror) else f"{lit} abs",
                    ha="center", va="center", fontsize=8.5,
                    color="white" if (sigf and lit) else "#191919")
    ax.set_xlim(0, len(drugs))
    ax.set_ylim(0, len(groups))
    ax.set_xticks(np.arange(len(drugs)) + 0.5, [d.title() for d in drugs])
    ax.set_yticks(np.arange(len(groups)) + 0.5, groups[::-1])
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in ("#257de0", "#9ec5f0", "#f2a600", "#f0f0f0")]
    ax.legend(handles, ["FAERS signal + literature", "FAERS signal only", "Literature only",
                        "Neither"], ncol=4, frameon=False, loc="upper center",
              bbox_to_anchor=(0.45, 1.08))
    ax.set_title("Events of special interest: agreement between FAERS and the literature "
                 "(abs = PubMed abstracts)", loc="left", pad=30)
    fig.tight_layout()
    fig.savefig(OUT / "figures" / "07_triangulation_esi.png", dpi=150)


if __name__ == "__main__":
    main()
