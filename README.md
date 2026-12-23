# GLP-1 Receptor Agonist Safety Signal Detection in FAERS

Disproportionality analysis of FDA Adverse Event Reporting System (FAERS) data for six GLP-1
receptor agonists, 2023 Q1 to 2026 Q3. The pipeline is reproducible: raw quarterly files go in,
signal tables, figures and an interactive dashboard come out.

This is Phase 1 of a three-part project:
1. FAERS signal detection.
2. Literature NLP: a fine-tuned biomedical language model extracting drug and adverse event
   pairs from PubMed (see "Phase 2" below).
3. Triangulation of both evidence streams with US labels, and a signal assessment memo (see "Phase 3" below).

> Signals in this project mean **disproportionate reporting**, not causation.

## Problem

GLP-1 receptor agonists (semaglutide, liraglutide, dulaglutide, exenatide, lixisenatide) and
the GIP/GLP-1 dual agonist tirzepatide are now among the most widely used drugs in the US.
Post-marketing surveillance has raised questions about gastroparesis, pancreatitis, NAION,
suicidality and other events.

This project screens FAERS for drug-event pairs reported more often than expected, and checks
how robust they are to reporter type, country, litigation-driven reports and confounding by
indication.

## Data

- **Source:** [FDA FAERS Quarterly Data Extract Files](https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html)
  (ASCII), 15 quarters from 2023 Q1 to 2026 Q3.
- **Tables:** DEMO, DRUG, REAC, OUTC, RPSR, THER and INDI, plus the FDA deleted-case lists.
- **Raw size:** 6,151,833 DEMO rows, 27,924,656 DRUG rows, 21,384,204 REAC rows.
  All 105 files parsed with 0 rejected rows (`outputs/load_log.csv`).

## Pipeline

```mermaid
flowchart LR
    A[FDA FAERS<br/>15 quarterly zips] -->|01_download.py| B[data/ASCII<br/>$-delimited txt]
    B -->|02_load.py| C[(DuckDB<br/>raw_* tables)]
    C -->|03_clean.py| D[Dedup by caseid<br/>remove deleted<br/>drug normalisation<br/>suspect role only<br/>PT cleanup + noise flags]
    D --> E[case_drug / case_pt<br/>one row per case]
    E -->|04_signals.py| F[PRR, ROR, chi2, IC<br/>2-of-3 signal rule<br/>ESIs + sensitivity]
    F -->|05_report.py| G[CSVs, figures,<br/>Plotly dashboard,<br/>Tableau extracts]
```

## Methods

**Cleaning** (every rule, with counts, is in [`docs/decisions.md`](docs/decisions.md) and
`outputs/cleaning_log.csv`):

| Step | Before | After |
|---|---:|---:|
| Deduplicate: keep latest `fda_dt` per `caseid` (tie-break highest `primaryid`) | 6,151,833 report versions | 5,297,424 cases |
| Remove FDA-deleted caseids | 5,297,424 | **5,269,853 cases** |
| Keep suspect drugs only (`role_cod` PS/SS) | 20,596,620 drug rows | 12,656,878 |
| GLP-1 RA suspect rows collapsed to cases | 711,139 rows | **273,278 cases** |
| Collapse duplicate PTs within a case | 16,375,525 reaction rows | 16,184,512 case-PT pairs |

- **Drug normalisation:** ingredient stems and brand names are matched across `prod_ai` and
  `drugname` together.
  - 520 distinct raw GLP-1 name strings were mapped (366 of them by brand name only).
  - Fixed-dose insulin combinations (Xultophy, Soliqua) are flagged, as are compounded and salt
    forms (392 cases).
- **Noise PTs:** 385 non-clinical PTs are excluded from ranking. They cover medication errors,
  device and product issues, off-label use, and "drug ineffective".
- **Flagged but kept:** intended effects (weight decreased) and indication-related terms
  (blood glucose increased).

**Disproportionality** (case-level counts, background = all 5,269,853 deduplicated cases):

| Method | Formula | Signal threshold |
|---|---|---|
| PRR | `[a/(a+b)] / [c/(c+d)]` | Evans: PRR >= 2, Yates chi-square >= 4, a >= 3 |
| ROR | `ad/bc`, 95% CI `exp(ln ROR +/- 1.96*sqrt(1/a+1/b+1/c+1/d))` | ROR025 > 1 and a >= 3 |
| IC (BCPNN) | `log2((a+0.5)/(E+0.5))`, IC025 via Noren et al. (2013) | IC025 > 0 |

**A pair is a signal when at least 2 of the 3 methods flag it.** The analysis is run for each
ingredient and for the GLP-1 RA class.

## Key results

| | Cases | Signals (non-noise PTs, 2 of 3 methods) |
|---|---:|---:|
| Semaglutide | 75,478 | 662 |
| Tirzepatide (GIP/GLP-1) | 169,472 | 237 |
| Dulaglutide | 21,821 | 190 |
| Liraglutide | 6,324 | 326 |
| Exenatide | 2,775 | 88 |
| Lixisenatide | 1,546 | 19 |
| GLP-1 RA class | 273,278 | 466 |

**Events of special interest, GLP-1 RA class** (`outputs/signals_esi.csv`):

| Event group | Cases (a) | ROR (95% CI) | PRR | IC025 | Signal |
|---|---:|---|---:|---:|---|
| Gastroparesis (incl. impaired gastric emptying) | 6,108 | 60.51 (57.46 to 63.73) | 59.18 | 3.84 | Yes |
| NAION / optic ischaemic neuropathy | 1,327 | 54.66 (49.10 to 60.86) | 54.40 | 3.75 | Yes |
| Thyroid cancer / neoplasm | 533 | 5.43 (4.93 to 5.99) | 5.43 | 1.99 | Yes |
| Cholelithiasis / cholecystitis | 2,590 | 5.36 (5.13 to 5.60) | 5.32 | 2.05 | Yes |
| Pancreatitis | 3,814 | 5.17 (4.99 to 5.36) | 5.12 | 2.02 | Yes |
| Hypoglycaemia | 3,943 | 5.15 (4.97 to 5.34) | 5.09 | 2.02 | Yes |
| Intestinal obstruction / ileus | 3,006 | 3.41 (3.28 to 3.54) | 3.38 | 1.53 | Yes |
| Alopecia | 3,871 | 1.91 (1.84 to 1.97) | 1.90 | 0.80 | Yes |
| Suicidal ideation / behaviour | 1,546 | 0.65 (0.61 to 0.68) | 0.65 | -0.68 | No |
| Acute kidney injury | 1,301 | 0.55 (0.52 to 0.58) | 0.55 | -0.92 | No |
| Pulmonary aspiration | 257 | 0.54 (0.48 to 0.61) | 0.54 | -1.05 | No |

**Observations:**
- Semaglutide has the strongest NAION reporting (ROR 121.3, 1,125 cases) and the strongest
  gastroparesis reporting (ROR 90.7). Tirzepatide's corresponding RORs are much lower
  (3.5 and 8.8).
- Suicidal ideation/behaviour is a weak signal for semaglutide (ROR 1.34, 95% CI 1.25 to 1.43)
  and liraglutide (ROR 1.54). It is not a signal for tirzepatide, dulaglutide or the class,
  and both single-agent signals are lost in the US-only analysis.
- Among tirzepatide reports, the most frequent PT overall is "Incorrect dose administered"
  (31,421 cases). It is excluded from ranking as a medication error, but it points to a
  dosing-error pattern worth reviewing on its own.

![Forest plot of events of special interest](outputs/figures/03_forest_esi.png)

![Top 20 signals per drug](outputs/figures/01_top20_signals_per_drug.png)

## Sensitivity analyses

Share of main-analysis signals that remain signals (`outputs/sensitivity_summary.csv`):

| | Exclude lawyer | US only | HCP only | Active comparator (SGLT2i/DPP-4i) | All four |
|---|---:|---:|---:|---:|---:|
| Semaglutide (662) | 99.2% | 78.5% | 57.9% | 43.7% | 27.3% |
| Tirzepatide (237) | 99.6% | 77.2% | 63.3% | 47.3% | 36.3% |
| GLP-1 RA class (466) | 98.9% | 68.5% | 72.3% | 37.3% | 27.5% |
| ESI groups, all drugs (46) | 97.8% | 91.3% | 91.3% | 76.1% | n/a |

**What survives:**
- **Robust in all analyses, class level:** gastroparesis, NAION, cholelithiasis/cholecystitis,
  intestinal obstruction/ileus, and thyroid cancer/neoplasm.
- **Lost against the active comparator:**
  - **Hypoglycaemia** (all agents except lixisenatide). This is expected: the comparators are
    themselves diabetes drugs, so it is confounding by indication.
  - **Pancreatitis** at class level and for tirzepatide and dulaglutide. DPP-4 inhibitors carry
    their own pancreatitis label warning, which shrinks the contrast.
- **Excluding lawyer reports changed almost nothing.** Only 1,932 GLP-1 RA cases are coded
  `LW`, so litigation-driven reports are probably submitted under other reporter types.
  `occp_cod` alone is a weak filter for litigation.
- **Health-professional-only reports** lost the most signals, mainly non-specific consumer PTs.

![Sensitivity retention](outputs/figures/05_sensitivity_retention.png)

The quarterly trend (`outputs/figures/04_quarterly_trend_top5.png`) shows steadily rising
tirzepatide reporting. Semaglutide nausea reports spike in 2025 Q3 and 2026 Q2, which suggests
batch submissions rather than a change in risk.

## Phase 2: Literature NLP (automated literature surveillance)

Pharmacovigilance teams must screen the published literature for adverse events. Phase 2
automates part of that screening for GLP-1 RAs with a fine-tuned biomedical language model.

```mermaid
flowchart LR
    A[ADE Corpus v2<br/>21k sentences, PMIDs] -->|split by PMID| B[train / dev / test]
    B --> C[PubMedBERT fine-tuning<br/>sentence classifier + BIO NER]
    D[PubMed E-utilities<br/>4,058 GLP-1 AE abstracts] --> E[sentence split]
    C --> F[ADE sentences -> DRUG + AE spans]
    E --> F
    F --> G[GLP-1 drug-AE pairs]
    G -->|exact / fuzzy / BioLORD embedding| H[FAERS MedDRA PTs]
```

**Training data:** ADE Corpus v2 (Gurulingappa et al. 2012), using the original files with
PubMed IDs. 4,272 ADE and 16,688 non-ADE sentences.
- **Split by document (PMID), 70/15/15.** A naive sentence-level split would put 99.8% of test
  sentences in abstracts already seen in training (`outputs/nlp/leakage_check.csv`).
- **Class imbalance (about 20% ADE)** is handled with class weights.

**Model:** PubMedBERT (`microsoft/BiomedNLP-BiomedBERT-base-uncased-abstract`) fine-tuned on a
laptop CPU (NER 29 min, classifier 72 min). `notebooks/train_colab.ipynb` gives the GPU path.

**Held-out test results** (F1; NER is exact-span match):

| Task | Baseline | Fine-tuned PubMedBERT |
|---|---:|---:|
| ADE sentence classification | 0.68 (TF-IDF + logistic regression) | **0.87** (P 0.86, R 0.89) |
| NER: drug | 0.77 (training-set dictionary) | **0.95** |
| NER: adverse event | 0.46 | **0.82** |
| NER: micro | 0.60 | **0.88** |

![Model vs baseline](outputs/figures/06_nlp_model_vs_baseline.png)

**Error analysis:** 36% of NER test errors are boundary disagreements (for example "rash" vs
"Fixed drug rash"), not missed concepts (`outputs/nlp/ner_error_analysis.csv`,
`errors_ner.csv`).

**Literature corpus and extraction:**
- **Corpus:** 4,058 PubMed abstracts (2015 to 2026; 617 case reports), split into 50,206
  sentences. 2,583 were classified as ADE sentences.
- **Extraction:** 4,615 GLP-1 RA drug-AE mentions from 1,018 abstracts.

**Normalisation without a MedDRA licence:** extracted AE text is mapped to the PTs that occur
in FAERS, in this order:
1. Exact match after US to UK spelling conversion.
2. Abbreviation map (NAION, AKI and others).
3. Fuzzy match (rapidfuzz).
4. Embedding similarity (BioLORD-2023).

**Spot-check of 50 mappings: 84% correct.**
- Exact, abbreviation and fuzzy matches: 100%.
- Embedding matches with cosine >= 0.80: 88%.
- Embedding matches below 0.80: 33%. These are kept but flagged low-confidence.

**Result:** 2,524 high-confidence (abstract, drug, PT) pairs and 1,153 distinct drug-PT pairs
(`outputs/lit_pairs.csv`, `outputs/nlp/lit_pair_summary.csv`). The most reported pair in the
literature is semaglutide + optic ischaemic neuropathy (NAION, 51 abstracts), which is also
semaglutide's strongest FAERS signal.

**ICSR screening flag (stretch):** abstracts with an identifiable patient, a suspect GLP-1 RA
and an extracted AE. 320 were flagged; 89% are PubMed-tagged case reports, and 46% of case
reports were flagged.

**Phase 2 limitations:**
- The ADE corpus (pre-2012 case reports) is older than the GLP-1 literature.
- Exact-span scoring is strict.
- Pairs are taken from sentence co-occurrence, so a drug and an event in the same ADE sentence
  are assumed related.
- The PT vocabulary only includes terms that appear in FAERS.
- Normalisation accuracy comes from a 50-item spot-check.

## Phase 3: Triangulation and signal assessment

`scripts/17_triangulate.py` joins FAERS signals and high-confidence literature pairs at
(ingredient, MedDRA PT). It then checks each pair against current US labels from the
openFDA drug label API: boxed warning, warnings and precautions, and adverse reactions. Mentions
that describe a precaution ("not recommended in patients with severe gastroparesis") are not
counted as labeled.

| Evidence class (individual drugs) | Drug-PT pairs |
|---|---:|
| FAERS signal and literature | 281 (115 found in the US label) |
| FAERS signal only | 1,241 |
| Literature only, in FAERS but not disproportionate | 532 |
| Literature only, no FAERS case | 176 |

![FAERS vs literature for events of special interest](outputs/figures/07_triangulation_esi.png)

The memo lists 29 unlabeled pairs that are supported by both sources, robust in all four
sensitivity analyses and described in at least 2 abstracts.

**Highlights:**
- **NAION with semaglutide.** The strongest FAERS signal (ROR 121) and the most-published pair
  (51 abstracts). It appears on the tirzepatide (Zepbound) label but was not found in the
  retrieved semaglutide labels.
- **Gastroparesis and impaired gastric emptying.** The labels describe delayed gastric emptying
  as a mechanism, not as an adverse reaction.
- **Excess weight loss and muscle atrophy with semaglutide.**

The 2 to 3 page memo with recommendations (evaluate further / monitor / close) is
[`reports/signal_assessment_memo.md`](reports/signal_assessment_memo.md)
([PDF](reports/signal_assessment_memo.pdf)).

## Phase 1 limitations

- **No denominator.** FAERS has no exposure data, so these are reporting ratios, not incidence
  or risk.
- **Stimulated reporting.** Media attention, litigation and batch submissions inflate some
  events (see the trend figure).
- **Confounding by indication.** Diabetes and obesity carry their own risks (for example
  gallstones with rapid weight loss). The active-comparator analysis only partly addresses this.
- **Under-reporting and unverified reports.** Most events are never reported, and reports are
  not medically confirmed.
- **Residual duplicates.** The same patient may appear under different caseids, for example
  from the manufacturer and the physician.
- **Masking.** The comparator includes all drugs, so heavily reported drugs can hide signals.
- **Coding.** MedDRA PT-level analysis splits related concepts. ESI groups were built to
  address this, but SMQs were not available.

## Reproduce

Phase 2 and 3: `python run_phase2.py` (needs Phase 1's database; it also runs the Phase 3
triangulation and memo export; CPU training about 2 hours,
extraction about 5 hours on CPU, so a GPU is recommended).

Requires Python 3.10+ and about 12 GB of free disk space (6.3 GB of raw files and a 3.8 GB database).

```bash
python -m venv .venv
.venv\Scripts\pip install -r requirements.txt     # Windows (use .venv/bin on macOS/Linux)
.venv\Scripts\python run_all.py                    # download, load, clean, analyse, report, test
```

On Windows you can also double-click `run_all.bat`. `python run_all.py --skip-download` reuses
files already in `data/`. A full run takes about 6 minutes after download.

## Outputs

| File | Content |
|---|---|
| `outputs/signals_all.csv` | Every drug-PT pair: a/b/c/d, PRR, ROR, chi-square, IC with CIs, method flags |
| `outputs/signals_esi.csv` | Events of special interest, group and PT level |
| `outputs/sensitivity_summary.csv`, `sensitivity_detail.csv`, `sensitivity_esi.csv` | Sensitivity analyses |
| `outputs/cleaning_log.csv`, `load_log.csv` | Row counts at every step |
| `outputs/drug_map_glp1.csv` | Raw drug name to ingredient mapping (spot-check) |
| `outputs/figures/*.png` | Top 20 per drug, volcano, ESI forest plot, quarterly trend, sensitivity |
| `outputs/dashboard.html` | Self-contained interactive Plotly dashboard |
| `outputs/tableau/*.csv` | Tidy extracts for Tableau Public |
| `outputs/lit_pairs.csv` | Literature GLP-1 drug-AE pairs mapped to MedDRA PTs, with method and confidence |
| `outputs/nlp/model_comparison.csv`, `metrics_*.json` | NLP test metrics, baseline vs model |
| `outputs/nlp/normalization_spotcheck.csv` | 50 spot-checked AE-to-PT mappings |
| `outputs/nlp/icsr_flags.csv` | ICSR screening flag per abstract |
| `outputs/triangulation.csv` | Every drug-PT pair: FAERS signal, literature abstracts, US label match and snippet |
| `outputs/phase3/esi_triangulation.csv` | Events of special interest across all three sources |
| `reports/signal_assessment_memo.md` / `.pdf` | Signal assessment memo |

## Repository layout

```
scripts/01_download.py   download + extract FAERS quarters
scripts/02_load.py       load raw files into DuckDB
scripts/03_clean.py      dedup, deletions, drug normalisation, roles, PT flags
scripts/04_signals.py    PRR/ROR/IC, ESIs, sensitivity analyses, trends
scripts/05_report.py     figures, dashboard, Tableau extracts
scripts/nlp/10-16_*.py   ADE corpus prep, baselines, training, PubMed fetch, extraction,
                         normalisation, summaries
notebooks/train_colab.ipynb   GPU training path
scripts/17_triangulate.py     FAERS x literature x US label triangulation
scripts/18_memo_pdf.py        memo export to PDF
reports/                      signal assessment memo
tests/                   unit tests (signal math, dedup, case-level counting)
docs/                    decisions log, explainer, FAERS data dictionary
run_all.py / .bat        one-command rebuild
```

## References

- Evans SJW, Waller PC, Davis S. Use of proportional reporting ratios (PRRs) for signal
  generation from spontaneous adverse drug reaction reports. *Pharmacoepidemiol Drug Saf*. 2001.
- Noren GN, Hopstadius J, Bate A. Shrinkage observed-to-expected ratios for robust and
  transparent large-scale pattern discovery. *Stat Methods Med Res*. 2013.
- FDA. FAERS Quarterly Data Extract: ASC_NTS data dictionary.
