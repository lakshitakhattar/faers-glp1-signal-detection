# Plain-language explainer: FAERS GLP-1 signal detection

This walks through the project step by step. Each section says what the step does, why it
exists, what would go wrong without it, and the key numbers from the final run.

---

## 0. The question

GLP-1 receptor agonists (semaglutide, tirzepatide, liraglutide, dulaglutide, exenatide,
lixisenatide) are used for type 2 diabetes and obesity. Tirzepatide also acts on a second
receptor (GIP), so it is a "dual agonist", but we keep it in the group.

**Question:** in FDA's adverse event reports, which side effects are reported *more often than
expected* for these drugs? That "more often than expected" is called **disproportionate
reporting**, and a drug-event pair that shows it is called a **signal**.

A signal is a hypothesis to check, not proof that the drug causes the event.

---

## 1. What FAERS is

FAERS (FDA Adverse Event Reporting System) collects reports from drug companies, doctors,
pharmacists, patients and lawyers. FDA publishes them every quarter as text files with columns
separated by `$`.

One report is spread across several files, linked by `primaryid`:

| File | One row per | Key columns |
|---|---|---|
| DEMO | report version | caseid, caseversion, fda_dt, age, sex, occp_cod (who reported), reporter_country |
| DRUG | drug on the report | drugname, prod_ai (active ingredient), role_cod |
| REAC | reaction on the report | pt (MedDRA Preferred Term) |
| OUTC | outcome | outc_cod (death, hospitalisation, ...) |
| RPSR | report source | rpsr_cod |
| THER | therapy dates | start_dt, end_dt |
| INDI | indication | indi_pt |

**caseid vs primaryid.** A *case* is one patient story. Each time the case is updated, FDA
issues a new *version* with a new `primaryid`, but the same `caseid`.
`primaryid = caseid + version number`.

---

## 2. Download (`scripts/01_download.py`)

Downloads 15 quarterly zip files (2023 Q1 to 2026 Q3, about 60 MB each) and unpacks them.
File names are made consistent because FDA's folder names change between quarters
(`ASCII` vs `ascii`).

---

## 3. Load (`scripts/02_load.py`)

Reads every file into a DuckDB database. DuckDB is a database in a single file, with no
server to install, and it reads `$`-separated files directly.

- Everything is read as text first, so nothing is silently changed (for example, an ID with
  a leading zero).
- Quoting is turned off, because FAERS free text sometimes contains a stray `"` that would
  otherwise break a row.
- We count lines in each raw file and compare with rows loaded. Result: 105 files, 0 rejected rows. 6,151,833 DEMO rows, 27,924,656 DRUG rows and 21,384,204 REAC rows were loaded.

---

## 4. Clean (`scripts/03_clean.py`)

### 4.1 Deduplicate case versions
**What:** keep one version per `caseid`: the one with the latest FDA date (`fda_dt`). If two
versions have the same date, keep the higher `primaryid`.

**Why:** a case updated three times appears three times. Counting all versions would count
one patient three times and inflate every number.

**Numbers:** 6,151,833 report versions became 5,297,424 unique cases, removing 854,409 older versions (about 14%).

### 4.2 Remove FDA-deleted cases
FDA publishes lists of cases it has withdrawn (for example duplicates or invalid reports).
We remove them. **Numbers:** the deletion files list 74,576 caseids. 27,571 of them were in our data and were removed, leaving **5,269,853 cases**. That is the final analysis population.

### 4.3 Normalise drug names
Drug names in FAERS are free text: "OZEMPIC", "Ozempic 0.25mg pen", "SEMAGLUTIDA",
"MOUNJARO KWIKPEN". We map each one to an **ingredient** (semaglutide, tirzepatide, and so on)
by matching ingredient spellings and brand names.

- Brand map: Ozempic/Wegovy/Rybelsus = semaglutide; Mounjaro/Zepbound = tirzepatide;
  Victoza/Saxenda/Xultophy = liraglutide; Trulicity = dulaglutide; Byetta/Bydureon = exenatide;
  Adlyxin/Soliqua = lixisenatide.
- Xultophy and Soliqua are insulin + GLP-1 combinations. They are flagged as combos.
- Compounded products (for example semaglutide mixed with vitamin B12) are mapped to the parent
  drug and flagged.

**Without it:** we would miss most reports. Many rows have no ingredient field and only a brand.

**Numbers:**
- 520 different raw name strings mapped to a GLP-1 RA. 366 of them were matched only through a
  brand name.
- 711,139 suspect GLP-1 drug rows became **273,278 cases**. About 2.6 rows per case, because one
  report often lists the same pen several times.
- By ingredient: tirzepatide 169,472, semaglutide 75,478, dulaglutide 21,821, liraglutide 6,324,
  exenatide 2,775, lixisenatide 1,546.
- 392 cases involve compounded or salt forms.
- 2,007 cases involve insulin combinations. 1,535 of the 1,546 lixisenatide cases are Soliqua.

### 4.4 Keep suspect drugs only
`role_cod` says what role the drug played: PS = primary suspect, SS = secondary suspect,
C = concomitant (just also being taken), I = interacting, DN = drug not administered.
We only count a drug if it is PS or SS.

**Without it:** a patient taking Ozempic in the background who had a reaction to another drug
would be counted as an Ozempic report.

### 4.5 Clean reaction terms
Reactions are already coded in **MedDRA Preferred Terms (PTs)**, a standard medical dictionary
(for example "Pancreatitis acute"). We fix case and spacing, and remove the same PT listed twice
in one case.

We also flag **non-clinical PTs**: medication errors, device problems, "off label use",
"drug ineffective". They are real reports, but not side effects, so they are left out of the
signal ranking. 385 PTs were flagged as noise.

They matter: for tirzepatide, the single most common PT is "Incorrect dose administered"
(31,421 cases), ahead of nausea (18,716).

Two kinds of PTs are flagged but kept:
- **Intended effects** such as "Weight decreased". That is what the drug is for.
- **Indication-related terms** such as "Blood glucose increased". These usually describe the
  disease being treated.

### 4.6 Patient fields
Age is converted to years (it can be given in decades, months, weeks, days, even hours).
Ages over 120 are treated as errors. Weight is converted to kg.

---

## 5. Disproportionality (`scripts/04_signals.py`)

For each drug and each reaction we fill a 2x2 table, **counting cases, not rows**:

|  | Has the reaction | Does not |
|---|---|---|
| **Has the drug** | a | b |
| **Does not have the drug** | c | d |

- **PRR** (proportional reporting ratio) = `[a/(a+b)] / [c/(c+d)]`. Of the drug's reports, what
  share mention the reaction, compared with all other reports?
- **ROR** (reporting odds ratio) = `(a*d)/(b*c)`, with a 95% confidence interval
  `exp(ln ROR +/- 1.96*sqrt(1/a+1/b+1/c+1/d))`. "ROR025" is the lower end of that interval.
- **Chi-square (Yates)** tests whether the table could be due to chance.
- **IC** (information component, from the Bayesian method used by WHO's Uppsala Monitoring
  Centre) = `log2(observed / expected)`, shrunk toward zero when counts are small.
  "IC025" is its lower bound.

**Signal rules:**
1. **Evans:** PRR >= 2, chi-square >= 4, and at least 3 cases.
2. **ROR:** ROR025 > 1 and at least 3 cases.
3. **IC:** IC025 > 0.

**Final signal = flagged by at least 2 of the 3.** Using more than one method reduces false
alarms from any single method.

**Why case level:** one report can list Ozempic on two rows (for example, two pen strengths).
Counting rows would count that patient twice.

**Numbers** (non-noise PTs, 2 of 3 methods):

| Drug | Signals |
|---|---:|
| Semaglutide | 662 |
| Liraglutide | 326 |
| Tirzepatide | 237 |
| Dulaglutide | 190 |
| Exenatide | 88 |
| Lixisenatide | 19 |
| GLP-1 RA class | 466 |

Most are expected gastrointestinal effects (nausea, vomiting, diarrhoea) and injection-site
reactions.

---

## 6. Events of special interest (ESIs)

These are side effects regulators and clinicians already watch for GLP-1 drugs: pancreatitis,
gastroparesis, bowel obstruction, gallstones, NAION (a type of sudden vision loss), suicidal
thoughts, thyroid cancer, aspiration during anaesthesia, low blood sugar, kidney injury and
hair loss.

Each ESI is a small group of related PTs (for example "Pancreatitis", "Pancreatitis acute" and
"Pancreatitis necrotising"). A case counts if it has any of them. See
`outputs/figures/03_forest_esi.png`.

**Class-level results:**
- **Strongest:** gastroparesis (ROR 60.5, 6,108 cases) and NAION (ROR 54.7, 1,327 cases).
- **Also signals:** thyroid cancer/neoplasm, gallstones, pancreatitis, hypoglycaemia, bowel
  obstruction and alopecia (ROR 1.9 to 5.4).
- **Not signals at class level:** suicidal ideation, acute kidney injury and pulmonary
  aspiration (ROR below 1).

**By drug:**
- **Semaglutide** stands out for NAION (ROR 121) and gastroparesis (ROR 91).
- **Tirzepatide** shows much lower RORs for the same events (3.5 and 8.8).

A ROR below 1 does not mean "protective". It only means the event is reported less often for
these drugs than for all other drugs.

---

## 7. Sensitivity analyses

These ask: "does the signal hold up if we change who is in the data?"

1. **Health professionals only.** Reports from doctors and pharmacists are usually more reliable.
2. **No lawyer reports.** There is active litigation about GLP-1 drugs and stomach paralysis,
   which can create bursts of reports.
3. **US only.**
4. **Time trend.** A sudden jump after media coverage suggests stimulated reporting.
5. **Active comparator.** Compare GLP-1 drugs against other diabetes drugs (SGLT2 and DPP-4
   inhibitors) instead of all drugs. Patients with diabetes or obesity have different baseline
   risks (**confounding by indication**), so this comparison is fairer.

**What happened:**
- **Excluding lawyer reports** kept about 99% of signals. Only 1,932 GLP-1 cases were coded as
  lawyer reports, so litigation reports probably arrive under other reporter codes.
- **US only** kept 68% to 94% of signals, depending on the drug.
- **Health professionals only** kept 35% to 72%. Many consumer-reported, non-specific terms
  dropped out.
- **Active comparator:** hypoglycaemia stopped being a signal for most drugs, which makes sense
  because the comparators are diabetes drugs too. Pancreatitis was lost at class level, because
  DPP-4 inhibitors also have pancreatitis reports.
- **Survived all four:** gastroparesis, NAION, gallstones, bowel obstruction and thyroid
  neoplasm, at class level.

**Data gotcha:** in this period the reporter code for "health professional" is `HP`. The
dictionary's `OT` code does not appear at all. Always check the codes in the actual data.

---

## 8. Outputs

- `outputs/signals_all.csv`: every drug-PT pair with all statistics.
- `outputs/signals_esi.csv`: events of special interest (group and PT level).
- `outputs/sensitivity_summary.csv`, `sensitivity_detail.csv`, `sensitivity_esi.csv`.
- `outputs/cleaning_log.csv`: rows before and after each cleaning step.
- `outputs/figures/`: five PNG figures.
- `outputs/dashboard.html`: an interactive dashboard (open in any browser).
- `outputs/tableau/`: tidy CSVs for a Tableau Public dashboard.

---

## 9. Limitations (say these in interviews)

- **No denominator.** FAERS does not know how many people take each drug, so it cannot give
  incidence or risk.
- **Under-reporting.** Most adverse events are never reported.
- **Stimulated reporting.** Media attention and lawsuits increase reports for some events.
- **Confounding by indication.** People on GLP-1 drugs have diabetes or obesity, which carry
  their own risks (for example gallstones with rapid weight loss).
- **Unverified reports.** Reports are not medically confirmed.
- **Residual duplicates.** The same patient can be reported by both the company and a doctor
  under different caseids.
- **Signals are hypotheses, not proof of causation.**

---

# Phase 2: Literature NLP (automated literature surveillance)

Drug companies must screen the medical literature for adverse events about their products
every week. That is a legal requirement in pharmacovigilance. Phase 2 automates part of that
screening with a language model.

## 10. Training data: ADE Corpus v2 (`scripts/nlp/10_prepare_ade.py`)

The ADE Corpus v2 contains sentences from PubMed case reports, labelled by experts:
- whether the sentence describes an adverse drug event (ADE) or not, and
- where the **drug** and the **adverse effect** are mentioned in the sentence.

**Split by document, not by sentence.** One abstract contributes several similar sentences.
If some go to training and others to testing, the model has "seen" the test abstract and the
score looks better than it really is. This is called **leakage**. We split by PubMed ID
(PMID), so every sentence of an abstract lands in the same split.

**Numbers:**
- **Corpus size:** 4,272 ADE sentences and 16,688 non-ADE sentences from 2,972 PubMed abstracts.
- **Split:** train 14,577 sentences (2,080 abstracts), dev 3,103 (446), test 3,280 (446). About
  20% of sentences are ADE in each split.
- **Leakage check:** with a naive sentence-level split, **99.8%** of test sentences would come
  from abstracts that also appear in training. With the PMID split it is 0%.

## 11. Baselines (`scripts/nlp/11_baselines.py`)

A model is only impressive if it beats something simple:
- **Classification baseline:** TF-IDF (word counts weighted by rarity) + logistic regression.
- **Extraction baseline:** a dictionary of every drug and effect string seen in training,
  looked up in the test sentences.

## 12. Fine-tuned model (`scripts/nlp/12_train.py`)

We start from **PubMedBERT** (BiomedBERT), a BERT model pre-trained on PubMed abstracts, so it
already knows biomedical language. We fine-tune it twice:
- **(a) Sentence classifier:** "Does this sentence describe an ADE?" The data is unbalanced
  (about 20% ADE), so **class weights** make mistakes on the rare class cost more.
- **(b) Named entity recognition (NER):** each word piece gets a tag. B-DRUG = beginning of a
  drug name, I-DRUG = inside a drug name, and the same for AE; O = neither. These **BIO tags**
  are turned back into text spans.

Training ran on a laptop CPU (no GPU). `notebooks/train_colab.ipynb` does the same on a free
Colab GPU.

**Metrics:**
- **Precision:** of what the model flagged, how much was right?
- **Recall:** of what was really there, how much did the model find?
- **F1:** the balance of the two.

Accuracy is not used because 80% of sentences are negative: a model that always says "no ADE"
would be 80% accurate and useless. For NER we use **exact span match**: "acute pancreatitis"
vs "pancreatitis" counts as a miss. This is strict.

**Test-set results** (held-out abstracts, scored once at the end):

| Task | Baseline F1 | Fine-tuned PubMedBERT F1 |
|---|---:|---:|
| ADE sentence classification | 0.68 (TF-IDF + LR) | **0.87** (precision 0.86, recall 0.89) |
| NER: drug | 0.77 (dictionary) | **0.95** |
| NER: adverse event | 0.46 (dictionary) | **0.82** |
| NER: all entities (micro) | 0.60 (dictionary) | **0.88** |

**Training cost on CPU:** NER took 29 minutes (4 epochs) and the classifier 72 minutes
(2 epochs).

**Why AE is harder than drug:** adverse event phrases vary in length and wording ("severe
acute necrotising pancreatitis" vs "pancreatitis"), and exact-match scoring punishes any
boundary difference. `outputs/nlp/errors_ner.csv` lists every mistake on the test set for
error analysis.

## 13. PubMed corpus (`scripts/nlp/13_fetch_pubmed.py`)

We search PubMed through NCBI's E-utilities API for any GLP-1 drug or brand name AND adverse
event or case report terms, from 2015 to today. We request at most 3 calls per second, the
limit without an API key.

**Numbers:** 4,072 hits and 4,058 abstracts with text, published 2015 to 2026. 617 of them are
tagged by PubMed as Case Reports. A few have a 2027 date because they are published online
ahead of their print issue.

## 14. Extraction (`scripts/nlp/14_extract_pairs.py`)

For each abstract:
1. Split it into sentences.
2. Classify each sentence.
3. Run NER on the ADE sentences.
4. Pair every drug with every adverse effect in the same sentence.
5. Keep the pairs where the drug is a GLP-1 RA.

**Numbers:**
- 4,058 abstracts were split into 50,206 sentences.
- The classifier marked 2,583 of them as describing an ADE.
- NER then found 4,615 GLP-1 drug + AE pairs in 1,018 abstracts.
- Running on CPU took about 5 hours. On a GPU it would be minutes.

**Junk and generic spans.** The model sometimes extracts fragments ("-cell", "SI") or generic
phrases ("adverse events", "side effects"). These are labelled `junk_span` or `generic` and
not mapped to a PT.

## 15. Normalisation to MedDRA without a licence (`scripts/nlp/15_normalize_ae.py`)

MedDRA needs a paid licence. FAERS reactions are already MedDRA Preferred Terms, so we use the
PTs that appear in FAERS as our dictionary. Matching is tried in this order:
1. **Exact match** after converting US to UK spelling (MedDRA uses "hypoglycaemia", not
   "hypoglycemia").
2. **Fuzzy match** (rapidfuzz) for small typos or word-order changes.
3. **Embedding similarity** (BioLORD-2023), which understands that "inflammation of the
   pancreas" is close to "Pancreatitis".

Each mapping keeps its method and a confidence score. 50 mappings were reviewed by hand.

**Numbers** (1,837 distinct AE strings):

| Method | Strings |
|---|---:|
| Embedding | 1,182 |
| Exact | 354 |
| Fuzzy | 102 |
| Abbreviation | 11 |
| Unmapped | 106 |
| Generic | 41 |
| Junk | 41 |

**Spot-check of 50 mappings: 42 correct (84%).**
- Exact, abbreviation and fuzzy matches: 25 of 25 correct.
- Embedding matches with similarity >= 0.80: 14 of 16 correct.
- Embedding matches below 0.80: only 3 of 9 correct.

So pairs below 0.80 are kept but marked low-confidence and left out of the summaries.

Typical errors:
- "dry heaves" was mapped to Regurgitation (should be Retching).
- "disc swelling" was mapped to a spinal disc problem. In NAION papers it means the optic disc.

**Result:** 3,050 (abstract, drug, PT) pairs from 930 abstracts. 2,524 are high-confidence,
giving 1,153 distinct drug-PT pairs. The most frequent is semaglutide + Optic ischaemic
neuropathy (NAION), in 51 abstracts. That is also the strongest semaglutide signal in FAERS.

## 16. ICSR screening flag (`scripts/nlp/16_summarize.py`)

A published case counts as a reportable **Individual Case Safety Report (ICSR)** when it has
four things: an identifiable patient, an identifiable reporter (the article's authors), a
suspect drug and an adverse event. The flag checks for all four.

**Numbers:** 320 of 4,058 abstracts were flagged as ICSR candidates. Compared with PubMed's
"Case Reports" tag, 89% of the flagged abstracts are case reports (precision). But only 46%
of the case reports were flagged (recall). Many case reports describe a GLP-1 drug without the
model extracting a clean drug-AE pair, or are about other drugs. A human would still screen
the rest; the flag only helps prioritise.

---

# Phase 3: Putting the two sources together

## 17. Triangulation (`scripts/17_triangulate.py`)

**What it does.** For every (drug, MedDRA PT) pair it asks three questions:
1. Is it a FAERS signal?
2. How many PubMed abstracts mention it?
3. Is it already in the US label?

**Why.** A signal seen in two independent sources is more convincing. Spontaneous reports and
published papers have different biases. A signal that is already in the label is "known", so
it needs routine monitoring, not a new evaluation.

**How the label check works.**
- The openFDA API returns the current label text for each brand (Ozempic, Mounjaro, and so on).
- We search the safety sections for the PT, converting UK spelling to US spelling first
  ("oedema" becomes "edema").
- We skip mentions that are precautions about a pre-existing condition. "Not recommended in
  patients with severe gastroparesis" does not mean gastroparesis is a labeled side effect.
- The matched sentence snippet is saved, so a human can check it.

**What would go wrong without the precaution rule.** At first every drug showed gastroparesis
as "labeled", because the labels say the drug "delays gastric emptying" (mechanism) and is "not
recommended in patients with severe gastroparesis" (precaution). Neither is an adverse
reaction statement.

**Numbers** (individual drugs):

| Class | Pairs |
|---|---:|
| Both sources | 281 |
| FAERS only | 1,241 |
| Literature only (in FAERS but not disproportionate) | 532 |
| Literature only (no FAERS case) | 176 |

- 115 of the 281 both-source pairs are in the label.
- 29 unlabeled pairs are robust in every sensitivity analysis and appear in at least
  2 abstracts.

## 18. The memo (`reports/signal_assessment_memo.md`)

A drug-safety memo has a fixed shape: background, data, methods, results, limitations, then
a recommendation for each signal:
- **Evaluate further:** open a formal review.
- **Monitor:** keep watching.
- **Close:** no action beyond routine monitoring.

Ours recommends evaluating NAION, gastroparesis and excessive weight or muscle loss. It
recommends monitoring ischaemic colitis, ketoacidosis and suicidality, and closing
hypoglycaemia, acute kidney injury and aspiration as FAERS signals.

These are hypotheses for review, not proof that the drug causes the event.
