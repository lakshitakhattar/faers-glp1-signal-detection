# Decisions log

Every judgment call in the pipeline, with the reason. Counts come from `outputs/cleaning_log.csv`
and the other output files of the final run (see the "Final run numbers" section at the bottom).

## Environment
- **Python 3.13** was already the default (`python --version`), so no extra install was needed.
  A virtual environment lives in `.venv`, and exact versions are pinned in `requirements.txt`.
- **DuckDB** is the database (single file `faers.duckdb`, rebuilt from raw files on every run).

## Data acquisition
- Quarters 2023 Q1 to 2026 Q3 (15 quarters). Download URL pattern confirmed:
  `https://fis.fda.gov/content/Exports/faers_ascii_YYYYqN.zip`.
- File names are normalised to `TABLEYYQN.txt` (upper-case table and quarter, lower-case
  extension) because casing inside FDA zips varies between quarters.

## Loading
- All columns are read as text (`all_varchar`) and the `$` delimiter is used with **quoting
  turned off** (`quote=''`). FAERS files are not quoted, and stray `"` characters in free-text
  drug names could otherwise swallow delimiters. Parsed row counts were checked against
  the raw line count of every file (`outputs/load_log.csv`).
- Files are combined with `union_by_name`, so small header differences between quarters do not
  shift columns. The header uses `i_f_code`, not `I_F_COD` as in the dictionary; we trust the file.

## Cleaning
1. **Deduplication.** FAERS keeps every version of a case. We keep one row per `caseid`: the
   latest `fda_dt`, tie-broken by the highest numeric `primaryid`. This is done across all
   15 quarters together, so a case first reported in 2023 and updated in 2026 counts once,
   using its 2026 content. DRUG and REAC rows are then kept only for the surviving `primaryid`.
2. **FDA-deleted cases** (from every `DELETE*.txt` file) are removed by `caseid`.
3. **Drug normalisation.**
   - GLP-1 RAs are found by regular expression over `prod_ai` and `drugname` together: the
     ingredient stem (for example `SEMAGLUT`, which also catches the Spanish/Portuguese
     `SEMAGLUTIDA`) or the brand name (Ozempic, Wegovy, Rybelsus, Mounjaro, Zepbound,
     Victoza, Saxenda, Xultophy, Trulicity, Byetta, Bydureon, Adlyxin/Lyxumia, Soliqua/Suliqua).
   - Searching both fields matters: many rows have an empty `prod_ai` and free-text
     `drugname` such as "MOUNJARO 5 MG/0.5ML PEN INJCTR".
   - `method` in `drug_map` records how each mapping was made: `prod_ai_ingredient`,
     `drugname_ingredient` or `brand_map`.
   - **Fixed-dose insulin combinations** (Xultophy = insulin degludec + liraglutide,
     Soliqua = insulin glargine + lixisenatide) are mapped to the GLP-1 ingredient and flagged
     `is_combo`. They contain the GLP-1 RA, so they are kept. Nearly all lixisenatide cases
     are Soliqua, which matters when reading lixisenatide results.
   - **Compounded and salt forms** (for example "SEMAGLUTIDE SODIUM", "CYANOCOBALAMIN\SEMAGLUTIDE",
     "TIRZEPATIDE (COMPOUNDED)") are mapped to the parent ingredient and flagged
     `is_compounded_or_salt`. Counts are in `outputs/drug_case_counts.csv`.
   - Non-GLP-1 drugs get a simple ingredient (`prod_ai`, or `drugname` with dose/form text
     stripped). RxNorm was not used: the comparator is "all other reports", so exact
     normalisation of other drugs does not change the signal math.
   - Free-text lists such as "LISINOPRIL 5MG, OZEMPIC, RABEPRAZOLE" are mapped to the GLP-1 RA
     they mention. This is rare (single-digit rows) and judged correct.
   - Spot-check file: `outputs/drug_map_glp1.csv` (every distinct raw name mapped to a GLP-1 RA).
4. **Suspect drugs only.** `role_cod` PS (primary suspect) or SS (secondary suspect). C
   (concomitant), I (interacting) and DN (drug not administered) are excluded. A case where a
   GLP-1 RA is only concomitant is counted in the "without drug" group, which is standard
   practice for disproportionality analysis.
5. **Reactions.** PT text is trimmed, whitespace collapsed, and case-folded (the most common
   spelling becomes the display form). Duplicate PTs within one case are collapsed.
   - **Noise list.** Non-clinical PTs (medication errors, product and device issues, off-label
     use, "drug ineffective", exposure during pregnancy, "condition aggravated", "illness",
     "weight loss poor", and similar) were finalised by reviewing the actual PT list in the
     data. They are flagged `is_noise`, still computed, and listed in `outputs/noise_pts.csv`,
     but excluded from signal ranking (`signal_ranked`).
   - "Device related infection" is kept as clinical even though it starts with "Device".
   - **Flagged but kept:** intended effects (Weight decreased, Decreased appetite) and
     indication-related terms (Blood glucose increased, Glycosylated haemoglobin increased,
     Weight increased, Hyperglycaemia, and others). These are greyed out in the top-20 figure.
6. **Patient fields.** Age converted to years from DEC/YR/MON/WK/DY/HR; ages above 120 set to
   null. Weight converted to kg from KG/LBS/GMS; weights above 400 kg set to null. Dates are
   kept as text with a parsed year, because FAERS dates can be YYYYMMDD, YYYYMM or YYYY.
7. **Cases without any reaction** are dropped from the analysis population (they cannot
   contribute to any 2x2 table).

## Disproportionality
- **Case-level counts only.** a, b, c, d count distinct cases, never DRUG or REAC rows.
- **Background** = all deduplicated cases in 2023 Q1 to 2026 Q3 (all drugs, including GLP-1 RAs
  other than the one being tested). The class-level analysis treats any GLP-1 RA as the drug.
- **Zero cells:** Haldane correction (+0.5 to every cell) only for PRR/ROR when a cell is zero,
  so ratios and confidence intervals stay finite. This mainly affects rare PTs.
- **IC:** BCPNN Information Component with the Noren et al. (2013) closed-form approximation:
  `IC = log2((a+0.5)/(E+0.5))`, `IC025 = IC - 3.3(a+0.5)^-0.5 - 2(a+0.5)^-1.5`.
- **Final signal = at least 2 of 3 rules**: Evans (PRR >= 2, chi-square >= 4, a >= 3),
  ROR025 > 1 with a >= 3, IC025 > 0. Requiring agreement reduces single-method false positives.
- p-values for the volcano plot come from the Yates chi-square (1 df). No multiplicity
  correction is applied, because the thresholds above are the screening rule.

## Events of special interest
- Exact PT names were confirmed by searching the PT list in the data. Each ESI is analysed
  as a **group** (case has any PT in the group) and per PT.
- "Gastroparesis" as a PT does not occur for these drugs in this period; the group uses
  "Impaired gastric emptying" and "Diabetic gastroparesis", which do.
- NAION is coded as "Optic ischaemic neuropathy" in this data.
- PTs listed in a group but absent from the data are printed by `04_signals.py` and ignored.

## Sensitivity analyses
- **HCP only:** `occp_cod` in MD, PH, HP, OT (see "Reporter codes found in the data" below).
- **Exclude lawyer reports:** `occp_cod` = LW removed (gastroparesis litigation).
- **US only:** `reporter_country` = US.
- **Active comparator:** for each GLP-1 RA, the population is that drug's cases plus cases with
  an SGLT2 inhibitor or DPP-4 inhibitor as suspect and no GLP-1 RA as suspect. This compares
  against other diabetes drugs to reduce confounding by indication.
- **Time trend:** cases are binned by **initial FDA receipt date** (`init_fda_dt`), not by the
  file quarter of the latest version, so a case updated later is not moved forward in time.
- A main-analysis signal "survives" a sensitivity analysis if it is still a signal
  (2 of 3 rules) in that restricted population. Smaller populations lose power, so a lost
  signal is not proof of a false signal.

## Reporter codes found in the data
`occp_cod` values in 2023 Q1 to 2026 Q3 are CN, MD, HP, PH, LW and blank. `OT` (in the
dictionary) does not occur, while `HP` (health professional) covers about 1.05 million cases.
The HCP-only analysis therefore uses MD, PH, HP and OT.

## Final run numbers (2023 Q1 to 2026 Q3)
- Loaded: 105 files, 0 rejected rows. DEMO 6,151,833 rows; DRUG 27,924,656; REAC 21,384,204.
- Dedup: 6,151,833 to 5,297,424 (854,409 older versions removed).
- FDA-deleted: 27,571 removed (74,576 caseids in the deletion files). Final population:
  **5,269,853 cases**.
- Ages nulled as implausible: 76.
- Suspect drug rows: 20,596,620 to 12,656,878.
- GLP-1 RA suspect rows: 711,139, collapsed to **273,278 cases**.
- By ingredient: tirzepatide 169,472, semaglutide 75,478, dulaglutide 21,821, liraglutide 6,324,
  exenatide 2,775, lixisenatide 1,546.
- Compounded/salt: 392 cases. Insulin fixed combinations: 2,007 cases.
- REAC: 16,375,525 rows to 16,184,512 distinct case-PT pairs. 385 PTs flagged as noise.
- Signals (non-noise, 2 of 3): semaglutide 662, liraglutide 326, tirzepatide 237,
  dulaglutide 190, exenatide 88, lixisenatide 19, class 466.

## Phase 2 (literature NLP)
- **Corpus source:** the original ADE Corpus v2 files (GitHub mirror of Gurulingappa et al.
  2012) instead of the Hugging Face version, because only the original keeps PubMed IDs, which
  the document-level split needs. 7 negative sentences that also appear as positives were
  dropped.
- **Entity spans:** the corpus gives document-level offsets. Spans were located by string
  search within the sentence (all occurrences tagged). If a drug span sits inside an AE span,
  DRUG wins for those tokens.
- **NER training data:** ADE-positive sentences only, because the corpus annotates entities
  only there. At inference, NER runs only on sentences the classifier calls ADE.
- **Model weights:** PubMedBERT is published only as a pickle `.bin`, which current PyTorch
  refuses to load by default. We load the safetensors conversion from Hugging Face's
  SFconvertbot (`refs/pr/5`), which cannot execute code.
- **Hyperparameters:**
  - Classifier: lr 3e-5, batch 16, 2 epochs.
  - NER: lr 5e-5, batch 16, 4 epochs.
  - Both: linear warmup 10%, max length 128, class weights for the classifier.
  - The best epoch on dev was kept, and test was scored once. Chosen for CPU time, not tuned.
- **Sentence splitting:** a rule-based regex splitter with abbreviation protection (no extra
  NLP dependency).
- **PubMed query:** GLP-1 ingredient/brand in title/abstract AND adverse-effect subheading,
  ADR MeSH, case report type or AE terms; 2015 onward; English; has abstract. The exact query
  is saved in `outputs/nlp/pubmed_query.txt`. No email is sent to NCBI; the `tool` parameter
  identifies the client.
- **Pairing rule:** every DRUG x AE in the same ADE sentence. Drug spans mentioning "GLP-1",
  "glucagon-like peptide" or "incretin" map to the class.
- **Normalisation:**
  - Generic phrases ("adverse events", "side effects") and fragments are not mapped.
  - "Weight loss" maps to Weight decreased.
  - Embedding mappings below cosine 0.80 are flagged low-confidence, based on the spot-check
    (3 of 9 correct below 0.80, 14 of 16 above).
- **Copyright:** full evidence sentences from abstracts are written only to `data/` (not
  committed). The public `outputs/lit_pairs.csv` keeps PMID, title, spans and mappings.

## Phase 3 (triangulation)
- **Join key:** (ingredient, MedDRA PT). FAERS side: non-noise PTs flagged by at least 2 of
  3 methods. Literature side: high-confidence pairs only (embedding cosine >= 0.80 or
  exact/fuzzy/abbreviation).
- **Class-level literature:** includes every GLP-1 RA mention plus class mentions.
- **"Already labeled" source:** openFDA drug label API (current SPL text), because it is free,
  scriptable and versioned (`effective_time` saved in `outputs/phase3/label_sources.csv`).
  - Rybelsus, Bydureon BCise and Adlyxin were not returned; ingredients still have other brand
    labels.
  - Sections searched: boxed warning, warnings and precautions, adverse reactions (which
    include postmarketing).
  - The pregnancy and pharmacology sections are not searched, so "diabetic ketoacidosis" in the
    pregnancy text does not count.
- **Precaution exclusion:** a match is skipped if, within 130 characters before it, the text
  says "not recommended", "patients with", "history of", "pre-existing" or "avoid use in".
  "Delayed gastric emptying" is not treated as a synonym of the PT Impaired gastric emptying
  because labels use "delays gastric emptying" for mechanism.
- **The label check is automated and conservative.** It is reported with snippets, and the
  memo asks for manual confirmation of every "not labeled" priority signal.
- **Memo candidate rule:**
  - Both sources, not labeled, not an intended effect or indication term.
  - Signal in all four sensitivity analyses.
  - At least 2 abstracts.
  - This gave 29 pairs, grouped clinically in the memo.
- **Ketoacidosis context:** the claim about co-medication is backed by a keyword count over the
  26 tirzepatide abstracts with any ketoacidosis term (9 mention SGLT2 inhibitors; 10 mention
  fasting, low intake or surgery). It was not a full manual review.
- **PDF export:** Markdown to HTML (python-markdown) to headless Chrome/Edge print. No LaTeX or
  pandoc dependency.

## Things noticed in the data
- For tirzepatide, "Incorrect dose administered" (31,421 cases) is the most frequent PT.
  It is excluded from ranking as a medication error, but it is worth a separate look (vial
  dosing, compounded products).
- Liraglutide shows a cluster of high-ROR respiratory PTs ("Pulmonary vasculitis", "Total lung
  capacity abnormal", "Spirometry abnormal"). This pattern suggests a small set of related
  reports (one study or one reporter) rather than an independent signal, and would need case
  review.
- Semaglutide nausea reports spike in 2025 Q3 and 2026 Q2 (by initial FDA receipt date),
  consistent with batch submissions.
