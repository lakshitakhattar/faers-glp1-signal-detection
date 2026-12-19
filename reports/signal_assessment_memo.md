# Signal Assessment Memo: GLP-1 Receptor Agonists

**Subject:** Triangulation of FAERS disproportionality signals with automated literature surveillance  
**Products:** semaglutide, tirzepatide (GIP/GLP-1 dual agonist), liraglutide, dulaglutide, exenatide, lixisenatide  
**Data period:** FAERS 2023 Q1 to 2026 Q3; PubMed 2015 to December 2026  
**Prepared by:** Lakshita Khattar (portfolio project, not a regulatory submission)  
**Date:** December 2026

---

## 1. Background

GLP-1 receptor agonists (GLP-1 RAs) are now among the most reported drugs in FAERS. Their use for
obesity has grown fast, and media attention and litigation about gastrointestinal effects
have also grown. This memo combines two independent evidence streams to prioritise safety
topics for review:

1. **Spontaneous reports.** We looked for disproportionate reporting in FAERS.
2. **Published literature.** A fine-tuned language model extracted drug and adverse-event
   pairs from PubMed abstracts.

We then checked each pair against the current US prescribing information.

All findings are **signals** (hypotheses that need evaluation). They are not evidence that a
drug causes an event.

## 2. Data sources

| Source | Content | Size |
|---|---|---|
| FAERS (FDA quarterly ASCII files) | Deduplicated cases, suspect drugs only (PS/SS) | 5,269,853 cases; 273,278 with a GLP-1 RA |
| PubMed (NCBI E-utilities) | GLP-1 RA abstracts with adverse-event terms, 2015 onward | 4,058 abstracts (617 case reports) |
| US labels (openFDA drug label API) | Boxed warning, warnings and precautions, adverse reactions | 9 of 12 brand labels retrieved; Rybelsus, Bydureon BCise and Adlyxin were not returned by the API |

## 3. Methods

**FAERS**
- **Case-level 2x2 tables.** For each drug and MedDRA Preferred Term (PT), we built a 2x2 table
  of cases. The background was all other FAERS cases in the period.
- **A signal needed 2 of 3 methods:** the Evans criteria (PRR), the lower 95% bound of the ROR
  above 1, or the IC025 above 0. At least 3 cases were required.
- **Excluded terms.** Non-clinical terms (medication errors, off-label use, product issues)
  were excluded.
- **Sensitivity analyses** (four): health-professional reports only, lawyer reports excluded,
  US only, and an active comparator (SGLT2 and DPP-4 inhibitors as background).

**Literature**
- **Model.** PubMedBERT was fine-tuned on ADE Corpus v2. On held-out documents it scored F1 0.87
  for ADE sentence classification and micro-F1 0.88 for drug and event spans.
- **Pairs.** Extracted events were normalised to FAERS PTs. Only high-confidence mappings were
  used (84% correct in a 50-item spot-check).
- **Unit of evidence.** For each drug and PT, the literature evidence is the number of distinct
  abstracts.

**Triangulation**
- Each (drug, PT) pair was classed as **both sources**, **FAERS only**, or **literature only**.
- Separately, each pair was marked as **on the US label** or not. This used an automated text
  match in the label's safety sections, and the matched snippet is kept for review. The match
  ignores mentions that describe a pre-existing condition or a precaution, such as "not
  recommended in patients with severe gastroparesis".

## 4. Results

### 4.1 Overall agreement (individual drugs)

| Evidence class | Drug-PT pairs |
|---|---:|
| Both FAERS signal and literature | 281 |
| FAERS signal only | 1,241 |
| Literature only, reported in FAERS but not disproportionate | 532 |
| Literature only, no FAERS case | 176 |

- **Label coverage.** Of the 281 pairs found in both sources, 115 (41%) matched a term in the
  US label. 161 are not labeled and are not an intended effect or indication term. Of those
  161, 61 kept their signal in all four sensitivity analyses. 29 of the 61 have at least
  2 abstracts.
- **Why most FAERS signals have no literature support.** Most FAERS-only signals are common or
  non-specific terms that authors rarely write about.
- **Why literature-only pairs can be absent from FAERS.** They include events that are well
  known and labeled, such as nausea with exenatide and acute kidney injury with semaglutide.
  Events that are expected, and already well known, often do not show disproportionate
  reporting.

### 4.2 Events of special interest

![ESI triangulation](../outputs/figures/07_triangulation_esi.png)

Values are for the GLP-1 RA class unless a drug is named.

| Event | FAERS cases | ROR (95% lower bound) | Robust in all 4 sensitivity analyses | Literature abstracts | On US label |
|---|---:|---:|---|---:|---|
| NAION / optic ischaemic neuropathy | 1,327 | 54.7 (49.1) | Yes | 52 | Tirzepatide (Zepbound) only |
| Semaglutide: NAION | 1,125 | 121.3 (110.1) | Yes | 51 | Not in retrieved semaglutide labels |
| Gastroparesis | 6,108 | 60.5 (57.5) | Yes | 17 | No (precaution only) |
| Cholelithiasis / cholecystitis | 2,590 | 5.4 (5.1) | Yes | 21 | Yes, warnings |
| Intestinal obstruction / ileus | 3,006 | 3.4 (3.3) | Yes | 15 | Yes, postmarketing |
| Thyroid cancer / neoplasm | 533 | 5.4 (4.9) | Yes | 11 | Yes, boxed warning |
| Pancreatitis | 3,814 | 5.2 (5.0) | Lost vs active comparator | 61 | Yes, warnings |
| Hypoglycaemia | 3,943 | 5.2 (5.0) | Lost vs active comparator | 62 | Yes, warnings |
| Alopecia | 3,871 | 1.9 (1.8) | Lost in HCP-only | 15 | Yes, adverse reactions |
| Suicidal ideation / behaviour | 1,546 | 0.65 (0.61) | Not a class signal | 27 | Wegovy warning |
| Acute kidney injury | 1,301 | 0.55 (0.52) | Not a signal | 29 | Yes, warnings |
| Pulmonary aspiration | 257 | 0.54 (0.48) | Not a signal | 8 | Yes, warnings |

### 4.3 Unlabeled signals supported by both sources

These signals persisted in every sensitivity analysis and had at least 2 abstracts.

- **Gastric motility (semaglutide).** Impaired gastric emptying (4,426 cases, ROR 91.9;
  14 abstracts), gastric hypomotility (ROR 65.2; 5 abstracts) and cyclic vomiting syndrome
  (488 cases, ROR 428; 2 abstracts).
- **Gastric emptying (tirzepatide).** Impaired gastric emptying (1,790 cases, ROR 8.8;
  3 abstracts).
- **Excess weight loss and muscle loss (semaglutide).** Abnormal loss of weight (299 cases,
  ROR 17.0; 6 abstracts), muscle atrophy (283 cases, ROR 5.6; 5 abstracts) and malnutrition
  (278 cases, ROR 6.9; 2 abstracts).
- **Other eye events (semaglutide).** Visual impairment (1,508 cases, ROR 3.1; 7 abstracts),
  optic disc oedema (ROR 13.5; 3 abstracts) and optic neuritis (ROR 3.5; 3 abstracts).
- **Ischaemic colitis.** Tirzepatide: 135 cases, ROR 2.8, 3 abstracts. Semaglutide:
  140 cases, ROR 6.8, 2 abstracts.
- **Ketoacidosis (tirzepatide).** Euglycaemic diabetic ketoacidosis (105 cases, ROR 1.7;
  11 abstracts, 10 of them case reports). This did **not** persist against the SGLT2i/DPP-4i
  comparator. That is expected, because SGLT2 inhibitors are a known cause of euglycaemic DKA
  and so raise the comparator background.

## 5. Limitations

**FAERS**
- **No exposure denominator.** FAERS cannot give incidence rates.
- **Reporting bias.** Reporting is voluntary and affected by media attention and litigation
  (stimulated reporting).
- **Confounding by indication.** This is partly addressed by the active comparator.
- **Residual problems.** Some duplicates remain, and reports are not medically verified.
- **Small lawyer subgroup.** Only 1,932 GLP-1 cases carry a lawyer reporter code, so the
  "exclude lawyer" analysis cannot rule out litigation-driven reporting through other routes.

**Literature**
- **Co-occurrence, not causality.** Pairs mean a drug and an event appeared in the same
  sentence, not that the authors judged them causal.
- **Uneven extraction.** The model is weaker on event spans (F1 0.82) than on drug names (0.95).
- **Normalisation errors.** About 16% of mappings in the spot-check were wrong.
- **Not independent counts.** Publication counts follow research interest, and one topic, such
  as NAION, can produce many reviews of the same few cases.

**Labels**
- **Automated, partial check.** The label check is text matching. A "not labeled" result needs
  confirmation against the full current label, including labels the API did not return.
- **Lagging versions.** Label versions in openFDA can lag behind FDA approvals.

## 6. Recommendations

| Signal | Recommendation | Rationale |
|---|---|---|
| NAION (semaglutide, liraglutide, class) | **Evaluate further (priority)** | Strongest disproportionality in the dataset. Robust in every analysis. Most-published pair in the literature. On the tirzepatide (Zepbound) label but not found in the retrieved semaglutide labels. Confirm the current US label status and review the published observational studies and case series. |
| Gastroparesis / impaired gastric emptying (class) | **Evaluate further** | Very high ROR that survives exclusion of lawyer reports and the active comparator. Labels describe delayed gastric emptying as a mechanism, and severe gastroparesis only as a precaution. Litigation may still inflate reports through other reporter types, so case-level review should check persistence after stopping the drug. |
| Excess weight loss, malnutrition, muscle atrophy (semaglutide) | **Evaluate further** | Robust and supported by case reports. Relevant to obesity use and older patients. These may overlap with the intended effect, so case review should separate expected from clinically harmful weight loss. |
| Ischaemic colitis (tirzepatide, semaglutide) | **Monitor** | Moderate ROR with a small number of case reports. Biologically plausible via volume depletion, but the evidence is thin. |
| Euglycaemic DKA (tirzepatide) | **Monitor** | Mostly case reports. Of the 26 tirzepatide abstracts with any ketoacidosis term, 9 mention an SGLT2 inhibitor and 10 mention fasting, low intake or surgery. Not robust to the active comparator. Review co-medication in cases. |
| Pancreatitis, gallbladder disease, intestinal obstruction, thyroid C-cell tumours | **Monitor (routine)** | Already labeled, and the signals are consistent with the labels. Thyroid reporting is likely influenced by the boxed warning and increased screening. |
| Hypoglycaemia | **Close (routine monitoring)** | Labeled. The signal disappears against diabetes comparators, which is consistent with confounding by indication and co-prescribed insulin or sulfonylureas. |
| Suicidal ideation / behaviour | **Monitor** | Not disproportionate at class level (ROR 0.65). Weak signals for semaglutide (ROR 1.34) and liraglutide (ROR 1.54) that are not robust to the US-only analysis. A warning already exists in the Wegovy label. |
| Acute kidney injury, pulmonary aspiration | **Close for FAERS purposes** | Labeled. No disproportionate reporting against all-drug or active-comparator backgrounds. |

## 7. Reproducibility

- **Rebuild:** `python run_all.py` rebuilds Phase 1, `python run_phase2.py` rebuilds Phase 2, and
  `python scripts/17_triangulate.py` rebuilds this triangulation.
- **Pair-level evidence:** `outputs/triangulation.csv` has one row per drug-PT pair, with the
  label snippet.
- **Event-of-interest view:** `outputs/phase3/esi_triangulation.csv`.
- **Label versions used:** `outputs/phase3/label_sources.csv`.
