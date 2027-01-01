# When same-target drug responses disagree: does the disagreement transfer?

**Bioinformatics research portfolio | Mohd Ehtesham | 1 January 2027 | Pharmacogenomics / preclinical screening**

An end-to-end, reproducible analysis of two public GDSC cancer cell-line screening assays. The scientific question is about *repeatability of extreme compound-to-compound relative sensitivity contrasts*, not about recommending cancer treatments.

## Main findings

| Analysis | Result |
|---|---:|
| Raw fitted response rows, GDSC1 / GDSC2 | 333,161 / 242,036 |
| Harmonized, paired model–compound observations | 58,779 |
| Eligible observations for lineage-relative ranking | 54,784 |
| Discovery extreme same-target comparisons | 3,304 |
| Matched comparisons | 3,245 (98.21%) |
| Distinct matched cell-line models / target labels / lineages | 691 / 12 / 24 |
| Held-assay replication, same-target / different-pathway control (equal model weight) | 30.69% / 40.11% |
| Paired rate difference | −9.42 percentage points |
| Conditional model-bootstrap interval | −11.91 to −7.08 pp |

![Matched transfer rates and per-model paired differences](02_primary.png)

The observed difference is in the hypothesized direction. Extreme same-target rank disagreements were less often retained in GDSC2 than equally extreme different-pathway contrasts sharing the same anchor and model. This does **not** establish that all such disagreements are measurement errors or that same-target compounds are interchangeable. The inference is restricted to this selected, historical, overlapping model panel and the chosen endpoints; it is not a clinical, causal or population-level claim.

**Publication status:** research candidate for expert review, not a validated publication or a claim of worldwide priority. Six documented distinct prior-art searches preceded analytical retrieval. The closest predecessor removed atypical class responses from both screens to assess correlation; our prespecified test retains extreme discovery events and compares their persistence in a held assay to same-anchor controls. See [novelty evidence](NOVELTY.md), [pre-data protocol](PROTOCOL.md) and [research brief](MANUSCRIPT.md).

## Why it matters for industry

The screening reproducibility question maps to pharma research data analytics, harmonization, assay QC, benchmarking and target-prioritization workflows. Current postings examined on the retrieval date include Amgen computational biology (screening, DepMap, data integration), PharmaEssentia computational biology (perturbation, validation) and an o2h multi-omics bioinformatician position (dose-response analytics). Exact links and evidence in [NOVELTY.md](NOVELTY.md). This is an example of relevant techniques, not a quantified estimate of vacancies.

## Data acquisition and provenance

Public, non-patient cancer cell-line fitted response data from the Wellcome Sanger Institute:

- [GDSC1 release 8.4 workbook, 24 July 2022](https://ftp.sanger.ac.uk/pub/project/cancerrxgene/releases/release-8.4/GDSC1_fitted_dose_response_24Jul22.xlsx)
- [GDSC2 release 8.4 workbook, 24 July 2022](https://ftp.sanger.ac.uk/pub/project/cancerrxgene/releases/release-8.4/GDSC2_fitted_dose_response_24Jul22.xlsx)
- [Sanger GDSC documentation](https://depmap.sanger.ac.uk/documentation/datasets/drug-sensitivity/) (assays and schema).
- [Usage policy](https://depmap.sanger.ac.uk/documentation/data-usage-policy/): research and educational use; commercial use restricted absent permission. No source workbooks, cell-line-level results or cached rows in this repository; only aggregate analysis outputs and links. See [data use](DATA_LICENSE.md).
- Source publication: Iorio et al., *A Landscape of Pharmacogenomic Interactions in Cancer*, Cell (2016), [DOI:10.1016/j.cell.2016.06.017](https://doi.org/10.1016/j.cell.2016.06.017).
- Downloaded on **1 January 2027**; exact file sizes, UTC verification times and SHA-256 in [provenance.json](provenance.json). Both source files are public and were downloaded and parsed.

### Data dictionary

| Original column | Meaning / handling |
|---|---|
| DATASET | Screening assay identity, checked against expected workbook |
| SANGER_MODEL_ID | Stable cell-line model ID; exact cross-screen join, not exported |
| TCGA_DESC | Nominal lineage class; normalize text, exclude generic/missing/ambiguous labels |
| DRUG_NAME | Compound label; normalize case/whitespace, no fuzzy aliases |
| PUTATIVE_TARGET | Nominal target label; exact shared annotation, not evidence of biochemical selectivity |
| PATHWAY_NAME | Nominal pathway; shared across screens, disambiguates target and control |
| MIN_CONC / MAX_CONC | Screen concentration bounds; median positive valid bounds after replicate collapse; dose-ratio sensitivity only |
| AUC | Normalized viability curve area; smaller values conventionally mean stronger sensitivity; finite within [0,1] required |

Other source columns are intentionally not analyzed; no IC50 or clinical outcomes. A lower AUC is **not** equivalent to a drug being clinically more efficacious.

## Data engineering, EDA and QC

1. Download both fixed-release spreadsheets; validate XLSX signatures and SHA-256. Source worksheet dimension metadata is incorrectly A1:A1; use streaming openpyxl with `reset_dimensions()` to read actual rows.
2. Validate assay labels and required fields; harmonize exact drug, target and pathway names and consistent lineage per stable model ID. No aliases guessed. No imputation. Missing or generic target/pathway rows: 50,037 and 48,531; missing lineage rows: 63,835 and 46,938. All AUC values passed finite [0,1] check; no missing model/drug IDs. Counts overlap and should not be added.
3. Collapse valid duplicates by median per model × compound within each screen (10,173 duplicate groups in GDSC1 and 1,101 in GDSC2 after identity filtering). Keep dose-bound medians; unmatched observations excluded.
4. Strict common identity yields 97 compounds, 779 annotation-consistent models; 778 actually have paired responses across 30 lineages. Restrict per compound–lineage to at least 12 common measured models and nonconstant discovery AUC.
5. Ranking panel comprises 54,784 observations, 746 models, 97 compounds and 24 lineages across 1,995 compound–lineage groups. Median group size is 25. Median AUC 0.92625 and 0.92845; median per-group Spearman agreement 0.328, descriptive only.

![Rank-eligible AUC distributions and paired rank agreement](01_eda.png)

See [QC counts](qc.json), [EDA metrics](eda.json) and [lineage coverage](lineage_coverage.csv). Data loss from strict overlap/annotation rules is substantial, creating selection bias; the analysis is not the entire GDSC panel.

## Analytical strategy

The protocol and novelty decision were hashed before analytical download (see [pre-data hashes](pre_data.sha256)). Discovery uses GDSC1; GDSC2 is held out for measuring replication (overlapping observation availability and annotations are allowed before matching, response values are not used to select controls).

- Within each compound × lineage, rank AUC in the **same matched model set across both assays**. Relative sensitivity p = (n − rank)/(n − 1), average ties; higher p means more sensitive than lineage peers for that compound.
- Same nominal target **and** pathway, distinct compounds; earlier lexical name is anchor. Within a model, discovery signed rank contrast d = p(anchor) − p(other) must have absolute magnitude at least 0.40.
- Match one unrelated drug against that anchor in the same model, differing both target *and* pathway, with same direction and magnitude ≥ 0.40, signed contrast within 0.05. Minimize signed-contrast difference, lexical tie break, replacement allowed. Mean absolute discovery contrast difference 0.00587 rank units.
- Held-assay replication: same sign and contrast magnitude ≥ 0.25. Compute paired 0/1 outcome difference per event, average by model, weight models equally. Model is the biological sampling unit rather than every pair being treated as independent.
- Use 2,000 fixed-seed percentile draws of model-level paired differences to characterize conditional variation. **Not a population confidence interval**: fixed drugs, rank references and event matching; overlapping ranks induce dependence. No p-values or multiple group significance testing. One prespecified primary endpoint; sensitivity/group summaries descriptive, so no multiple-testing correction is applied.
- Minimum event/model/target/lineage coverage prespecified (200/100/5/3) passed. Synthetic tests verify mechanics, rank behavior, no validation-driven matching, and equal model weighting.

## Robustness and caveats

![Conditional paired differences across prespecified sensitivity tests](03_sensitivity.png)

All nine estimable non-primary prespecified variants had negative point estimates, spanning −10.10 to −3.84 pp. Reverse assay (−3.84 pp) and lexical anchor (−4.59 pp) attenuate the difference; direction is stable but magnitude depends on orientation. Duplicate-free (−8.69 pp), wider discovery spread (−9.58 pp) and single-label targets (−10.10 pp) are consistent in direction. **Dose-range matched analysis failed feasibility**: only 7,056 paired observations (15 drugs), of which 6,426 observations (13 drugs) rank-eligible; no target/pathway group had two compounds. Therefore no dose-matched primary contrast is estimable. The assay and dose-range differences remain major unresolved confounders.

Leave-one-label checks: omission of each of 12 targets gave −11.10 to −8.21 pp; omission of each of 24 lineages gave −9.92 to −8.71 pp. Not independent estimates. One of 12 target-label summaries is positive; report all rather than highlighting only favorable labels.

- [Primary metrics](primary.json)
- [Full sensitivities](sensitivity.csv)
- [Leave-one-target/lineage-out](leave_one_out.csv)
- [Target summaries](target_summary.csv), [lineage summaries](lineage_summary.csv) — descriptive, small groups unstable; labels may be broad mechanisms.
- [Manuscript-style research brief](MANUSCRIPT.md), [prior-art audit and search logs](NOVELTY.md).

Unresolved issues include correlated ranks/reference panels, potentially reused controls, regression to the mean, different compound response precision and dose ranges, exact-name alias/duplicate heterogeneity, incomplete target annotation (different labels do not guarantee disjoint biology), lineage granularity and shared model selection. GDSC2 is a different assay in overlapping cells, **not** fresh biological cohort replication. Use independent CTRP/PRISM screens and a prespecified harmonized-dose or curve-level analysis before journal submission; a human expert must verify literature scope and statistical design. No diagnostic or therapeutic inference.

## Reproduce locally

Python 3.12.16 was used. From this directory:

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python acquire.py
python prepare.py
python -m unittest -v test_analysis
python analysis.py
```

On Windows activate with `.venv\Scripts\activate`. Allow about 51 MB for raw XLSX files plus local cache. Do not obtain data through an unofficial mirror. The local `data/` directory contains source workbooks, per-pair cache and acquisition log; it is ignored by Git. Compare source file hashes with committed [provenance](provenance.json). Never load a pickle from an untrusted source: `prepare.py` generates the local cache from source files. `analysis.py` writes all CSV, JSON and PNG results to the project folder. [Verification notes](VERIFICATION.md) document the rerun and tests. No credentials required.

| File | Purpose |
|---|---|
| [acquire.py](acquire.py) | Download source; record hash and source URL |
| [prepare.py](prepare.py) | Stream, validate, harmonize, aggregate and pair tables |
| [analysis.py](analysis.py) | Rank, match, estimate, test sensitivity and plot |
| [test_analysis.py](test_analysis.py) | Unit checks with synthetic inputs |
| [requirements.txt](requirements.txt) | Tested dependency versions |
| [PROTOCOL.md](PROTOCOL.md) | Prespecified design, timestamp and thresholds |
| [NOVELTY.md](NOVELTY.md) | Searches, evidence matrix and bounded novelty |
| [MANUSCRIPT.md](MANUSCRIPT.md) | Research brief including verified citations and limitations |

**AI assistance:** ChatGPT assisted with literature reconnaissance, study design, code, execution, and writing. Mohd Ehtesham should independently review and verify data, code, claims, and applicable journal rules before submission; AI is not a publication author.
