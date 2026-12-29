# Multi-biopsy breast cancer: molecular co-detection at two reporting resolutions

**Mohd Ehtesham | Bioinformatics Analyst Portfolio | 29 December 2026**

Precision oncology data quality · Python · reproducible statistical analysis

## Scientific question

When multiple biopsies from the same patient are combined, gene alterations from different specimens can appear to co-occur even when no individually sampled specimen contains both. How often does this happen in repeatedly sampled breast cancer patients, and is incidence greater than a prespecified practical 5% reporting benchmark in **both** of two separately recruited cohorts?

**Outcome:** cross-specimen-only co-detection occurred in both cohorts, but the prespecified greater-than-5% hypothesis was **not supported**. This is a bounded quantitative benchmark, not a new biological mechanism, worldwide first, validated clinical result or journal-ready manuscript. Even a pair observed in one bulk specimen does not prove cellular co-localization; a call not observed is not proof of absence.

- [Prespecified protocol](PROTOCOL.md)
- [Six-mode novelty evidence, rejected candidate and decision](NOVELTY.md) · [search log](search_log.json)
- [Manuscript-style research brief](MANUSCRIPT.md)
- [Interactive HTML report](report.html) (download and open locally; GitHub displays source)
- [Source terms](DATA_LICENSE.md) · [provenance](provenance.json)

## Industry relevance

A [Fred Hutch Bioinformatics Analyst I/II posting](https://careers-fhcrc.icims.com/jobs/32634/bioinformatics-analyst-i-ii/job?in_iframe=1), inspected 29 December 2026, mentions cancer genetics, somatic variant analysis, sequencing data, statistics and Python/R. This project demonstrates those skills, source integration and unit-of-analysis QC. The posting may expire.

## Source data and scope

| Public study | Assay | Source patients / samples | Eligible repeat patients / specimens |
|---|---|---:|---:|
| [MSK 2018](https://www.cbioportal.org/study/summary?id=breast_msk_2018), Razavi et al. | MSK-IMPACT targeted sequencing | 1,756 / 1,918 | 144 / 306 |
| [MBCproject](https://www.cbioportal.org/study/summary?id=brca_mbcproject_2022), Jain et al., provisional December 2021 release | Whole-exome sequencing (WES) | 301 / 379 | 56 / 134 |

Retrieved 29 December 2026 via cBioPortal public REST API; see exact request parameters and local input SHA-256 hashes in [provenance.json](provenance.json). Public sequencing-profile data only. No controlled-access data, individual clinical outcomes, raw reads or genomic positions included. The separately recruited cohorts cannot be verified as person-level disjoint; do not pool them. Fixed prespecified genes: AKT1, CDH1, ERBB2, ESR1, GATA3, NF1, PIK3CA, PTEN, RB1, TP53.

The [cBioPortal Datahub license](https://github.com/cBioPortal/datahub#license) is ODbL 1.0 (attribution and share-alike as applicable). MBCproject is provisional and research-only. Raw inputs and study-local pseudonymous sample/patient IDs are excluded; aggregate tables attributed under [data terms](DATA_LICENSE.md).

## Data dictionary

Source API fields used locally: study/profile identifiers; sampleId and patientId (pseudonymous grouping keys); sequencing subset; profiled flag and genePanelId (nominal eligibility); gene symbol / Entrez identifier; mutationType (classification); mutationStatus (somatic or missing); SAMPLE_TYPE (MSK designated public primary/metastasis annotation only). Published artifacts contain aggregates, not person-level rows.

| Output | Contents and units |
|---|---|
| [qc.csv](qc.csv) | Source and eligible patients/samples, exclusions, duplicates and zero-call sample counts |
| [eda.csv](eda.csv) | Category/value/count summaries for panel, specimen count, type and mutation classifications |
| [gene_frequencies.csv](gene_frequencies.csv) | Gene counts among eligible samples and patients; rare positive cells masked |
| [rates.csv](rates.csv) | Cohort/subset, patients, any-cross-only patient count/rate, Wilson bounds, union/supported/cross-only patient-pair counts, conditional incidence, weighted pair fraction, mean cross-only pairs, primary exact p and bootstrap bounds |
| [pairs.csv](pairs.csv) | Cohort and unordered gene pair, patient denominator; union/same-specimen/cross-only counts, masked when any positive count below five |
| [summary.json](summary.json) | Primary results, decision and independent implementation agreement |
| [provenance.json](provenance.json) | Source IDs, routes, parameters, retrieval timestamps and input hashes |

Proportions are 0–1; blanks are unavailable, masked or undefined, never imputed as zero. Suppressed identifies masked rows. Descriptive subgroup rates withheld for N<10. Patient-pair instances may include multiple different pairs per patient.

## Cleaning, QC and EDA

1. Link the mutation profile to the sequencing manifest and retain profiled tumors even when there is no eligible mutation call. Require joint nominal coverage of all ten genes for every retained biopsy. MSK panel versions IMPACT341 (432), IMPACT410 (968) and IMPACT468 (518) all cover the genes. WES profile indicates profiled but no panel; coverage is nominal by design, not confirmed at each locus.
2. Validate grouping keys and require at least two tissue specimens. All 144 MSK and 56 MBC repeat patients passed nominal coverage; 1,612 and 245 single-specimen patients excluded.
3. Keep prespecified protein-altering classes, exclude other classes (including splice-region rather than splice-site calls), explicitly nonsomatic calls, and collapse duplicates at gene/specimen level. Unknown status retained only in source-described somatic profile, with strict status sensitivity when feasible.
4. Generic API sampleType was uniformly primary despite literature documenting mixed tissue types. Pre-endpoint QC amendment uses MSK designated SAMPLE_TYPE only (918 primary and 1,000 metastasis in source). MBC lacks this field, so no site stratification there. No inference from free-text fields.
5. Keep missingness and coverage uncertainty explicit; absence of observed call is not wild type. No across-study record linkage.

| QC | MSK | MBCproject |
|---|---:|---:|
| Selected-gene raw mutation rows | 2,817 | 395 |
| Excluded variant class | 11 | 4 |
| Duplicate gene/sample calls after filters | 174 | 15 |
| Distinct accepted gene/sample calls (all profiled samples) | 2,632 | 376 |
| Eligible zero-call samples | 41 | 47 |
| Explicit somatic status, retained class rows | 2,696 | 0 |
| Unknown/missing status, retained class rows | 110 | 391 |

## Methods and findings

For each patient, U is all unordered gene pairs from the union of genes detected across biopsies; S is the union of pairs detected together in any one specimen; D=U minus S is the cross-specimen-only set. S is always a subset of U. Primary endpoint: D is nonempty, with the patient as sampling unit. Wilson 95% intervals and exact one-sided binomial tests vs p=0.05, requiring both cohorts p<0.05 (intersection-union, no separate multiplicity correction). Pair-specific results and sensitivities descriptive; no per-pair significance testing. Patient cluster bootstrap (5,000 replicates, seed 20261229) for weighted fraction of union pairs that are cross-only.

| Endpoint | MSK | MBCproject |
|---|---:|---:|
| Patients with >=1 cross-only pair | 8/144 (5.56%) | 5/56 (8.93%) |
| Wilson 95% CI | 2.84–10.58% | 3.87–19.26% |
| Exact one-sided p vs 5% | 0.4318 | 0.1474 |
| Patients with any union pair | 82 | 22 |
| Patients with any supported pair | 80 | 20 |
| Patient-pairs in U / S / D | 175 / 164 / 11 | 32 / 25 / 7 |
| Cross-only fraction of U (bootstrap 95% CI) | 6.29% (2.30–10.98%) | 21.88% (5.56–37.50%) |

![Primary estimates and paired reporting-resolution comparison](primary.png)

The incidence is nonzero in both cohorts. Both intervals include 5%; neither exact test meets the significance criterion. **The greater-than-5% hypothesis in both cohorts was not supported.** This does not establish true incidence at or below 5% or cohort equality. Among patients with any union pair, descriptive rates were 8/82 and 5/22. Do not interpret differing weighted fractions as biological differences.

## Robustness and verification

![Prespecified sensitivity analyses](sensitivity.png)

- Exactly two biopsies: 7/128 and 4/42; three or more: 1/16 and 1/14, with wide intervals.
- Stricter variant classes: 8/144 and 5/56. MSK explicit somatic only: 7/144; unavailable for MBC because all retained class rows have unknown status. No sample exceeded five distinct accepted panel genes.
- MSK site strata: 2/42 primary plus metastatic, 1/23 primary-only, 5/79 metastatic-only. Descriptive only.
- Independent binary matrix and set enumeration agree across all 200 patients and 27,000 pair indicators (45 pairs × 3 sets × 200 patients).
- [Eight tests](tests.log), including 300 random synthetic matrices, passed. [Reproducibility](reproducibility.log): six numeric outputs regenerated with identical SHA-256. [Analysis log](run.log), [rerun](rerun.log), [acquisition log](acquire.log).
- Six novelty searches: closest conceptual prior work already identifies patient/specimen observation-unit issues; novelty bounded to the paired empirical two-cohort estimate.

## Reproduce from source

Python with exact dependency versions pinned in [requirements.txt](requirements.txt). Internet access to www.cbioportal.org required for retrieval. From project directory:

```bash
python -m venv .venv
source .venv/bin/activate  # macOS/Linux; Windows: .venv\Scripts\Activate.ps1
pip install -r requirements.txt
python acquire.py
python analysis.py
python -m unittest -v test_analysis
python report.py
```

[acquire.py](acquire.py) downloads into ignored data/ and records hashes. [analysis.py](analysis.py) checks integrity, computes QC/results. [test_analysis.py](test_analysis.py) checks edge cases and independent implementations; [report.py](report.py) renders PNGs and offline HTML report. Open report.html locally for filters. Source updates may change results; compare new provenance with deposited manifest.

## Limitations and publication scope

Nonrandom repeat biopsies, selection, assay sensitivity and sampling intensity influence observed rates. No locus-specific callability, tumor purity, subtype, therapy or timing modeled. WES versus targeted sequencing and absent explicit MBC mutation status are substantial differences. Bulk detection is not clone or single-cell evidence. Cohorts separately recruited but not guaranteed nonoverlapping. Sample sizes are small, estimates imprecise. The 5% threshold is practical and arbitrary, not clinical. Pair summaries descriptive and rare counts masked. Targeted novelty search is not exhaustive; further systematic literature review, independent nonoverlapping validation with harmonized locus coverage, and expert scrutiny needed prior to submission.

AI assistance was used for literature screening, protocol drafting, scripting and documentation. Human investigators must independently verify claims, code, provenance and novelty, accept responsibility and comply with journal disclosure policies. No AI authorship, journal acceptance, clinical advice or diagnostic claim.

## References

1. Razavi P et al. The Genomic Landscape of Endocrine-Resistant Advanced Breast Cancers. Cancer Cell (2018). [PMID 30205045](https://pubmed.ncbi.nlm.nih.gov/30205045/).
2. Jain et al. The Metastatic Breast Cancer Project. medRxiv (2023 preprint). [10.1101/2023.06.07.23291117](https://doi.org/10.1101/2023.06.07.23291117).
3. Interpreting Mutation Co-Occurrence in Cancer Genomics Under Biological Context. Cancers (2026). [10.3390/cancers18172833](https://doi.org/10.3390/cancers18172833).
4. Cerami E et al. The cBio Cancer Genomics Portal. Cancer Discovery (2012). [PMID 22588877](https://pubmed.ncbi.nlm.nih.gov/22588877/).
5. Gao J et al. Integrative Analysis of Complex Cancer Genomics and Clinical Profiles Using the cBioPortal. Science Signaling (2013). [10.1126/scisignal.2004088](https://doi.org/10.1126/scisignal.2004088).
