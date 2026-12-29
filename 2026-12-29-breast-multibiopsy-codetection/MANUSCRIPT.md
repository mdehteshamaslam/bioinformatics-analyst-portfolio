# Observational resolution and apparent co-detection of breast cancer gene pairs: a two-cohort empirical audit

**Manuscript-style research brief, 29 December 2026.** Not peer reviewed/submitted. Prospective investigators must verify all source, code and interpretation claims; no authorship or publication priority is asserted.

## Abstract

**Background:** Combining repeated tumor specimens at patient level can imply molecular co-detection without a jointly detected specimen. We estimated the magnitude of this difference rather than assuming molecular interaction. **Methods:** In public MSK 2018 and provisional MBCproject breast cancer sequencing profiles, we selected patients with at least two nominally jointly profiled tumor specimens and ten prespecified genes. The primary endpoint was at least one unordered pair in a patient's ever-detected gene union unsupported by any observed individual specimen. We prespecified exact one-sided binomial tests against a practical 5% benchmark, requiring both cohorts to reject at alpha=0.05, and Wilson 95% intervals. **Results:** Among 144 and 56 eligible patients (306 and 134 specimens), respectively, 8 (5.56%; 95% CI 2.84–10.58%) and 5 (8.93%; 3.87–19.26%) had a cross-specimen-only pair. Exact p-values were 0.4318 and 0.1474. Cross-only pairs comprised 11/175 and 7/32 patient-pair instances in the union. Two computational implementations agreed on all indicators. **Conclusion:** The reporting-resolution difference was observed in both cohorts, but the hypothesis of incidence greater than 5% in both was not supported. Uncertain coverage, selection, cohort differences and limited precision preclude biological, clinical and universal prevalence conclusions.

## Introduction

Bulk cancer sequencing supports summaries at multiple observational levels. Previous literature characterizes breast cancer genomic evolution and heterogeneity (1,2), and a recent co-occurrence review explicitly distinguishes patient co-detection from specimen and cellular observations (3). The general distinction is known. Our targeted screening ([NOVELTY.md](NOVELTY.md)) did not identify the precise empirical estimate of cross-specimen-only patient burden using a paired same-patient resolution comparison across these two cohorts. We asked whether >5% patient-level incidence is supported in both, under a fixed gene set and joint nominal coverage criteria. The threshold is a nonclinical reporting benchmark. This is an auditable quantitative benchmark rather than a novel mechanism or algorithm.

## Methods

[Protocol](PROTOCOL.md) recorded before mutation data retrieval. Public somatic mutation profiles and sequencing manifests from cBioPortal (1,2,4,5) were acquired 29 December 2026, study IDs breast_msk_2018 and brca_mbcproject_2022. No controlled-access data or clinical outcomes acquired. Source releases comprised 1,756 and 301 patients. Ten prespecified genes: AKT1, CDH1, ERBB2, ESR1, GATA3, NF1, PIK3CA, PTEN, RB1, TP53. Gene panel membership checked for MSK; WES nominal coverage assumed when profiled in MBC because locus callability unavailable. Patients required at least two sequenced tissue specimens and full nominal coverage in all such specimens. Eligible zero-call specimens retained. Prespecified protein-altering MAF classes selected; explicitly nonsomatic calls removed and gene/sample duplicates collapsed. Missing status is not explicit somatic verification.

A documented pre-endpoint QC amendment addressed generic API sample-type labels inconsistent with source publications; designated MSK SAMPLE_TYPE was used for site sensitivity only. No site stratification in MBCproject. U represented all unordered pairs of genes detected across a patient's specimens, S the union of pairs observed together in individual specimens, D=U−S. Primary patient indicator was nonempty D. Wilson 95% intervals and exact one-sided tests against p=0.05 per cohort; conjunction required rejection in both (intersection-union). All secondary/stratified analyses descriptive, no pair-level significance tests. Weighted fraction summed D over U across patients, with percentile bootstrap intervals from 5,000 patient resamples. Sensitivities included biopsy number, stricter classes, explicit somatic status where available, MSK site group and excluding patients with any sample containing >5 panel genes. No across-cohort linkage or individual data exported; small pair counts masked. Code, exact retrieval parameters, hashes and package versions are included.

## Results

All 144 MSK and 56 MBCproject repeat patients met nominal coverage; 1,612 and 245 single-specimen patients excluded. Of 2,817 and 395 selected-gene source rows, 11 and 4 were excluded by class, with 174 and 15 duplicate gene/sample calls collapsed. Among eligible biopsies, 41 and 47 had no retained calls. After class filtering, unknown-status rows numbered 110 and 391; all MBCproject retained class rows had unknown status. See [QC](qc.csv), [EDA](eda.csv), [rates](rates.csv) and [primary figure](primary.png).

| Cohort | Endpoint count | Wilson 95% CI | One-sided p | U / S / D patient-pairs |
|---|---:|---:|---:|---:|
| MSK | 8/144 (5.56%) | 2.84–10.58% | 0.4318 | 175 / 164 / 11 |
| MBCproject | 5/56 (8.93%) | 3.87–19.26% | 0.1474 | 32 / 25 / 7 |

Hypothesis not supported. Among patients with any union pair, incidence 8/82 and 5/22. Weighted fractions 6.29% (bootstrap CI 2.30–10.98%) and 21.88% (5.56–37.50%). Exactly two biopsies yielded 7/128 and 4/42; three or more, 1/16 and 1/14. Stricter classes preserved primary counts. Explicit somatic-only MSK gave 7/144, unavailable in MBC. MSK site rates 2/42 primary+metastasis, 1/23 primary-only, 5/79 metastasis-only. No sample exceeded five panel genes. These are descriptive, not comparative inferences. Independent matrix and set implementations agreed for 27,000 indicators; eight tests passed; six numerical outputs reproduced identical hashes on same snapshot.

## Discussion

Both cohorts contained patient-level union pairs without support from an individual sampled biopsy. The 5% benchmark was not exceeded with adequate statistical evidence in either cohort. The higher MBCproject point estimate and weighted fraction cannot establish a cohort or biological difference: assay, case mix, status and sampling differ. The result quantifies a known observational-unit distinction, not evidence for a novel interaction. Reporting should distinguish patient-aggregated co-detection from calls within a sampled tissue; even the latter provides no evidence of co-localization in a cell or clone.

## Limitations and future work

Nonrandom repeat biopsies, limited effective sample size, no locus coverage, tumor purity, timing, receptor subtype or treatment adjustment; confounding cannot be excluded. MBCproject provisional release lacks explicit status and designated site information. Separate recruitment does not ensure cohorts are nonoverlapping. Binomial tests/intervals assume independent patient-level sampling within cohort and do not imply representative population prevalence. The 5% threshold is practical, not clinically validated. Novelty is provisional as the conceptual distinction is already known. Independent nonoverlapping confirmation with locus coverage, systematic review, prespecified broader panel sensitivity and expert review are necessary before submission. Retain negative threshold result. Timestamp is local, not third-party prospective registration.

## References

1. Razavi P et al. The Genomic Landscape of Endocrine-Resistant Advanced Breast Cancers. Cancer Cell (2018). [PMID 30205045](https://pubmed.ncbi.nlm.nih.gov/30205045/).
2. Jain et al. The Metastatic Breast Cancer Project. medRxiv (2023 preprint). [10.1101/2023.06.07.23291117](https://doi.org/10.1101/2023.06.07.23291117).
3. Interpreting Mutation Co-Occurrence in Cancer Genomics Under Biological Context. Cancers (2026). [10.3390/cancers18172833](https://doi.org/10.3390/cancers18172833).
4. Cerami E et al. The cBio Cancer Genomics Portal. Cancer Discovery (2012). [PMID 22588877](https://pubmed.ncbi.nlm.nih.gov/22588877/).
5. Gao J et al. Integrative Analysis of Complex Cancer Genomics and Clinical Profiles Using the cBioPortal. Science Signaling (2013). [10.1126/scisignal.2004088](https://doi.org/10.1126/scisignal.2004088).

**Disclosure:** [Data attribution and terms](DATA_LICENSE.md); no individual records redistributed. AI assistance for screening, protocol drafting, coding and documentation. Human researchers must check claims and comply with journal AI disclosure and authorship policies. No journal submission or authorship claim.
