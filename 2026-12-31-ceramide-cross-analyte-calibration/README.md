# Can cross-analyte reference calibration transfer across plasma matrices?

**Mohd Ehtesham | Bioinformatics analyst portfolio · Project 06 · 31 December 2026**

**Domain:** Quantitative human lipidomics / metabolomics, assay quality and cross-laboratory reproducibility.  
**Research status:** Retrospective, provisionally novelty-screened methodological benchmark; candidate for expert review, not a clinically validated method or accepted journal manuscript.

## Executive findings

Can already quantified ceramide concentrations be harmonized when the target's own common reference measurement is withheld? On **33 distinct laboratories (396 lab × held-out matrix × analyte contrasts)**, a scale factor computed solely from the other three ceramides in SRM1950 reduced mean absolute log₂ deviation from other-lab consensus from **0.2633 to 0.1596 (39.4%)**. The mean paired improvement was **+0.1036 log₂**. However, just **18/33 laboratories improved and 15 worsened**; median lab improvement was only +0.0053. Same-target calibration (requires target reference data) performed better, with error 0.0890. These are differences in interlaboratory **agreement**, not improved accuracy or clinical outcomes.

![Primary data result: mean log error and lab-level paired improvement distribution](primary.png)

![Held-out matrix and ceramide improvement](matrix_target.png)

### Why this project?

Interlaboratory consistency is a critical obstacle in quantitative omics, analytical development and assay QC. Current job/industry evidence was checked rather than inferred: [Axiom computational mass spectrometry posting](https://jobs.ashbyhq.com/axiombio/a3191175-40d4-4f75-aec2-18313600413a), [PrecizionIQ metabolomics research assistant December 2026](https://rcb.res.in/files/advertisement-files/precizioniq_research_assistant_metabolomics_jd_1.pdf), and [NIST measurement quality program](https://www.nist.gov/news-events/news/2025/03/assuring-accuracy-metabolite-measurement-and-identification). The original ring trial already compared authentic standards and **same-analyte** reference recalibration. This deliberately tests the additional, different constraint that the target reference is unavailable. Median normalization itself is known; novelty is the empirical held-target-out reference panel stress test, not an algorithm claim.

- [NOVELTY.md](NOVELTY.md): six distinct live prior-art searches, direct Europe PMC records, comparisons to nearest work, bounded decision, demand and source feasibility.
- [PROTOCOL.md](PROTOCOL.md): time-stamped pre-data hypothesis, primary endpoint, fixed inclusion rule, transfer validation and sensitivities; [pre-data checksums](pre_data.sha256).
- [REJECTED_A_NO_GO.md](REJECTED_A_NO_GO.md): original NIST annotation portability candidate stopped because source tables did not preserve needed evidence cells. This study uses a different quantitative data source.
- [MANUSCRIPT.md](MANUSCRIPT.md): manuscript-style research brief. Human scientific review and independent replication required.

## Data source and structure

Torta et al., *Nature Communications* 15, 8562 (2024), [DOI 10.1038/s41467-024-52087-x](https://doi.org/10.1038/s41467-024-52087-x), [PMCID PMC11449902](https://pmc.ncbi.nlm.nih.gov/articles/PMC11449902/). The authors studied 34 laboratories and 39 contributed datasets on NIST SRM1950 and three separately pooled reference materials (hTAG, DB and YAA), measuring four ceramides. Published Supplementary Dataset 1, MOESM3, contains already averaged concentrations in two sheets (multi-point and single-point calibration). MOESM4/5, also retrieved, are templates/protocols and are not used. [Provenance with exact file URLs and SHA-256](provenance.json); retrieved 31 Dec 2026. No controlled-access or individual patient data, no raw source XLSX or lab IDs committed. [License and redistribution constraints](DATA_LICENSE.md): CC BY-NC-ND source article/supplement, independent factual aggregates only, not reproduced or modified publisher figures. Archive-specific license unverified; no archive content reused.

| Source field | Description |
|---|---|
| SampleType | SRM = NIST SRM 1950; hTAG, DB and YAA = three distinct pooled reference materials |
| LabNum | Anonymized publication lab number; independent sampling unit for this analysis |
| LabId | Original contribution ID; one lab may contribute several panels |
| CeramideName | Cer 18:1;O2 with fatty acyl chain 16:0, 18:0, 24:0 or 24:1 |
| Protocol | SOP (study's recommended) or OTHER; used for predetermined selection |
| LC, MassAnalyzerType, MassAnalyzerResolution | Separation and instrument metadata, contextual not adjustment factors |
| ConcMultiPoint, ConcSinglePoint | Reported mean concentration (µmol/L), multi- or single-point calibration |
| Outlier | Original author's Tukey fence flag; intentionally **not** used to exclude observations |

### Preprocessing and quality controls

- Check SHA-256, workbook sheets and expected field set. Each concentration sheet contained 624 rows (39 panels × 16 cells), 34 distinct lab numbers. Source contains 41 LabNum/LabId/Protocol tuples because two panels have inconsistent protocol labels for one cell each.
- Select one contribution per lab, SOP if available then lexicographically first original contribution ID; one fixed selection for all matrices/analytes (not optimized on outcomes).
- Numeric positivity/finite checks, duplicate check, exact 4×4 panel complete-case filtering without imputation. No duplicate rows or invalid selected values. Selected 543 rows; one lab lacked a cell under literal protocol matching and was excluded. Retained 528 observations (33 × 16; 21 SOP, 12 OTHER) including 71 source-flagged multi-point observations. No outlier removal.
- [SCHEMA_GATE.md](SCHEMA_GATE.md) documents acquisition and inconsistency. [qc.csv](qc.csv) records every cohort count; [eda.csv](eda.csv) gives median/Q1/Q3/IQR concentrations across labs for each matrix × analyte. Source already averaged technical replicates; they are not treated as independent labs.

## Analytical design

For each focal lab, target analyte and held-out plasma matrix:

1. Compute peer medians of concentrations using all **other labs**, excluding the focal lab.
2. In SRM1950 only, calculate log₂(focal / peer median) for the **other three** ceramides. Median of these three ratios on the log₂ scale is the estimated shared lab offset.
3. Divide focal held-out target concentration by 2 raised to this offset. The target SRM value and any test material values are excluded from calculation.
4. Compare absolute log₂ deviation before/after with the other-lab median for that same held-out matrix and target. Same-target SRM correction is a positive-control comparator, not the main hypothesis.
5. Average paired before-minus-after differences over 12 cells per lab then across labs equally. The three test matrices are separate materials not seen by the correction and all four analytes are each held out in turn. Lab-level bootstrap (2,000 draws, fixed seed 20261231) provides a conditional descriptive 95% resampling interval for fixed predictions; shared reference estimation is not represented. No formal p-values or multiplicity claims (only one primary contrast, all strata descriptive).

## Results and robustness

| Evaluation | Labs | Mean improvement (absolute log₂ deviation units) | Conditional 95% resampling interval |
|---|---:|---:|---:|
| Primary multi-point | 33 | +0.1036 | [0.0102, 0.2334] |
| SOP only, peer medians recomputed | 21 | +0.1448 | [0.0089, 0.3356] |
| OTHER only, peer medians recomputed | 12 | +0.0224 | [-0.0305, 0.0837] |
| Single-point | 33 | +0.0353 | [-0.0905, 0.1968] |
| Exploratory modal protocol labels | 34 | +0.0992 | [0.0108, 0.2188] |

All 12 held-out material × analyte mean contrasts were positive; matrix-level effects hTAG +0.0681, DB +0.1256 and YAA +0.1173. Despite aggregate benefit, 15 labs worsened and the median lab improvement was near zero. Leaving one lab's endpoint out yielded mean differences +0.0552 to +0.1128; exploratory re-fit of all peer medians after deleting each lab gave +0.0565 to +0.1129. This suggests benefit was heterogeneous and concentrated in some high-disagreement contributors. Single-point and OTHER-only estimates were weaker, with intervals spanning zero. Exploratory modal label handling included all 34 labs without changing the primary. Same-target recalibration remained superior on average.

**Output tables:** [summary.json](summary.json), [matrix_target.csv](matrix_target.csv), [matrix_summary.csv](matrix_summary.csv), [sensitivity.csv](sensitivity.csv), [refit_sensitivity.csv](refit_sensitivity.csv), [eda.csv](eda.csv), [qc.csv](qc.csv). Numeric precision is retained in outputs.

## Reproduce

Python 3.12.16, pinned pandas, NumPy, Matplotlib, openpyxl (exact versions in [requirements.txt](requirements.txt)). From this project directory:

```bash
python -m venv .venv
source .venv/bin/activate  # Windows: .venv\Scripts\activate
pip install -r requirements.txt
sha256sum -c pre_data.sha256
python acquire.py
python -m unittest -v test_analysis
python analysis.py
```

[acquire.py](acquire.py) retrieves the open publisher sheets into an ignored data directory, records fingerprints. Compare new provenance hashes to the committed record; acquisition dates will differ, changed upstream data need review. [analysis.py](analysis.py) validates schema and hash, computes QC, effect sizes, conditional uncertainty, descriptive sensitivity, and generates both figures. [test_analysis.py](test_analysis.py) checks idealized common scaling, target withholding, held-out material independence, peer-lab exclusion and invalid panel protection using synthetic unit-test fixtures only. Actual research results come solely from the real publisher workbook. [tests.log](tests.log), [run.log](run.log), [reproducibility.log](reproducibility.log) record execution and deterministic rerun. No source data are vendored.

## Limitations and next steps

A consensus is not a certified concentration, the estimated reduction is not absolute accuracy, and the correction cannot be recommended for patient testing. Technical effects may be lipid-, matrix-, instrument- or protocol-specific. Complete-case selection, shared standards and correlated errors can bias estimates; the fixed trial is not a representative sample of labs. Only four closely related species and three fixed pooled matrices are tested. No external laboratory or independent population replication; bootstrap intervals condition on predictions and do not establish statistical significance. The screen did not find this specific empirical comparison, but cannot exclude all prior work. Next: preregister prospectively, consult lipidomics method experts, replicate on an independent blinded multi-lab dataset with additional species and certified concentrations, and test failure boundaries. AI assisted research design, code and manuscript drafting; human authors must independently verify data rights, claims, code and journal disclosures before submission (AI is not an author).

## References

1. Torta F, Hoffmann N, Burla B, et al. Concordant inter-laboratory derived concentrations of ceramides in human plasma reference materials via authentic standards. *Nat Commun* 2024;15:8562. https://doi.org/10.1038/s41467-024-52087-x.
2. Triebl et al. Inter-laboratory lipidomics harmonization using reference samples. [PMID 31732502](https://pubmed.ncbi.nlm.nih.gov/31732502/).
3. Drotleff et al. Reference-based response factors in lipid analysis. [PMID 31561798](https://pubmed.ncbi.nlm.nih.gov/31561798/); https://doi.org/10.1016/j.aca.2019.08.030.
4. Idkowiak J, Dehairs J. Best practices and tools in R and Python for statistical processing and visualization of lipidomics and metabolomics data. https://doi.org/10.1038/s41467-025-63751-1.
5. [Detailed novelty search evidence and additional references](NOVELTY.md).
