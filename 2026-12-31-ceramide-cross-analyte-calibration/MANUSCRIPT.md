# Cross-analyte reference-panel transfer improves mean but not universal interlaboratory agreement in a human plasma ceramide ring trial

**Research brief, 31 December 2026.** Draft for expert review; not submitted, accepted, or established as novel by peer review. AI-assisted analysis and writing, no AI authorship.

## Abstract

**Background.** Lipidomics harmonization via shared pooled reference samples usually requires the target analyte's own measured concentration. We tested whether a common scale offset estimated from other analytes transfers when target reference information is withheld.

**Methods.** We reanalyzed public, already quantified concentrations from a 2024 interlaboratory trial of four plasma ceramides [1]. One contribution per lab was selected without concentration-based optimization. Three separately pooled materials were withheld from correction estimation. Each target was withheld in turn; each focal lab's scaling factor was a median log₂ ratio of its three other ceramides in SRM1950 relative to other-lab medians. The prespecified endpoint was the equally lab-weighted difference of unadjusted minus adjusted absolute log₂ deviations from other-lab medians in the three test matrices. Comparisons were paired; 2,000 lab-level conditional bootstrap resamples summarized dispersion.

**Results.** Thirty-three labs contributed 396 paired held-out cells. Mean absolute log₂ deviation changed from 0.2633 to 0.1596, a 39.4% decrease; the mean paired improvement was +0.1036 (conditional 95% resampling interval 0.0102–0.2334). Eighteen laboratories improved and 15 worsened; median lab effect was +0.0053. Same-target calibration yielded lower error (0.0890). The direction of mean improvement was consistent across the three matrices, but the OTHER-only and single-point sensitivities were smaller and intervals crossed zero.

**Conclusion.** Cross-analyte transfer may partly reduce average disagreement in this fixed ring trial when a target reference value is withheld, but effects were uneven and weaker than direct target reference correction. Results support further technical investigation, not clinical use or a claim of measurement accuracy.

## Introduction

Targeted mass spectrometry relies on consistent quantitation across instruments and laboratories. Shared references can help align methods [2], whereas species-dependent response factors and suitable standards remain important [3]. Torta and colleagues used authentic standards and quantified lipid concentrations from an interlaboratory ring trial spanning SRM1950 and three additional pooled plasma materials [1]. They demonstrated same-ceramide recalibration using SRM1950. Such a direct normalization requires a measured target reference concentration. Broad median normalization is already a well-described strategy [4].

The incremental research gap addressed here is whether the information from a small panel of other, chemically related analytes can estimate a transferable laboratory-scale offset when the target reference term is not supplied. The prespecified falsifiable prediction was lower mean target absolute log-deviation on matrices excluded from factor estimation. Six distinct prior-art search modes identified closely related same-analyte recalibration and standard selection methods, but not this precise retrospective held-target comparison in the source trial ([NOVELTY.md](NOVELTY.md)); the search is nonexhaustive. This study does not claim a new normalization algorithm.

## Methods

### Source and ethics

Public Supplementary Dataset 1 of Torta et al. [1], obtained 31 December 2026 (see [provenance](provenance.json) and [license](DATA_LICENSE.md)). Study data relate to pooled plasma materials and anonymized lab contributions, not identifiable individual participants. Four ceramides share the sphingoid base 18:1;O2 and differ in acyl chain (16:0, 18:0, 24:0, 24:1). Matrices were SRM1950 (reference) and hTAG, DB, YAA (test). No new biological specimens or patient outcomes collected; no clinical advice. Quantified source values were already averaged at contribution level.

### Study design and cleaning

The [protocol](PROTOCOL.md) was fixed and fingerprinted before analysis data download. Both concentration sheets contained 624 rows, 39 contributions, 34 lab numbers. One contribution per lab chosen by SOP preference and lexical contribution-ID tie-break, without concentration values. Nonfinite/nonpositive values considered missing, no imputation. Required complete 4×4 panel, minimum 15 labs. The author's Tukey flags were ignored for filtering. The original labels had two contribution panels with a protocol discrepancy (one cell in each differently labeled); the literal primary selection yielded one incomplete lab excluded. This is disclosed in [schema QC](SCHEMA_GATE.md).

### Outcome and validation

For focal lab l and target i, compute a(l,−i) as median over other analytes j of log₂[y(l,SRM,j)/median of other labs' y(SRM,j)]. For test matrix k, peer benchmark b is median of other labs' original target concentrations y(k,i). Primary per-cell improvement = |log₂(y(l,k,i)/b)| − |log₂(y(l,k,i)/b) − a(l,−i)|. Average over all 12 target×matrix combinations, then average across labs without weighting by protocol or replicates. All test material values are held out of scaling factor and own lab excluded from benchmark; target reference term withheld. Same-target offset is a comparative positive control. No optimization of factors or cutoff on test values.

Validation consists of transfer across three fixed held-out materials and all four target holdouts in the same trial. Secondary analyses display every target × matrix, SOP-only and OTHER-only re-estimation of peer medians, single-point calibration, median lab endpoint, and dropping a lab's fixed endpoint in turn. After observing the label issue, an explicitly exploratory sensitivity used modal protocol by coherent contribution ID, retaining all labs; additionally we recalculated references while omitting each lab. No secondary hypotheses or significance claims. Conditional bootstrap draws 2,000 samples of equally weighted lab endpoint differences with replacement; percentile 95% interval conditional on estimated benchmarks, not modeling dependence from overlapping peer sets or formal independent population inference. Software Python 3.12.16, pandas 2.2.3, NumPy 2.3.5, openpyxl 3.1.5, Matplotlib 3.10.8.

## Results

### Data quality

Selected 543 concentration rows, no duplicated or invalid selected numeric values, one incomplete lab excluded; remaining 528 rows (33 complete panels), 21 SOP and 12 OTHER. Seventy-one flagged outlier cells retained rather than filtering on the outcome. Source panel medians and IQRs are in [eda.csv](eda.csv). Unit-test checks for synthetic common scaling, target exclusion, held-out matrix exclusion, peer median exclusion and invalid values passed; primary concentration-space arithmetic independently agrees with log-space implementation.

### Primary comparison

| Metric | Observed multi-point result |
|---|---:|
| Eligible labs / paired target × matrix cells | 33 / 396 |
| Unadjusted mean absolute log₂ error | 0.263259 |
| Other-analyte adjusted mean absolute log₂ error | 0.159621 |
| Difference (positive favors adjustment) | +0.103637 |
| Conditional percentile interval | 0.010151 to 0.233410 |
| Reduction relative to baseline | 39.37% |
| Labs improved / worsened | 18 / 15 |
| Median lab improvement | +0.005350 |
| Same-target control mean error | 0.088993 |

![Primary results](primary.png)

The positive average supports the specific descriptive hypothesis in the analyzed panel. The uneven lab-level distribution and near-zero median indicate that the average is not a typical universal gain. Same-target control shows the information from the target analyte remains superior when available.

### Sensitivity and validation

All twelve matrix × target mean improvements were positive ([matrix_target.csv](matrix_target.csv)); matrix-level mean improvement hTAG +0.0681, DB +0.1256, YAA +0.1173. SOP-only +0.1448 (n=21), OTHER-only +0.0224 (n=12), single-point +0.0353 (n=33). OTHER-only and single-point conditional intervals included zero. Single-lab deletion of fixed endpoints yielded +0.0552 to +0.1128; exploratory refit after deleting each lab +0.0565 to +0.1129. Modal-label sensitivity restored the one excluded lab and yielded +0.0992 (n=34). These are descriptive robustness analyses, not independent confirmatory tests. All numeric result tables are linked from [README](README.md).

![Matrix and target effect heatmap](matrix_target.png)

## Discussion

A shared multiplicative component of variation is consistent with the observed decrease in average cross-lab discrepancy, but the analysis cannot identify underlying causal error sources. The small median lab effect and poorer single-point and OTHER-only results argue against universal transfer. Same-target normalization outperformed cross-target correction; this is expected if part of the variation is species-specific. The proposed contrast complements the original same-analyte harmonization and surrogate-standard comparisons, asking a different information-availability question. It does not demonstrate that other-analyte correction should replace authentic standards, and it cannot establish improved chemical accuracy.

### Limitations

Peer medians are consensus, not certified truths. Study labs, standards and assay conditions may be correlated; shared reference estimation makes the conditional bootstrap optimistic as a population-inference tool, so there is no formal significance claim. Four close ceramide species and three fixed plasma pools limit generalization. Complete-case filtering, protocol contribution selection, source label discrepancies and retained extreme errors affect effect sizes. No individual-level biological data or outcomes; no disease or clinical inference. No prospective registration or external laboratory dataset. The pre-data record here is local timestamped documentation, not a registered protocol. Novelty evidence is bounded by accessible literature and search coverage.

### Future work and disclosure

An independent blinded interlaboratory trial, broader analyte classes, certified reference concentrations and pre-registered tolerance limits would be needed to establish operational applicability. Prior-art research should be repeated with specialist review and comprehensive citation chasing. All code and aggregate outputs are available in this project. Original workbooks must be retrieved through their provider. AI assisted question development, literature screening, coding, and drafting; human researchers must verify all claims, raw data processing, rights and journal disclosure requirements. No AI authorship and no submission undertaken.

## References

1. Torta F, Hoffmann N, Burla B, et al. Concordant inter-laboratory derived concentrations of ceramides in human plasma reference materials via authentic standards. *Nature Communications* 2024;15:8562. https://doi.org/10.1038/s41467-024-52087-x.
2. Triebl et al. Lipidomics reference material harmonization study. [PMID 31732502](https://pubmed.ncbi.nlm.nih.gov/31732502/) / [PMC6939597](https://pmc.ncbi.nlm.nih.gov/articles/PMC6939597/).
3. Drotleff et al. Lipidomic quantification with species-specific response factors. [PMID 31561798](https://pubmed.ncbi.nlm.nih.gov/31561798/), https://doi.org/10.1016/j.aca.2019.08.030.
4. Idkowiak J, Dehairs J. Best practices and tools in R and Python for statistical processing and visualization of lipidomics and metabolomics data. https://doi.org/10.1038/s41467-025-63751-1.
5. Additional inspected papers/preprints, search strings, identifiers and comparisons: [NOVELTY.md](NOVELTY.md).
