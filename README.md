# Bioinformatics Analyst Portfolio

**Mohd Ehtesham** · Reproducible bioinformatics analyst projects

Independent analyses of publicly accessible research data, with a transparent scientific question, verified inputs, QC, code, statistical interpretation and documented limitations. Research only; no clinical advice or unvalidated diagnostic claims.

| Project | Data | Method |
|---|---|---|
| [01 · Breast cancer transcriptomics](2026-12-26-breast-cancer-transcriptomics/) | NCBI GEO GSE42568 / GPL570 | Microarray QC, gene annotation, Welch tests, BH correction, PCA and sensitivity analysis |
| [02 · Single-cell immune composition](2026-12-27-single-cell-pbmc/) | 10x Genomics PBMC3k | Sparse QC, PCA, Louvain clustering, marker annotation and robustness |
| [03 · ClinVar cross-build classification-aware linkage audit](2026-12-28-clinvar-cross-build-audit/) | NCBI ClinVar 2026-12-15 GRCh37/GRCh38 VCFs | Variant identity QC, exposure/recovery, chromosome sensitivity and independent implementation |
| [04 · Multi-biopsy breast cancer molecular co-detection](2026-12-29-breast-multibiopsy-codetection/) | cBioPortal MSK 2018 and MBCproject | Nominal coverage QC, patient/specimen resolution, exact binomial tests and independent validation |
| [05 · Proteome tissue-panel robustness](2026-12-30-proteome-tissue-panel-robustness/) | Wang PXD010154 and MannLab/HPA PXD074522 | Matched tissue coverage QC, comparator-omission benchmark, cross-atlas verification and sensitivity |
| [06 · Ceramide cross-analyte calibration](2026-12-31-ceramide-cross-analyte-calibration/) | Torta et al. 2024 human plasma ring trial | Interlaboratory QC, held-target/held-lab reference transfer, paired log-error, robustness and novelty screen |
| [07 · Same-target drug response discordance transfer](2027-01-01-drug-response-discordance-transfer/) | Sanger GDSC1/GDSC2 release 8.4 | Paired assay harmonization, lineage-relative ranks, matched control contrasts, conditional bootstrap and sensitivity analysis |
| [08 · Exercise pathway reserve-signal transfer](2027-01-02-exercise-pathway-reserve-validation/) | NCBI GEO GSE28422 and GSE59088; WikiPathways | Cross-platform annotation, disjoint discovery-driver exclusion, paired ranks, external control comparison and sensitivity analysis |

Projects 01–02 are portfolio/replication baselines. Projects 03–08 are provisionally novelty-screened research benchmarks, not a claim of journal acceptance.

Each dated project has setup and data retrieval instructions in its README. Raw datasets are excluded unless redistribution is explicitly permitted.
