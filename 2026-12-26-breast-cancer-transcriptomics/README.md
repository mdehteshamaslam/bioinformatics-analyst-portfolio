# Breast cancer transcriptomics | GSE42568

**Portfolio project 01 · Mohd Ehtesham · 26 December 2026**

## Executive summary

**Research question:** Which genes show differences in normalized expression between primary breast cancer biopsies and normal breast tissue in a public microarray cohort, and how stable are the large effects under simple sensitivity checks?

The analysis identified **2,399 screened genes** (1,111 higher and 1,288 lower in tumor) from 20,824 tested Entrez gene IDs, using BH-adjusted p ≤ 0.05 and an absolute difference of at least 1 on the log2 scale. COL10A1 was the top-ranked gene by adjusted p-value. This is exploratory association, not a biomarker-validation or diagnostic study.

![QC, PCA, differential expression and selected effect estimates](analysis_overview.png)

**Interactive report:** [report.html](report.html) — download and open locally to search the top 200 screened genes by symbol or Entrez ID and direction. Internet is not needed to view the report. The complete result table is available at [differential_expression.csv](differential_expression.csv).

## Why this project is relevant

Amgen's Bioinformatics Scientist posting, requisition **R-245703**, Hyderabad, India, describes work building reproducible omics pipelines for transcriptomics, biomarker analysis, translational research and clinical development. This project demonstrates analogous data acquisition, annotation, QC, statistical inference, reproducibility and scientific communication skills at analyst portfolio scale. The posting is evidence of relevant skills, not a hiring guarantee or a claim that the vacancy remains open on the date of analysis. [Amgen role description](https://amgen.wd1.myworkdayjobs.com/en-US/Careers/job/Bioinformatics-Scientist_R-245703) (search listing checked 26 December 2026).

## Data provenance and stewardship

| Item | Value |
|---|---|
| Repository | NCBI Gene Expression Omnibus (GEO) |
| Accession | [GSE42568](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42568) |
| Study | Breast Cancer Gene Expression Analysis |
| Organism / assay | Homo sapiens; Affymetrix Human Genome U133 Plus 2.0 expression array, [GPL570](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570) |
| Cohort | 104 pre-treatment breast cancer biopsies; 17 normal breast biopsies |
| Input | Submitter's GC-RMA normalized expression series matrix; GEO annotation file |
| Access | Public, no controlled-access records used. Retrieved 26 Dec 2026. |
| Data use | [GEO disclaimer](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html): public archive access is not blanket permission to redistribute every submission. No dataset-specific license was confirmed. The raw matrix and annotation are not redistributed here; only derived gene-level statistics, anonymous plots and original code are included. Review rights before broader redistribution. |
| Linked publication | Clarke et al., *Carcinogenesis* 34 (2013), 2300–2308. [PMID 23740839](https://pubmed.ncbi.nlm.nih.gov/23740839/), DOI [10.1093/carcin/bgt208](https://doi.org/10.1093/carcin/bgt208) |

Input files are downloaded from the original GEO FTP HTTPS service and verified against exact SHA-256 hashes:
 
| Input | Download URL | SHA-256 |
|---|---|---|
| Series matrix | [GSE42568_series_matrix.txt.gz](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE42nnn/GSE42568/matrix/GSE42568_series_matrix.txt.gz) | 43b93f72f1d81838dcd2a5b6ccc3bc1875e46230dad0d7346236773a99e32b76 |
| Platform annotation | [GPL570.annot.gz](https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz) | d7cd44352127b1e34f3a720ebea86093ef255a38f1612a85a2962b71bde8f394 |

The parser reads only accession, tissue source and processing fields, plus expression and the necessary gene annotation columns. It does not use or publish age, survival, clinical characteristics, sample identifiers, individual expression values, or raw CEL files.

## Workflow and cleaning audit

1. Download and checksum both inputs. Read the matrix after the GEO table marker; align labels by sample accession (not positional assumptions).
2. Confirm sample and probe identifiers are unique, group counts are 104 and 17, and the submitter reports GC-RMA. Inspect expression range (2.313–16.047 log2) and non-finite values. The [Bioconductor GC-RMA manual](https://bioconductor.org/packages/devel/bioc/manuals/gcrma/man/gcrma.pdf) describes output on log2 scale; therefore do **not** log-transform again or normalize again.
3. Coerce expression to numeric and exclude a probe if any sample is non-finite; no such probes occurred, so no imputation was needed.
4. Match GPL570 probe identifiers; exclude Affymetrix control probes and absent or multi-gene Entrez mappings. Gene symbols are display labels only; numeric Entrez Gene ID is the grouping key. If nonempty single-symbol labels disagree within an ID, use a blank symbol rather than selecting one arbitrarily.
5. Summarize all eligible probes per gene/sample by median log2 expression. This avoids selecting probes by their association with the tissue label, but can obscure isoform-specific signals.
6. Exclude genes with essentially zero within-group standard error from statistical testing (threshold: squared SE ≤ 1e-14). Retain all specimens, without post-hoc exclusion by PCA.
7. Analyze, compare and save aggregate outputs.

| QC stage | Count |
|---|---:|
| Input probe sets | 54,675 |
| Samples | 121 |
| Missing / nonfinite expression cells | 0 |
| Incomplete probe sets excluded | 0 |
| Controls / unmapped or ambiguous probe sets excluded | 11,781 |
| Probe sets retained | 42,894 |
| Entrez gene IDs after median collapse | 20,848 |
| Untestable genes excluded | 24 |
| Gene IDs tested | 20,824 |

## Methods

- **QC and EDA:** Plot each group's median and interquartile band of within-sample expression percentiles. Unsupervised PCA on the 1,000 genes with highest sample variance (centered, not scaled; no labels used to choose genes) summarizes separation and heterogeneity. PCA is not a classifier.
- **Differential expression:** Two-sided Welch t-test on gene-level log2 profiles; unequal group sizes and variances are allowed. Effect = mean tumor log2 expression − mean normal log2 expression. An effect of +1 corresponds to a 2-fold ratio of geometric means on the expression scale, not an absolute RNA molecule count. Confidence intervals use the Welch-Satterthwaite degrees of freedom, and are pointwise, not multiplicity-adjusted.
- **Multiple testing:** Benjamini–Hochberg correction across all 20,824 eligible gene-level Welch p-values. The exploratory screen combines BH q ≤ 0.05 and |log2 fold change| ≥ 1. This does not establish an independently validated biomarker list.
- **Sensitivity:** Mann–Whitney U tests, asymptotic with ties correction, independently BH-adjusted across all tested genes, assess whether rank differences are supported. This is not an exact replication or the same null hypothesis as Welch. Recalculate the mean contrast 17 times, leaving one normal sample out at a time; report minimum absolute effect across these iterations. This is an effect robustness check only, not a new significance test.

## Actual results (executed analysis)

| Result | Value |
|---|---:|
| BH q ≤ 0.05 (before effect filter) | 7,633 |
| Combined screening criteria | 2,399 |
| Higher in tumor | 1,111 |
| Lower in tumor | 1,288 |
| Screened genes also rank-test q ≤ 0.05 | 2,378 (99.1%) |
| Screened genes retaining absolute log2 effect ≥ 1 after every normal leave-one-out iteration | 2,142 (89.3%) |
| PC1 variance explained | 27.44% |
| PC2 variance explained | 11.63% |

Selected examples ranked within their direction:

| Gene | Entrez ID | Tumor − normal log2 difference | Welch BH q |
|---|---:|---:|---:|
| COL10A1 | 1300 | +3.577 | 6.22e−31 |
| NECTIN4 | 81607 | +1.865 | 3.61e−26 |
| FBXL16 | 146330 | +1.531 | 4.85e−22 |
| CSTA | 1475 | −2.379 | 3.44e−15 |
| SPG20 | 23111 | −1.168 | 6.88e−13 |
| CCNG1 | 900 | −1.426 | 9.93e−12 |

Interpretation: similar group-level expression distributions are consistent with the supplied normalization. PCA shows a separation along PC1 for many specimens, with several normal samples closer to the tumor cluster. The difference screen identifies substantial transcriptional variation across tissue groups. Almost all hits are supported by the rank-based sensitivity check; roughly 11% fall below the magnitude threshold when one normal sample is removed. The top results are **hypothesis-generating associations**; neither statistical significance nor sensitivity checks establish clinical utility or causal mechanisms.

See [summary.json](summary.json), [top_50.csv](top_50.csv), and [full results](differential_expression.csv).

## Data dictionary

Input fields used:

| Field | Definition |
|---|---|
| ID_REF | Affymetrix probe-set identifier |
| GSM accession | GEO sample key; used for internal alignment only |
| source_name_ch1 | Tissue source, mapped to tumor / normal |
| data_processing | Documentation of GC-RMA preprocessing |
| Matrix values | Submitter-normalized log2 expression intensities |
| Gene ID | NCBI Entrez identifier(s), single numeric mappings retained |
| Gene symbol | Platform gene display symbol |

Output columns (one row per tested gene):

| Column | Definition |
|---|---|
| gene_id / gene_symbol | Entrez identifier / consensus display symbol |
| probe_count | Number of eligible probes summarized |
| tumor_mean_log2 / normal_mean_log2 | Mean gene-level log2 expression per group |
| log2_fold_change | Tumor minus normal mean on log2 scale |
| ci95_low / ci95_high | Pointwise Welch 95% confidence interval |
| welch_t / welch_df | Welch statistic and approximate degrees of freedom |
| p_value / bh_q | Raw two-sided Welch p and BH-adjusted q |
| mann_whitney_q | BH-adjusted two-sided rank-test p |
| min_abs_loo_log2fc | Lowest absolute effect across 17 leave-one-normal-out contrasts |
| screen | Higher in tumor, lower in tumor, or not passing screen; requires both thresholds |

## Reproduce

Python 3.12 was used. Run from this dated project directory:

```bash
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
python analysis.py
python -m unittest -v test_analysis.py
```

The script creates data/ as required and writes aggregate outputs alongside the code. The first run downloads about 30 MB of archived data; subsequent runs reuse files after checking hashes. No credentials are needed. If upstream data change, the script fails rather than silently analyzing a revision. Review source changes before updating expected hashes. Open report.html in a browser after running.

- [analysis.py](analysis.py): acquisition, validation, preprocessing, statistics, plots and HTML.
- [test_analysis.py](test_analysis.py): synthetic contrast validation against SciPy plus real-output consistency tests.
- [requirements.txt](requirements.txt): exact analysis package versions.
- [run.log](run.log) and [tests.log](tests.log): recorded execution and tests.
- [analysis overview](analysis_overview.png): plots with explicit units and group labels.

## Limitations

Single retrospective cohort, unequal group count (only 17 normal), bulk tissue mixtures, potential unmeasured batch, age, subtype and composition confounding. The unpaired test treats specimens as independent; pairing and batch metadata were not modeled. No demographic adjustment or early-stage stratification is attempted. Microarray GC-RMA processing was inherited, so raw-array QC and independently reprocessing CEL files were out of scope. Platform mappings may be dated and median probe collapse can hide transcript-specific effects. Welch inference relies on approximate normality/independence; the rank-test and leave-one-out checks interrogate sensitivity but are not external validation. The screen is observational and exploratory; no causal, prognostic, molecular target or clinical diagnostic claim is made. Future analyst work: validate on a separate cohort with sample-level covariates, modern annotation, and a prespecified model (e.g. limma).

## References

1. NCBI GEO GSE42568 and platform GPL570 (linked above).
2. Clarke C, Madden SF, Doolan P, et al. Correlating transcriptional networks to breast cancer survival: a large-scale coexpression analysis. *Carcinogenesis*. 2013;34(10):2300–2308. DOI: 10.1093/carcin/bgt208.
3. Welch BL. The generalization of Student's problem when several different population variances are involved. *Biometrika*. 1947;34:28–35. DOI: 10.1093/biomet/34.1-2.28.
4. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. *JRSS B*. 1995;57:289–300. DOI: 10.1111/j.2517-6161.1995.tb02031.x.
5. [GC-RMA Bioconductor documentation](https://bioconductor.org/packages/devel/bioc/manuals/gcrma/man/gcrma.pdf); [SciPy Welch t-test](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.ttest_ind.html), [FDR correction](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.false_discovery_control.html), [Mann–Whitney test](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.mannwhitneyu.html).
