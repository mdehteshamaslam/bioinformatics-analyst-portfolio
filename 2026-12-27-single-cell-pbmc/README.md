# Single-cell RNA-seq: immune composition of PBMC3k

**Portfolio project 02 · Mohd Ehtesham · 27 December 2026**

## Scientific question

How well can an unsupervised, sparse single-cell RNA-seq workflow recover broad immune lineages in a healthy-donor blood specimen, and which inferred populations remain stable when quality-control or graph-neighborhood parameters change?

**Key result:** 2,638 of 2,700 Cell Ranger-called cells passed QC (97.7%). Eight Louvain clusters were identified; marker evidence supported provisional lineage labels for 2,309 cells (87.5%). One cluster of 329 cells had competing T/NK signals and was deliberately left unresolved. Broad composition was relatively stable across two sensitivity analyses, but the rare dendritic-like cluster disappeared as a distinct label when graph neighborhoods widened.

![QC, PCA, putative immune populations and sensitivity analysis](overview.png)

[Interactive HTML report](report.html) (download and open locally; no hosting or internet required). It includes a searchable, cluster-filterable descriptive marker table and both plots.

## Career relevance

Single-cell expression analysis, reproducible clustering, quality checks and biological interpretation are relevant to modern computational biology. On 27 December 2026 a search identified:

- [Persistent Systems, Senior Bioinformatics Scientist, Pune](https://in.linkedin.com/jobs/view/senior-bioinformatics-scientist-at-persistent-systems-4495782197): describes single-cell/single-nucleus RNA-seq and Python/R workflow experience (search listing crawled today).
- [IIT Delhi, Project Research Scientist-I advertisement](https://ird.iitd.ac.in/api/uploadsProjectPositions/project_position_1780658655434_n2acbn4.pdf): lists single-cell RNA-seq, pipeline development, Python/R and omics research.
- [IISER Kolkata, 2026 JRF advertisement](https://www.iiserkol.ac.in/web/assets/advertisements/1793899015_adv_sumit.santara_jrf_2026.pdf): names RNA-seq/scRNA-seq analysis, downstream QC and visualization in Python/R.

These postings show concrete skill relevance, not quantitative market demand, senior-role eligibility, or confirmation that applications remain open. This project is a smaller, reproducible analyst-level demonstration, not a clinical analysis.

## Source and licensing

| Detail | Value |
|---|---|
| Dataset | [10x Genomics — 3k PBMCs from a Healthy Donor](https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0) |
| Dataset identifier | pbmc3k, Cell Ranger 1.1.0 |
| Source publication date | 26 May 2016 |
| Specimen / assay | Human peripheral blood mononuclear cells, one healthy donor; 3′ single-cell gene expression |
| Genome reference | hg19, supplied feature identifiers (legacy Ensembl annotation) |
| Data file | [Filtered gene–barcode matrix archive](https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz) |
| Retrieval | 27 December 2026 |
| SHA-256 | 847d6ebd9a1ec9a768f2be7e40ca42cbfe75ebeb6d76a4c24167041699dc28b5 |
| License | 10x Genomics dataset page identifies [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); original provider credited here. Derived outputs were created by processing, filtering, annotating and summarizing original counts. |
| Stewardship | Public benchmark; no identifiable records, sequence reads, barcodes, sample-level metadata or original count matrix uploaded. Archive retrieved on demand. |

The original source is a count matrix filtered by Cell Ranger; the study does not redo read alignment, UMI deduplication, raw-droplet cell calling, or validate donor metadata. A related platform paper is Zheng et al., 2017, [PMID 28091601](https://pubmed.ncbi.nlm.nih.gov/28091601/) ([DOI](https://doi.org/10.1038/ncomms14049)).

## Data schema

Inside the archive, under filtered_gene_bc_matrices/hg19:

| Member | Schema and meaning |
|---|---|
| matrix.mtx | Matrix Market sparse matrix, gene rows × cell columns; positive entries are integer unique molecular identifier (UMI) counts; implicit zeros are valid count zeros, not missing data. Transposed to cells × features in Python. |
| genes.tsv | Ensembl gene ID and gene symbol, 32,738 rows; stable gene IDs are unique (95 repeat symbols, not duplicate IDs). |
| barcodes.tsv | Cell Ranger-called barcode key, 2,700 unique entries; alignment is by matrix row/column order as supplied by 10x; identifiers are not exported. |

## Workflow and preprocessing audit

1. **Acquisition and integrity:** Download pinned archive, verify SHA-256, read only named archive members. Validate shape, unique Ensembl IDs, barcode uniqueness, nonmissing feature/barcode metadata, finite nonnegative integer-valued counts. Consolidate duplicate sparse indices and remove explicit zeros. Missing metadata or invalid counts terminate execution; zeros are retained as measurements.
2. **Cell QC:** For each cell compute UMI total, number of nonzero genes, and mitochondrial UMI fraction (gene symbols beginning MT-). Main filter: at least 500 UMIs, 200–2,500 detected genes, and at most 5% mitochondrial UMIs. These are heuristic thresholds for this benchmark, not general universal cutoffs; upper genes threshold is only a crude doublet flag. The raw median was 2,197 UMIs, 817 detected genes and 2.03% mitochondrial UMIs.
3. **Feature QC:** After cell filtering, retain features expressed in at least 3 cells. Keep stable IDs rather than merging repeated symbols; ambiguous symbols are not eligible as panel markers.
4. **Normalization:** Size factors are based on all original gene counts before feature filtering. Scale to 10,000 counts per cell, then transform with natural log(1 + scaled count). No imputation or synthetic data is used.
5. **Feature selection:** Calculate log variance-to-mean ratios on normalized log expression. Exclude MT- and genes matching RPS followed by a digit or RPL followed by a digit from the embedding (not from library-size totals). Standardize log dispersion within 20 mean-expression quantile bins, choose 1,500 highest standardized dispersion features. Center/scale features, clip to ±10 SD and compute 30 randomized PCA components with seed 42.
6. **Graph clustering:** Build a weighted 20-nearest-neighbor graph in 30-dimensional PCA space (Euclidean distance; edge weights exp(−(distance / farthest included neighbor distance)^2); symmetrize by maximum edge weight). Use NetworkX Louvain modularity communities with resolution 1.0 and seed 42. IDs are ordered by descending cluster size and are not biological entities.
7. **Annotation:** See the panel rubric below. For each cluster, calculate the average cell-standardized log expression of genes in each panel. Require at least two available unambiguous markers per panel; accept the top panel if its score is ≥0.25, margin over runner-up ≥0.15, and at least two panel genes are detected in ≥20% of cluster cells. Otherwise label Unresolved. Scores are heuristic relative expression values, not probabilities or validation against a reference.
8. **Descriptive contrasts:** Cluster versus rest, rank positive markers by detection-fraction difference × positive log2 ratio of arithmetic CP10k means (pseudocount 0.1). Require detection in ≥20% of the cluster, positive ratio and higher detection prevalence; exclude mitochondrial/ribosomal features per exact regex above. Report top 15 per cluster. These are post-clustering descriptive contrasts, not statistically independent tests.
9. **Sensitivity:** Widen graph neighborhoods from 20 to 30 on unchanged QC/embedding; relax QC to ≤3,000 genes and ≤10% mitochondrial fraction, refit all preprocessing and graph clustering. Compare composition on each retained set, adjusted Rand index (ARI) of partitions and label agreement on the same cells. Relaxed QC is compared only on the 2,638 shared cells for agreement/ARI.

| Processing stage | Count |
|---|---:|
| Original Cell Ranger-called cells | 2,700 |
| Original features | 32,738 |
| Nonzero count entries | 2,286,884 |
| Fewer than 200 genes / fewer than 500 UMIs | 0 / 0 |
| Greater than 2,500 genes | 5 |
| Greater than 5% mitochondrial fraction | 57 |
| Excluded by one or more main filters | 62 |
| Cells retained | 2,638 |
| Features detected in ≥3 retained cells | 13,656 |
| Highly variable embedding features | 1,500 |
| Main graph clusters | 8 |

## Annotation evidence

Candidate broad lineages use well-established marker patterns (see [Scanpy PBMC tutorial marker examples](https://scanpy.readthedocs.io/en/latest/how-to/plotting-with-marsilea.html) and [single-cell best-practices annotation guidance](https://www.sc-best-practices.org/cellular-structure/annotation/)); the code uses expanded, deliberately broad multi-gene panels. Actual available markers:

| Lineage | Retained panel |
|---|---|
| T cells | CD3D, CD3E, CD2, LCK |
| B cells | MS4A1, CD79A, CD79B, CD19, BANK1 |
| NK cells | GNLY, NKG7, KLRD1, PRF1, NCR1 |
| Monocytes | LST1, LYZ, TYROBP, CTSS, FCN1, MS4A7 |
| Dendritic-like | FCER1A, CD1C, CLEC10A, CD1E |
| Platelet-like | PPBP, PF4, NRGN, RGS18 |

TRBC1/TRBC2 were initially included in the T panel but not available as unique retained symbols in this legacy reference. All decisions are reproducible in the code. Dots show detection proportion (size) and average per-cell standardized log expression (color; clipped to ±1.5 for readability).

![Evidence of marker expression and detection by cluster](marker_evidence.png)

## Executed results

| Putative lineage | Cells | Share of QC-retained cells |
|---|---:|---:|
| T cells | 1,128 | 42.76% |
| Monocytes | 655 | 24.83% |
| B cells | 341 | 12.93% |
| Unresolved | 329 | 12.47% |
| NK cells | 154 | 5.84% |
| Dendritic-like | 31 | 1.18% |
| Platelet-like | 0 | 0.00% |

The strongest marker patterns were consistent with broad biological categories: C1 CD3D detected in 86.7% of cells vs 31.7% of the rest; C3 CD79A 93.3% vs 4.3%; C6 GNLY 96.1% vs 13.2%; C8 FCER1A 90.3% vs 1.0%. C4 had both T and NK panel evidence (margin 0.042), with CCL5 and GZMK among its descriptive markers; it may contain cytotoxic T/NK-like substructure, but was not assigned a definitive cell type. No platelet-like cluster met the rubric; rare cells may be merged or lost, so a zero assigned count does not establish biological absence. PCA axes explain 2.85% and 1.96% of variance of selected scaled features; this two-dimensional plot is only a projection of the 30-component graph.

### Robustness audit

| Variant | Retained cells | Graph clusters | ARI vs main* | Putative-label agreement* |
|---|---:|---:|---:|---:|
| Main | 2,638 | 8 | 1 | 100% |
| 30-neighbor graph | 2,638 | 7 | 0.942 | 97.73% |
| Relaxed QC | 2,692 | 8 | 0.909 | 97.76% |

*ARI and label agreement are computed on cells common with the main analysis. ARI is partition-ID invariant, 1 means identical groupings (adjusted for chance); it is not ground-truth accuracy. Agreement includes Unresolved labels.

The T-cell fraction was 42.76–43.52% and monocyte fraction 24.70–26.00% across variants. The 31-cell dendritic-like group was fragile: the wider-neighborhood analysis did not recover a separately labeled group. This is the key analytical takeaway: broad composition was stable under the tested parameters but rare population resolution was sensitive.

## Results and data dictionary

- [cluster_summary.csv](cluster_summary.csv): cluster ID, cells, percent of main retained cells, provisional label, best/runner-up marker panel, score and separation margin, number of supporting markers, median UMIs, median detected genes and median mitochondrial UMI %.
- [marker_panel_evidence.csv](marker_panel_evidence.csv): cluster, panel and gene; mean normalized log1p expression, fraction of cells with nonzero count, mean standardized log expression.
- [top_cluster_markers.csv](top_cluster_markers.csv): cluster; stable Ensembl ID / display symbol; mean counts per 10,000 in cluster/rest; log2 ratio with 0.1 pseudocount; detection fractions; prevalence difference and descriptive ranking score. Fifteen maximum per cluster.
- [composition_sensitivity.csv](composition_sensitivity.csv): variant, provisional lineage, number and percent of cells in variant retained population (including zero categories).
- [summary.json](summary.json): full QC counts, primary lineage counts, available panels, explained variance, and robustness metrics.
- [run.log](run.log): executed summary output. [tests.log](tests.log) records five passing tests.

## Reproduce from scratch

Use Python 3.12.16 and the exact package versions in requirements.txt:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python analysis.py
python -m unittest -v test_analysis.py
```

For Windows, activate using .venv\Scripts\activate. The program fetches ~7.3 MB once, verifies its checksum on every run and writes aggregate tables and plots alongside the source. If the archive changes upstream, review and explicitly update the checksum rather than silently running on different data. Set LOKY_MAX_CPU_COUNT=2 if your runtime cannot report CPU cores. PCA and graph seeds are fixed; numerical packages/hardware may still cause small differences, especially in tied graph edges.

- [analysis.py](analysis.py): executable pipeline and dashboard generation.
- [test_analysis.py](test_analysis.py): sparse normalization, QC boundary checks, deterministic graph partition on synthetic clusters, actual output reconciliation and report artifact checks.
- [requirements.txt](requirements.txt): pinned dependencies.
- [report.html](report.html): standalone interactive report; download and open locally.

## Scientific and technical limitations

One individual, one run, legacy reference and filtered counts. Cell-level observations are not independent donor replicates; there is no valid disease/treatment contrast and no population-level rate estimate. No inferential differential expression or confidence interval is reported, so no p-value correction is applicable. Treating data-defined clusters as independent groups of donors would risk circular inference and pseudoreplication (Squair et al., 2021). The pipeline uses a custom mean-binned dispersion method and Louvain, not a byte-for-byte implementation of Scanpy or Seurat; independent comparison with their workflows is valuable. No empirical doublet model, ambient-RNA correction, cell-cycle regression, batch correction, reference label transfer or expert pathology validation. QC may bias composition, especially fragile, rare or high-RNA cell populations. Marker panels can be nonspecific or express at low counts; unresolved labels are explicit. Further work should apply reference mapping and donor-level replicated data before testing biological differences.

## References

1. 10x Genomics, [PBMC3k (Cell Ranger 1.1.0), 26 May 2016](https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0), CC BY 4.0.
2. Zheng GXY et al., *Massively parallel digital transcriptional profiling of single cells*. Nature Communications 8, 14049 (2017). [DOI 10.1038/ncomms14049](https://doi.org/10.1038/ncomms14049).
3. [Scanpy PBMC3k preprocessing and clustering tutorial](https://scanpy-tutorials.readthedocs.io/en/latest/pbmc3k.html) and [PBMC marker examples](https://scanpy.readthedocs.io/en/latest/how-to/plotting-with-marsilea.html). Method inspiration; the code here is independently written.
4. [Single-cell best practices: annotation](https://www.sc-best-practices.org/cellular-structure/annotation/).
5. Blondel VD et al., *Fast unfolding of communities in large networks*. J Stat Mech (2008), P10008. [DOI 10.1088/1742-5468/2008/10/P10008](https://doi.org/10.1088/1742-5468/2008/10/P10008).
6. Squair JW et al., *Confronting false discoveries in single-cell differential expression*. Nature Communications 12, 5692 (2021). [DOI 10.1038/s41467-021-25960-2](https://doi.org/10.1038/s41467-021-25960-2).
