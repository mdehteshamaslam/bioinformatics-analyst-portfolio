# Does exercise pathway direction transfer beyond its discovery drivers?
**Project 08 · 2 January 2027 · Mohd Ehtesham portfolio**  
Independent public-data research benchmark | Python, GEO microarrays, pathway annotation, cross-cohort validation

## Scientific problem
An apparently reproducible pathway signature can be dominated by the very transcripts that defined it. Can the signal transfer using a completely disjoint collection of pathway-member genes? We froze an acute-response discovery panel in one cohort and tested the remaining genes in an independent study with time-matched nonexercise controls. This is a pathway-level stress test, not a diagnostic classifier or standard GSEA replication. A key data-schema finding is that the external contrast combines training and the final exercise bout: it is **not acute-only replication**.

**Finding:** the primary reserve-only transfer estimate was near zero and imprecise. Stronger estimates for the full and driver panels were exploratory benchmarks; they do not establish a statistically tested difference between panel types. We report the inconclusive result, not a positive publication claim.

| Primary result | Value |
|---|---:|
| Common complete gene universe | 17,056 |
| Discovery (paired young trained adults) | 15 (8 male, 7 female) |
| Validation | 6 strength, 6 control, 6 endurance |
| Selected/retained pathways | 24/24 |
| Discovery driver union / reserve union | 331 / 700 distinct genes |
| Driver–reserve direct membership overlap | 0 |
| Reserve strength − control | +0.00355 oriented rank units |
| 95% Welch CI | −0.03073 to +0.03782 |
| Two-sided Welch p | 0.81873 |
| Exact permutation diagnostic | 0.82251 (924 allocations) |

## Design and novelty
The [protocol](PROTOCOL.md) and [six-check novelty evidence matrix](NOVELTY.md) were frozen before analytical acquisition (see [hashes](pre_data.sha256)). The [schema gate](SCHEMA_GATE.md) documents the external baseline clarification before effect computation ([hash](schema_gate.sha256)). Search routes: PubMed, Europe PMC direct, preprints, source/citing literature, code repositories, targeted exact-hypothesis queries. No matching globally disjoint reserve-panel cross-design control test was found in this scoped review; this is a candidate for deeper expert review, not a guaranteed first-ever study. Earlier generic exercise meta-analysis/repeat biopsy directions were rejected. Search outputs [1](europe_pmc_1.json), [2](europe_pmc_2.json), [3](europe_pmc_3.json) are actual Europe PMC response extracts.

## Dataset, methods and pipeline
| Role | Dataset | Study design / assay |
|---|---|---|
| Discovery | [GSE28422](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE28422), GPL570 | Raue et al. Young adults, both sexes; T3 trained baseline to T4 4 h post 36th resistance session. Affymetrix U133 Plus 2.0, MAS5. |
| External comparison | [GSE59088](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE59088), GPL6244 | Vissing & Schjerling: resistance, endurance and control. Pre-training baseline to 5 h after final bout/control; 2.5 h sensitivity. Affymetrix Human Gene 1.0 ST, default Partek RMA-type processing, interpreted logged. |
| Pathways | [WikiPathways human GMT archive](https://data.wikipathways.org/20261210/gmt/) | Entrez IDs, pinned retrieved file, 991 pathways; filename 20261210/header 20261211. |

Source and rights, acquisition date and checksum details: [DATA_LICENSE.md](DATA_LICENSE.md), [provenance.json](provenance.json). Public processed datasets; no raw or participant-level results in this repository.

1. Parse matrix and sample metadata; pair by coded subject and verified time/training/sex. The discovery dataset contained one incomplete young trained pair (excluded, no imputation); total arrays 110, not 112. External group sample labels and published source matched 18 complete triplets. Never pair by row position.
2. Map probes/transcript clusters using GEO platform annotations (single numeric Entrez ID only). Excluded 11,771 discovery and 9,063 validation rows with missing/ambiguous mappings; retain 42,904 and 19,806 respectively. Log2 positive MAS5 data; use validation already-log-scale values. Median-collapse multi-probe genes on log scale. No nonpositive or missing included matrix values; no incomplete collapsed gene values. Intersect 20,848 and 18,992 mapped genes to 17,056.
3. For each participant, paired log2 post−pre gene changes are ranked across the common gene universe, tied average ranks scaled to [−0.5, 0.5]. This emphasizes relative response, not absolute expression shifts; all genes including drivers inform the ranking background, but drivers never directly enter reserve averages.
4. Discovery-only panel selection: mapped size 30–250; absolute mean rank ≥0.035; descending effect with lexical tie break; max 24, Jaccard ≤0.25. Orient each by discovery sign; top third most oriented gene ranks per pathway are drivers. Remove the union of all drivers from every pathway to form reserve sets, retain ≥10 reserve genes per pathway. All 24 remained. No outcome-dependent validation selection or tuning. Selection is descriptive, with one-sample t-test/BH across all 376 size-eligible discovery pathways (41 q<0.05; 21 of 24 selected).
5. Validation: signed average reserve ranks within each pathway, then equal weight across pathways **per participant**. Welch test strength vs control (two-sided; 95% CI). Independent units are participants, not genes or pathways. Exact enumeration of labels is a sensitivity diagnostic because control allocation/exchangeability is not established. Test pathway effects as secondary with BH across retained pathways. Full/driver estimates descriptive benchmarks. Sensitivity varies panel maximum, driver fraction, overlap, male-only discovery, external time, exercise modality, omitted donor and omitted pathway.

![Mapping QC and paired-change EDA](01_eda.png)

**EDA:** median submitted intensities 200.778 (MAS5) and 4.688 (Partek logged range 2.451–14.174). Mean within-participant log2-change IQR was 0.876 discovery, 0.303 strength, 0.293 control and 0.304 endurance. Cross-platform amplitude is not directly comparable; ranks limit scale dependence.

## Results
![Full, driver and reserve estimates with confidence intervals](02_primary.png)

| Panel | Strength mean | Control mean | Difference (95% CI) | Nominal p |
|---|---:|---:|---|---:|
| Full | 0.06696 | 0.01910 | +0.04785 (0.00469, 0.09101) | 0.03460 |
| Driver | 0.17662 | 0.03941 | +0.13720 (0.06156, 0.21285) | 0.00460 |
| Reserve (primary) | 0.01088 | 0.00733 | +0.00355 (−0.03073, 0.03782) | 0.81873 |

The reserve test does not support a positive transferable distributed signal at 5 h in this cohort; the interval allows positive or negative effects. The observed benchmark pattern is compatible with driver-concentrated transfer, but different panel effects were not directly tested. No reserve pathway passed BH q<0.05 (minimum q≈0.079 for DNA replication). Pathway names refer to curated gene membership, not diagnosis, pathogen activity or causal pathway activation.

![Sensitivity estimates](03_sensitivity.png)

All eight planned nonprimary sensitivity settings were evaluable; their CIs included zero. At 2.5 h the estimate was +0.03360 (−0.00089, +0.06808), nominal p=0.0550, not evidence of a confirmed temporal effect. Male-only discovery estimate −0.01529 (−0.05454, +0.02396); changing driver fraction 25% to 50% gave +0.01238 to −0.00170. Leave-one-participant-out differences ranged −0.00320 to +0.01317; pathway omission −0.00274 to +0.00721. These are sensitivity summaries, not multiplicity-adjusted inference.

## Reproducibility
Python 3.11+; exact tested package versions in [requirements.txt](requirements.txt). Run from this folder:

```bash
python -m venv .venv
# Linux/macOS
source .venv/bin/activate
pip install -r requirements.txt
sha256sum -c pre_data.sha256
sha256sum -c schema_gate.sha256
python acquire.py
python analysis.py
python test_analysis.py
sha256sum -c results.sha256
```

Download requires internet; original files ~42 MB combined. Acquisition uses local cached inputs if present and recomputes hashes; compare input hashes with the committed provenance record before interpreting reruns. Platform files and GEO matrices are not versioned snapshots; source changes may require a fresh protocol. Tests independently check Welch inference, FDR, rank ties, disjointness and permutation. [Verification](VERIFICATION.md).

## Output data dictionary
| File | Unit / fields |
|---|---|
| [qc.json](qc.json) | Study-level raw rows, mapping retention, missingness, sample/paired counts, shared universe; S=strength, C=control, E=endurance. |
| [eda.csv](eda.csv) | Study/group n, mean participant median, IQR and median absolute paired log2 changes. |
| [discovery_pathways.csv](discovery_pathways.csv) | All size-eligible pathways, mapped genes, discovery mean rank, nominal p, BH q, selected/retained flags. |
| [frozen_panel.csv](frozen_panel.csv) | Pathway accession, title, sign, discovery mean, full/driver/reserve Entrez IDs (semicolon-delimited), counts, retained status. |
| [primary.json](primary.json) | Two group participant count, mean, SD, contrast, Welch df, p and 95% CI, panel sizes, disjointness and permutation. |
| [benchmarks.csv](benchmarks.csv) | Full, driver and reserve aggregate estimates, p-values and intervals; comparisons between panel types not tested. |
| [group_means.csv](group_means.csv) | Panel and group n, mean rank, SD and 95% t mean CI. |
| [validation_pathways.csv](validation_pathways.csv) | Retained pathway, orientation, reserve size, Welch estimate, interval, p, BH q. |
| [sensitivity.csv](sensitivity.csv) | Prespecified scenario, panel count, evaluability and group estimates. For endurance comparator n_strength/strength_mean columns denote endurance. |
| [leave_one_out.csv](leave_one_out.csv) | Omission type, within-group ordinal or pathway ID (no source subject IDs), estimates/CI. |
| [MANUSCRIPT.md](MANUSCRIPT.md) | Manuscript-style research brief; candidate for review, not a submission. |

## Limitations
- The independent validation contrast begins before training: combines adaptation and acute response. No acute-only validation or causal inference; control is not training-matched. Source correction documented before analysis. 
- Six participants/group, uncertain sampling and allocation; interval is broad, null not equivalence. Discovery selection data-adaptive; discovery p-values are descriptive. Shared ranks use all genes as background, so reserve is feature-membership disjoint, not statistically independent from drivers. Overlapping pathways and correlated genes persist.
- Old arrays and 2016 annotations may miss or misassign gene IDs; platform and normalization differences, trained vs untrained baseline, sex composition, fasting, biopsy/time and training exposures can explain differences. No adjustment for covariates given small group sizes.
- Method uses simple rank averages, not classic GSEA normalized enrichment score. No pathway functional activity or exercise prescription inferred. Generalization requires a larger independently sampled acute-only study with same-day pre-bout biopsies, independent controls and other measurement platforms.
- Novelty review is scoped, not exhaustive; negative data do not guarantee publishability. AI-assisted screening, code and drafting; human investigator must verify all content, research ethics and journal policies; no AI authorship. 

## References
- Raue et al. *Transcriptome signature of resistance exercise adaptations: mixed muscle and fiber type specific profiles in young and old adults.* J Appl Physiol (2012). [DOI](https://doi.org/10.1152/japplphysiol.00435.2011).
- Vissing K, Schjerling P. *Simplified data access on human skeletal muscle transcriptome responses to differentiated exercise.* Scientific Data (2014). [DOI](https://doi.org/10.1038/sdata.2014.41).
- Pillon et al. *Transcriptomic profiling of skeletal muscle adaptations to exercise and inactivity.* Nature Communications (2020). [DOI](https://doi.org/10.1038/s41467-019-13869-w).
- WikiPathways 2024: next generation pathway database. Nucleic Acids Research (2024). [DOI](https://doi.org/10.1093/nar/gkad960).
- Benjamini Y, Hochberg Y. *Controlling the false discovery rate: a practical and powerful approach to multiple testing.* JRSS B (1995). [DOI](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x).
- More literature and comparison matrix: [NOVELTY.md](NOVELTY.md), [SCHEMA_GATE.md](SCHEMA_GATE.md).
