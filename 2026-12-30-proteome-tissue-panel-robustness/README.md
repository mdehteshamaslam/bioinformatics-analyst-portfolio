# Proteome tissue-panel robustness: a cross-atlas GI comparator-omission benchmark

**Mohd Ehtesham | Bioinformatics analyst portfolio · Project 05 · 30 December 2026**

**Research result:** the prespecified 4-fold hypothesis was **not supported**. Removal of closely related gastrointestinal (GI) comparators produced new enrichment calls within each independent atlas, but none was reproduced in both. This negative result is informative about the limits of transferring apparent tissue specificity across platforms and samples, not evidence that a reduced tissue panel is safe or equivalent.

## Scientific question and novelty

When assigning a tissue-enriched protein label to colon, duodenum or stomach, does removing the other two luminal GI tissues generate more *cross-atlas-confirmed* new ≥4-fold enrichment calls than removing two of ten other tissue comparators? The concept that tissue coverage matters is established; this benchmark addresses a more specific, reproducible counterfactual with equal panel sizes, a fixed gene denominator, all alternative comparator pairs and verification in a separately collected atlas.

Six distinct prior-art searches (PubMed, Europe PMC/Crossref, preprints, dataset/accession and citing literature, code repositories, and exact hypothesis search) preceded data retrieval. The [novelty screen](NOVELTY.md), [prespecified protocol](PROTOCOL.md), [pre-data snapshots](NOVELTY_PRE_DATA.md), [protocol snapshot](PROTOCOL_PRE_DATA.md), and [original hashes](protocol_pre_data.sha256) document the decision and boundaries. The protocol is a locally recorded plan, not a registered study. The [manuscript-style brief](MANUSCRIPT.md) is a candidate for scientific review, not publication or a claim of priority.

Industry relevance was checked against a [current proteomics/multi-omics analyst/scientist listing](https://in.indeed.com/viewjob?jk=c22a17ca6ac44a3f) for o2h and HPA's current proteomic atlas methods, as detailed in the novelty record. The workflow demonstrates mass-spectrometry data handling, cross-resource integration, missingness and QC, programming, reproducible quantitative benchmarking and responsible communication of negative findings.

## Data and provenance

| Source | Measurement | Acquisition / scope |
|---|---|---|
| Wang et al., 2019, *Molecular Systems Biology*, [DOI 10.15252/msb.20188503](https://doi.org/10.15252/msb.20188503), [PXD010154](https://proteomecentral.proteomexchange.org/?pxid=PXD010154) | Gene-level author-normalized linear iBAQ, Table EV1 sheet C. Genes | 13,640 genes from 29 healthy tissues; fixed overlap of 13 tissues used |
| Weiss et al., 2026, bioRxiv preprint, [DOI 10.64898/2026.05.26.727663](https://doi.org/10.64898/2026.05.26.727663), PXD074522, [HPA bulk MS methods](https://www.proteinatlas.org/humanproteome/tissue/method/MS%2Bbased) | MannLab bulk directLFQ normalized linear tissue-median abundance from HPA v26.0 | 19,297 listed genes across 20 healthy tissue types; three tissue replicates from one anonymized donor, not three independent donors |

Both public sources were retrieved 30 December 2026. [Provenance](provenance.json) records actual URLs, retrieval timestamps, archives, sizes, hashes, and HTTP metadata. Scope is aggregate tissue-level measurements only, not controlled-access or identifiable individual-level records. Neither raw archive is committed. See [data terms and attribution](DATA_LICENSE.md). The HPA live download may be updated; compare checksums before claiming the same analysis version.

### Source data dictionary

| Field | Meaning |
|---|---|
| Wang Gene ID / HPA Gene | Ensembl stable gene identifier; version suffix removed only |
| Wang Gene name / HPA Gene name | Source gene symbol, retained for QC; never the join key |
| Wang tissue columns | Normalized iBAQ per gene and tissue (linear scale) |
| HPA Tissue | Anatomical tissue label; HPA heart muscle mapped to Wang heart |
| HPA Intensity | Linear tissue-median directLFQ abundance; blank/zero/nonpositive/nonfinite = missing |

Fixed common panel: colon, duodenum, stomach; heart, kidney, liver, lung, lymph node, ovary, pancreas, salivary gland, spleen, fallopian tube. The ten controls are non-luminal-GI comparators, not all anatomically unrelated. No generic brain or small-intestine label was equated with a specific subregion.

## Cleaning and quality control

- Read only Wang gene aggregate sheet and HPA bulk tissue file. Require valid Ensembl identifiers, exclude ambiguous duplicate gene rows/keys, convert positive numeric abundance to log2; do not impute undetected proteins. Both datasets had zero invalid and duplicate keys.
- Match exact stable Ensembl IDs: 13,366 in common; 274 Wang-only and 5,931 HPA-only. 582 matched IDs had differing symbols, so symbol matching would be problematic.
- Freeze the denominator to genes with all 13 tissues positively quantified in both atlases. Individually complete: 6,749 Wang and 3,038 HPA; intersection **2,787 (20.85% of shared IDs)**; remaining 10,579 incomplete shared IDs excluded. No outcome-dependent filtering.
- Across the 13-tissue panel, Wang had 137,160 positive measurements and 40,160 missing; HPA had 83,476 and 167,385 respectively. Descriptive within-tissue cross-atlas Spearman rank correlation on the complete subset varied from 0.568 (colon) to 0.756 (liver). Absolute units differ and were never directly compared.

![Coverage and rank agreement](coverage.png)

Detailed outputs: [QC](qc.csv), [coverage by tissue](coverage.csv), [rank concordance](atlas_concordance.csv).

## Analysis methods

For every eligible gene and each fixed target, call enrichment when log2(target) minus the maximum log2(all remaining comparator tissues) ≥ 2 (4-fold). A new call is absent in the full panel but present after removing two comparators; confirmation requires that exact gene, target and omitted pair to meet the definition in both studies. Full and reduced panels have 13 and 11 tissues. For each target, remove the other two GI tissues and separately enumerate every pair of the ten controls (45 per target; 91,125 joint choices across the three targets). Denominator is invariant: 2,787 × 3 = 8,361 gene-target units.

Primary endpoint: targeted confirmed-new rate per 1,000 units minus exact mean of control confirmed-new rates. Enumerated joint distribution is a descriptive finite-panel benchmark, not a randomization p-value: the anatomy groups are fixed, proteins are correlated, and donor-level sampling is unavailable. A paired gene-cluster bootstrap (2,000, seed 20261230) estimates conditional resampling uncertainty, not donor/population uncertainty. No per-gene hypothesis tests, so no multiple-testing adjustment is applied; sensitivity findings are descriptive rather than separately tested.

Prespecified sensitivity scenarios: 2-fold, 8-fold, and median-centering each tissue before applying the 4-fold rule. An independent Boolean blocker-set implementation verified all 769,212 primary source indicators; explicit brute-force competitor search verified 27,600 sampled indicators. Eight unit tests passed, including 100 synthetic matrices.

## Results

| Target | Wang full → GI-omitted | HPA full → GI-omitted | Same newly enriched gene-target pairs |
|---|---:|---:|---:|
| Colon | 2 → 4 | 8 → 24 | 0 |
| Duodenum | 6 → 9 | 2 → 3 | 0 |
| Stomach | 6 → 8 | 1 → 5 | 0 |
| Total | 14 → 21 (+7) | 11 → 32 (+21) | **0** |

The respective single-source mean new-call totals over size-matched control pairs were 3.31 and 3.87. Neither targeted nor any control joint panel had a confirmed new call at the primary 4-fold criterion. Primary effect 0 per 1,000; bootstrap interval [0, 0] reflects the degenerate observed complete-case outcome, not proof of zero biological risk.

| Threshold/processing | Targeted confirmed counts | Mean control counts | Difference / 1,000 |
|---|---:|---:|---:|
| 4-fold (primary) | 0 | 0 | 0.000 |
| 2-fold (sensitivity) | 7 | 0.444 | +0.784 |
| 8-fold (sensitivity) | 0 | 0.022 | −0.003 |
| Tissue median-centered 4-fold | 0 | 0 | 0.000 |

At 2-fold, the targeted rate was 0.837/1,000 versus 0.053/1,000 controls; conditional gene-bootstrap interval for difference [0.066, 1.887]/1,000. No enumerated control joint combination reached seven (maximum three); this is a descriptive contrast, not statistical significance. The result does not replace the negative primary endpoint. At 4-fold the separate atlases were susceptible to omitted competitors, but the identities did not replicate. Threshold dependence, differing detectability and small numbers warrant caution.

![Primary and sensitivity results](primary.png)

Explore [interactive local report](report.html) (download alongside coverage.png and open in browser; filters for threshold and target), [panel-level table](panels.csv), [summary table](summary.csv), [machine-readable summary](summary.json), [control distribution](control_distribution.csv), and [primary confirmed genes](confirmed_targeted_genes.csv) (header only by design: no confirmed pairs).

### Derived table dictionary

- **qc.csv:** atlas, source row count in the fixed panel, invalid IDs, duplicate rows, unique gene counts, valid/missing cells, complete genes, ambiguous symbols.
- **coverage.csv:** tissue, per-source positive gene counts, counts positive in both, shared IDs and complete intersection.
- **panels.csv:** mode and log2 threshold, target, panel type, omitted tissue pair, fixed genes, full/reduced/new counts per atlas, confirmed intersection and union, confirmation per 1,000, conditional confirmation fractions (blank if denominator zero).
- **summary.csv:** scenario threshold, eligible gene-target units, targeted count, mean control count, per-1,000 rates/difference, conditional bootstrap bounds, exact control-combination count/range/tail fraction, implementation verification counts.
- **control_distribution.csv:** scenario, confirmed count and number of joint control choices at that count.
- **atlas_concordance.csv:** per-tissue cross-source rank correlation on matched complete genes.
- **confirmed_targeted_genes.csv:** primary-only confirmed gene identifiers, target, omitted tissues, within-study full/reduced margins (not raw abundance).

## Reproduce

Python 3.12; packages pinned in [requirements.txt](requirements.txt). Run from this dated folder:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python acquire.py
python analysis.py
python -m unittest -v test_analysis
python report.py
```

[acquire.py](acquire.py) downloads archives into ignored data/ and records provenance. [analysis.py](analysis.py) checks schemas, cleans inputs, computes panels, enumerates controls, runs independent implementation checks, saves CSV/JSON. [test_analysis.py](test_analysis.py) provides tests; [report.py](report.py) generates the two PNGs and offline interactive HTML. [Tests](tests.log), [run log](run.log), [reproducibility log](reproducibility.log) document execution. Raw files and local environments are ignored.

## Limitations and next steps

This is a finite complete-case benchmark, not biological or clinical validation, differential expression, diagnostic accuracy, or a donor-level inference. HPA relies on tissue replicates of one donor; independent source collection is not independently replicated donors. Relative abundance, preparation (fresh/fixed tissue), cell mixture, sex, tissue definitions, instrumentation, normalization and detectability differ. Complete-case selection excludes most shared IDs and favors reliably detected abundant proteins; neither atlas is an anatomical gold standard. Low counts and correlated genes restrict precision. Degenerate uncertainty estimates at 4-fold are conditional, not evidence of equivalence. Further work needs additional independent multi-donor atlases, anatomy refinements, peptide-level quantification, power planning and systematic prior-art review. No clinical advice or validation claim.

## References and disclosure

- Wang et al. (2019), [A deep proteome and transcriptome abundance atlas of 29 healthy human tissues](https://doi.org/10.15252/msb.20188503).
- Weiss et al. (2026), [bioRxiv preprint](https://doi.org/10.64898/2026.05.26.727663); [HPA data methods](https://www.proteinatlas.org/humanproteome/tissue/method/MS%2Bbased).
- Jiang et al. (2020), [A quantitative proteome map of the human body](https://doi.org/10.1016/j.cell.2020.08.036).
- Kryuchkova-Mostacci & Robinson-Rechavi (2017), [A benchmark of gene expression tissue-specificity metrics](https://doi.org/10.1093/bib/bbw008).
- Further inspected literature and concrete queries: [NOVELTY.md](NOVELTY.md), [search log](search_log.json).

AI assistance was used for literature discovery, analysis programming, interpretation and documentation. The portfolio owner and any scientific authors must independently review and verify all claims and disclose AI use according to the relevant journal; AI cannot be an author. The screened benchmark is not guaranteed novel or accepted for publication.
