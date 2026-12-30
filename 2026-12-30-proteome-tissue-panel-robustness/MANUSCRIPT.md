# Does omission of anatomically related comparator tissues induce reproducible gastrointestinal protein-enrichment calls? A cross-atlas finite-panel benchmark

*Research brief · 30 December 2026 · Not submitted, not peer reviewed.*

## Abstract

**Background:** Tissue-specific protein labels depend on the comparator organs sampled. It is unclear how reliably newly induced enrichment calls transfer across independently collected proteomic atlases when two closely related comparators are omitted versus an equally sized omission of other tissues.

**Methods:** We prespecified a controlled omission contrast across Wang et al. 2019 and Human Protein Atlas MannLab v26 bulk MS data. Exact stable Ensembl IDs positive in all 13 shared tissues in both resources were included. For colon, duodenum and stomach, ≥4-fold enrichment relative to the maximum competitor was called in full and reduced panels. Newly enriched gene-target pairs had to be reproduced for the same omission in both atlases. The primary endpoint was the difference in confirmed new calls per 1,000 eligible gene-target units between omission of the other two luminal GI comparators and the mean of 45 two-tissue non-luminal-GI control pair omissions per target.

**Results:** Of 13,366 shared genes, 2,787 (20.85%) met complete-case criteria. GI omissions generated seven Wang and 21 MannLab newly enriched gene-target pairs, yet zero were shared. All 91,125 joint size-matched control combinations also yielded zero confirmed calls (primary difference 0/1,000). At a prespecified 2-fold sensitivity threshold, seven targeted calls were confirmed versus mean 0.444 control calls (difference +0.784/1,000; conditional gene bootstrap interval 0.066–1.887/1,000).

**Conclusion:** The primary hypothesis was not supported. The limited transferability of new calls at 4-fold and threshold-dependent secondary result suggest panel composition should be reported alongside detection and measurement characteristics. This finite complete-case benchmark does not establish equivalence, biological risk or clinical utility.

## Introduction

Wang et al. [1] quantified tissue protein abundance using MS across 29 healthy organs. Jiang et al. [2] noted discordance in classification across protein resources due in part to differing tissues and methods. RNA-based benchmarks [3] demonstrated sensitivity of tissue-specificity metrics to the particular organs retained. The 2026 MannLab atlas [4] allows a comparison against independent specimen collection and quantitative methodology. These works establish the general composition issue; a specific unaddressed contrast identified by six-mode screening was the *same gene-target threshold crossing induced by an identical anatomically targeted omission and confirmed across two atlases*, versus exact size-matched control choices. The present protocol [5] tests this bounded gap; the search is not exhaustive.

## Methods

The locally timestamped plan and source-label-only panel choices preceded acquisition ([PROTOCOL.md](PROTOCOL.md), [NOVELTY.md](NOVELTY.md), preserved pre-data snapshots). Wang PXD010154 Table EV1 C. Genes and MannLab PXD074522 HPA v26 tissue-median directLFQ were obtained from their official public sources on 30 December 2026. Wang iBAQ and MannLab LFQ were normalized by their original producers; only linear positive within-atlas abundance was log2 transformed. Stable Ensembl IDs were joined after removing version suffix; invalid and duplicate keys were to be excluded, nonpositive or missing measurements marked missing, no imputation. Fixed overlap: colon, duodenum, stomach, heart, kidney, liver, lung, lymph node, ovary, pancreas, salivary gland, spleen, fallopian tube. Complete-case selection fixed the gene denominator across all conditions.

For each gene and each GI target, the abundance log2 margin over the maximum comparator was thresholded at 2. A new call was baseline-negative and reduced-panel-positive; confirmation required both sources to yield the same new call. One GI omission and 45 control pairs were evaluated per target. The primary estimand was the GI confirmed new-call proportion minus mean control proportion, scaled by 1,000. The distribution of 45³ possible joint control choices was enumerated, without interpreting a tail fraction as a p-value. The design is not randomized, and correlated genes are not independent human observations. Conditional uncertainty was summarized by gene-cluster bootstrap (2,000 resamples, fixed seed), bundling all three targets and all panels. No per-gene tests were performed; no FDR adjustment applicable. Secondary thresholds 2-fold and 8-fold and tissue median-centered 4-fold were prespecified, descriptive sensitivities. Code was checked with an independent blocker-set implementation and sampled explicit competitor computations (see README and tests).

## Results

The source panel contained 13,640 Wang and 19,297 HPA listed IDs; zero invalid or duplicate keys, 13,366 common IDs and 2,787 fully observed shared IDs. Missing data excluded 10,579 shared genes. Tissue-wise Spearman correlations across the complete-case subset ranged 0.568 to 0.756. See Figure 1 ([coverage and concordance](coverage.png)) and [QC table](qc.csv).

At the primary 4-fold rule, Wang full-to-omitted counts were 2→4 colon, 6→9 duodenum, 6→8 stomach; MannLab counts 8→24, 2→3, 1→5, respectively. This generated seven and 21 new calls, with no overlap. Mean single-source control new-call totals were 3.31 and 3.87. No control pair yielded a new call confirmed in both. Thus the prespecified difference was zero per 1,000 units; all joint control counts were zero. The measured-gene bootstrap interval [0,0] follows from the observed degenerate contrast, not from evidence for equivalence.

At 2-fold, the targeted rate was 7/8,361 (0.837/1,000), mean control count 0.444 (0.053/1,000), difference +0.784/1,000. Joint control counts ranged 0–3. At the 8-fold threshold, targeted count zero, mean control count 0.022, difference −0.003/1,000; median-centered 4-fold yielded zero for both. Figure 2 ([primary and sensitivity](primary.png)) and [tables](summary.csv) retain all scenarios.

## Discussion

The prespecified high-specificity benchmark did not find that targeted GI omissions generate more independently reproducible new calls than size-matched alternatives. Different new-call identities despite increased atlas-specific counts suggest that omitting near neighbors can alter resource-specific labels, while cross-resource consistency should not be assumed. The 2-fold contrast is hypothesis-generating evidence of threshold dependence, not a substitute for the negative primary finding. No biological false-positive designation can be assigned because neither source constitutes a whole-body truth set.

The contribution is a bounded empirical comparison, not a novel algorithm or the discovery that tissue panels matter. Stronger evidence would require cross-platform data on matched donor and anatomical sampling, independent multi-donor cohorts, peptide-level detection assessment, investigation of excluded genes with a prespecified missingness strategy and a formal systematic review. Additional work would also assess sensitivity across other anatomical families and classify effects without threshold-dependent claims.

## Limitations

Complete-case selection excluded nearly 80% of shared identifiers, biasing toward detectable proteins. The two atlases reflect distinct tissues, analytical platforms, processing, sex and donor composition. MannLab has three tissue replicates from one anonymized donor, not three independent individuals. Neither cross-atlas concordance nor gene bootstrap captures population sampling or patient-level variation. Selection on full coverage, unmeasured cell composition, threshold discreteness, correlated proteins, small counts and possible gene-level protein-group differences constrain transferability. The protocol was saved locally before data and was not registered independently. Literature screen cannot establish absolute novelty; no clinical conclusions or claims of journal acceptance.

## References

1. Wang D et al. A deep proteome and transcriptome abundance atlas of 29 healthy human tissues. *Molecular Systems Biology* (2019). https://doi.org/10.15252/msb.20188503.
2. Jiang L et al. A quantitative proteome map of the human body. *Cell* (2020). https://doi.org/10.1016/j.cell.2020.08.036.
3. Kryuchkova-Mostacci N, Robinson-Rechavi M. A benchmark of gene expression tissue-specificity metrics. *Briefings in Bioinformatics* (2017). https://doi.org/10.1093/bib/bbw008.
4. Weiss et al. bioRxiv preprint (2026), https://doi.org/10.64898/2026.05.26.727663; HPA MS bulk methods https://www.proteinatlas.org/humanproteome/tissue/method/MS%2Bbased.
5. Prespecified local protocol and literature matrix in this project, 30 December 2026. Full citations and query records in [NOVELTY.md](NOVELTY.md).

**Research integrity and AI disclosure:** AI assistance was used for exploratory search, coding, analyses and drafting. This brief is for expert scientific review; future human authors must review source rights, independently verify computations and claims, and follow their target journal's AI disclosure and authorship policy. AI is not an author.
