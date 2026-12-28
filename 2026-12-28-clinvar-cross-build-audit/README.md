# ClinVar cross-build variant linkage: measuring classification exposure versus recovery

**Mohd Ehtesham | 28 December 2026 | Research benchmark 03**

A reproducible, genome-wide audit of whether joining public variant annotations by dbSNP reference SNP identifier (rsID) alone can expose a record to a classification belonging to a different ClinVar identity, and how much correct linkage is sacrificed by alternative abstention policies. This is a database engineering and variant annotation benchmark, **not an assessment of clinical accuracy or patient outcomes**.

[Interactive report (download and open locally)](report.html) · [Research protocol](PROTOCOL.md) · [Six-pass novelty audit](NOVELTY.md) · [Manuscript-style research brief](MANUSCRIPT.md) · [Results table](metrics.csv)

## Scientific question and gap

In paired assembly-specific VCFs from the same archived ClinVar release, what proportion of eligible GRCh37 source variants are exposed to at least one *different* database identity with a different broad germline classification if all GRCh38 records bearing the same rsID are returned? Does requiring unique same-chromosome rsID + literal REF/ALT candidates reduce that exposure while keeping more correct matches than unique rsID alone?

Prior work documents rsID ambiguity and allele-aware matching (Clinotator, Ensembl and PGS Calculator). This project does not claim to invent matching algorithms. Six documented prior-art search modes provisionally identified a more specific empirical gap: the paired **wrong-identity + discordant-label exposure / recovery** benchmark using matching archived VCFs. [NOVELTY.md](NOVELTY.md) records what was rejected, exact searches, closest prior art and caveats; [PROTOCOL.md](PROTOCOL.md) was written before data retrieval. Industry relevance: variant annotation, standard genomics data formats, reproducible QC, Python/R skills identified in the [role listing and technical standard](NOVELTY.md#dataset--demand--governance); posting availability is not guaranteed.

## Data provenance and permitted use

| Property | Source |
|---|---|
| Resource / publisher | NCBI ClinVar, public archive |
| Release | 2026-12-15; retrieved and verified 2026-12-28 |
| GRCh37 | [Archived VCF](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/archive_2.0/2026/clinvar_20261215.vcf.gz) |
| GRCh38 | [Archived VCF](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2026/clinvar_20261215.vcf.gz) |
| Integrity | Publisher MD5 matched for each 202 MB compressed file; SHA-256, byte counts and UTC retrieval in [provenance.json](provenance.json) |
| Data scope | Public variant-level aggregate annotations, no genotypes or individual records |
| Terms | [NCBI data use and maintenance](https://www.ncbi.nlm.nih.gov/clinvar/docs/maintenance_use/), [submission guidance](https://www.ncbi.nlm.nih.gov/clinvar/docs/submission_get_started/); source attribution requested; not for direct diagnostic use. Raw VCFs are not redistributed. |

Primary citation: Landrum et al., *ClinVar: updates to support classifications of both germline and somatic variants*, Nucleic Acids Research (2025), [DOI 10.1093/nar/gkae1090](https://doi.org/10.1093/nar/gkae1090). The archive URL and date identify the exact inputs rather than a mutable latest release.

### Data dictionary

| Input column / INFO field | Meaning and use |
|---|---|
| CHROM, POS | Genome assembly chromosome and coordinate; autosomes 1–22 only, positive position, position not used in cross-build join |
| ID (VariationID), ALLELEID | ClinVar record and allele identifiers; unique positive IDs, matched pair defines operational reference identity within release |
| REF, ALT | Uppercase literal A/C/G/T sequence alleles; filter symbolic/multiple/nonliteral alleles, require distinct alleles |
| RS | dbSNP RefSNP number, accepted only as a single positive integer; missing/multi/invalid left unmatched |
| CLNSIG | Exact germline classification labels grouped into B (benign/likely benign), P (pathogenic/likely pathogenic), U (uncertain significance), O (other/conflicting/missing) |
| CLNREVSTAT | Review category; high review is exact 2+ star-equivalent status; missing/other not high |
| kind | SNV = both lengths 1; INDEL = different lengths; MNV = other equal-length substitutions; descriptive, not biological functional effects |

## Pipeline and quality checks

1. Retrieve archived inputs; check checksums, assembly/release header, file layout and required INFO fields. Parse eight-column VCFs using DuckDB; extract typed fields.
2. Restrict to autosomal, valid biallelic literal alleles with valid position and IDs. Remove duplicates of the projected fields; exclude remaining nonunique VariationIDs. No duplicates/nonunique records were found after valid filtering.
3. EDA by chromosome, variant type, review, coarse label and rsID availability. Do not impute RS, class or review. Records with unclear or missing class remain target candidates (category O), not sources of the primary endpoint. Missing single RS leads to abstention in every policy.
4. Match reference identities by VariationID + ALLELEID, same chromosome and concordant informative B/P/U class; assess all eligible source records, including those without RS.
5. Compare candidate policies; summarize record-level paired binary endpoints and prespecified strata. Reverse direction, disjoint chromosome groups, chromosome resampling, independent Pandas scoring on chr22.
6. Export only aggregate counts, figures and interactive report.

| QC stage | GRCh37 | GRCh38 |
|---|---:|---:|
| Raw records | 4,625,152 | 4,625,190 |
| Autosomal | 4,420,869 | 4,420,854 |
| Valid and retained | 4,419,338 | 4,418,986 |
| Single usable RS | 2,783,832 | 2,783,740 |
| Missing RS | 1,635,473 | 1,635,232 |
| Multiple/invalid RS | 33 | 14 |

Across builds: 4,418,543 reference ID pairs; 4,418,539 same chromosome (4 excluded); 4,024,530 with concordant informative label formed the primary cohort. No different B/P/U label was observed among matched same-chromosome identities with informative labels on both sides. 2,599,476 of the primary GRCh37 cohort had usable single RS; class counts: 1,365,255 B, 341,170 P, 2,318,105 U.

## Analysis and results

All three policies use the single usable rsID field. A returns all candidates; B returns only a unique candidate; C filters exact chromosome and literal REF/ALT then returns a unique candidate. This is not general sequence normalization or coordinate liftover. The prespecified endpoint is the source-level count exposed to at least one returned different identity with a different informative B/P/U label. A source may have both correct and wrong candidates under A. A wrong candidate classified O is reported separately rather than counted as discordant. Denominator 4,024,530 for all policies.

| GRCh37 → GRCh38 (policy) | Correct identity recovered | Any wrong identity | Wrong identity + discordant label | Abstained |
|---|---:|---:|---:|---:|
| A · all rsID candidates | 2,599,474 (64.591%) | 409,913 | 89,966 (2.235%) | 1,425,056 |
| B · unique rsID | 2,189,561 (54.405%) | 0 | 0 | 1,834,969 |
| C · unique rsID + chr + REF/ALT | 2,595,448 (64.491%) | 2 | 0 | 1,429,080 |

![Correct retrieval and discordant-label exposure](benchmark.png)

The naïve policy returned opposite B/P candidates for 10,818 records and O-label wrong candidates for 41,718. Among usable-RS sources, 3.461% were exposed to wrong discordant labels; the guarded policy recovered 99.845% of usable-RS sources, versus 84.231% for uniqueness only. C removed 2.235 percentage points of observed discordant exposure, at a cost of 4,026 correct recoveries relative to A (0.100 percentage points overall), and recovered 405,887 more than B. **C still returned two wrong identities with the same broad label**, not zero linkage errors. Coverage measured over all evaluable sources is substantially lower than RS-bearing coverage.

![Prespecified exposure strata](strata.png)

The primary cohort includes 2,653,344 chr1–12 records (2.161% naïve exposure) and 1,371,186 chr13–22 records (2.380%); guarded exposure zero in both. Reverse direction replicated the qualitative result: 89,968 naïve discordant exposures (2.23549%), 0 guarded discordant exposures, 1 wrong guarded identity and 1 wrong unique-rs-only identity. High-review sources exhibited 4.929% naïve exposure; this descriptive subset is confounded by data coverage and composition. No causal claim about review status.

**Precision:** 2,000 paired chromosome-block resampling replicates, fixed seed 20261228, yielded 2.019–2.440 percentage points for the central 95% sensitivity range of risk reduction. This is an archived finite-record census; the range describes heterogeneity across genomic blocks, not a clinical population confidence interval. No significance tests or multiple-testing adjustment are appropriate for these prespecified deterministic descriptive comparisons. No model training, tuning or train/test leakage is involved.

## Reproduce

Python 3.12.16, curl, about 400 MB download, allow several GB free disk and 8 GB RAM (DuckDB memory cap 5 GB, 4 threads). Run inside this directory with a fresh environment.

```bash
python -m venv .venv
source .venv/bin/activate   # Windows: .venv\Scripts\activate
pip install -r requirements.txt
python acquire.py
python analysis.py
python -m unittest test_analysis.py -v
python validate.py
python report.py
```

The scripts check input and output invariants and overwrite only generated result files in this project. Re-downloads update the provenance verification timestamp. Open report.html in a modern browser; it works offline using embedded aggregate JSON. [requirements.txt](requirements.txt) pins dependencies. [tests.log](tests.log) records seven successful synthetic unit tests; synthetic fixtures are tests, never evidence. [validation.json](validation.json) records separate Pandas scoring of chromosome 22 (91,701 records each direction) with exact agreement on all eight metrics for each policy. A second full execution matched SHA-256 checks on all five analysis output files ([reproducibility.log](reproducibility.log)). This is computational verification using the same inputs, not clinical or external validation.

### Outputs and schema

| File | Content |
|---|---|
| [qc.csv](qc.csv) | build, raw/autosomal/valid/projected_duplicates/nonunique_vid_records/retained counts |
| [eda.csv](eda.csv) | build, chr, kind, cls, rs_status, highreview, n; marginal input QC counts |
| [strata.csv](strata.csv) | direction, chr, kind, cls, highreview, has_rs, n, eight policy counters per method; disjoint group cells within a direction |
| [metrics.csv](metrics.csv) | direction, overlapping stratum, method, n, counters and percentages of n; do not sum overlapping strata |
| [summary.json](summary.json) | matched-reference QC, primary denominator and exposure counts; absolute reduction/recovery cost in percentage points; bootstrap bounds |
| [benchmark.png](benchmark.png), [strata.png](strata.png), [report.html](report.html) | generated charts and offline explorer |
| [search_log.json](search_log.json), [NOVELTY.md](NOVELTY.md), [PROTOCOL.md](PROTOCOL.md) | recorded prior-art evidence and prespecified benchmark |
| [analysis.py](analysis.py), [acquire.py](acquire.py), [validate.py](validate.py), [report.py](report.py), [test_analysis.py](test_analysis.py) | reproducible scripts and tests |

Metric definitions: returned = policy emits at least one candidate; correct = at least one candidate matches operational identity; wrong = at least one different identity; discordant = wrong with different B/P/U label; opposite = wrong with opposite B vs P; unknown_alt = wrong label O; multiple = >1 candidate under applicable filter (even if abstained); abstain = no return. All count source records, not pair counts. *_pct = 100 × corresponding count / n.

## Limitations and journal pathway

The operational reference is same-release identifier matching, not independent ground truth. The archive represents short precisely located variant records, not all genomic variation; both assemblies share source submissions and annotations. Coverage/ascertainment, missing or multiple RS, classification granularity and disease context, review mix, assembly allele representation and correlation affect results. Exact REF/ALT equality can fail for valid cross-build mappings; the benchmark doesn't compare modern normalized/liftover-aware workflows, assess condition-specific significance or test clinical outcomes. Chromosome separation, reverse direction and alternative implementation do not substitute for independent validation. Temporal replication on a separately frozen release, comparison against variant normalization/recoding methods, independent annotation provenance, expert review and comprehensive literature/citation chasing are necessary before claiming publishable novelty. No guarantee of priority or acceptance.

AI-assisted workflow: code, research drafting and documentation were developed with AI assistance. Human investigators must inspect, independently verify and take responsibility for any submission and disclose AI usage following the target journal's policy. No AI authorship or claim of manuscript submission.

## References

- [ClinVar identifiers (NCBI)](https://www.ncbi.nlm.nih.gov/clinvar/docs/identifiers/) and [validation](https://www.ncbi.nlm.nih.gov/clinvar/docs/validation/).
- Landrum et al. ClinVar update (2025). [10.1093/nar/gkae1090](https://doi.org/10.1093/nar/gkae1090).
- Butler & Gejman. Clinotator (2018). [10.12688/f1000research.14470.2](https://doi.org/10.12688/f1000research.14470.2).
- Ghaedi et al. (2024). [10.1016/j.jmoldx.2023.11.002](https://doi.org/10.1016/j.jmoldx.2023.11.002).
- Sharo et al. (2023). [10.1186/s13073-023-01199-y](https://doi.org/10.1186/s13073-023-01199-y).
- Ensembl 2022. [10.1093/nar/gkab1049](https://doi.org/10.1093/nar/gkab1049).
- [PGS Calculator variant matching supplement](https://www.medrxiv.org/content/medrxiv/early/2024/05/31/2024.05.29.24307783/DC1/embed/media-1.pdf?download=true).
- [ACMG 2021 technical standard](https://doi.org/10.1038/s41436-021-01139-4).
