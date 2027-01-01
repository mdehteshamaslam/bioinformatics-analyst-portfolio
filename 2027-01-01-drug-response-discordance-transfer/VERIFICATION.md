# Execution and verification — 1 January 2027

**Decision:** GO for a bounded portfolio research candidate only; the literature-screen gate was conditionally satisfied (six distinct searches, with limitations in [NOVELTY.md](NOVELTY.md)), and prespecified data feasibility thresholds were met (691 models, 12 targets, 24 lineages, 3,245 matched events). The dose-range sensitivity is not estimable. This is not an assertion of journal-level novelty, an independently replicated population effect, or acceptance for publication.

- Source workbook bytes and SHA-256 matched [provenance.json](provenance.json).
- [PROTOCOL.md](PROTOCOL.md) and [NOVELTY.md](NOVELTY.md) verified against [pre_data.sha256](pre_data.sha256); no edits since prespecification.
- Executed workbook acquisition, streaming preparation, rank, matching, EDA, primary estimation, all prespecified sensitivities and figures. Re-executed preparation and ran analysis twice; all 12 aggregate output file SHA-256 hashes (CSV, JSON and PNG) matched byte-for-byte (see [results.sha256](results.sha256)). Final checks use Python 3.12.16 and [requirements.txt](requirements.txt).
- Four synthetic unit tests passed: rank/tie/range mechanics and minimum coverage; deterministic comparator matching and validation-rank permutation invariance; outcome sign/threshold rules; model vs event weighting. Synthetic tests are not research data.
- All three PNGs opened and were visually checked. All internal Markdown links were validated against files in this directory.
- Raw workbooks, local cache, source observation rows and model identifiers are not committed. Inspect [DATA_LICENSE.md](DATA_LICENSE.md) and `.gitignore`.
- Sensitivity coverage diagnostics and a small figure labeling improvement were added after primary execution, without changing the prespecified endpoint/matching rules. Full run regenerated for those updates.
- Human review and external dataset validation are necessary prior to any publication claims; source terms and AI disclosure are included.
