# Changelog

## 1.1.0

### Added

- Salmon expression-aware transcript prioritization inside the Java pipeline.
- `--sample-sheet` and optional `--salmon-dir`.
- `--transcript-priority ALL|PRIMARY|EXPRESSION|ANNOTATION|TOP3`.
- `--min-tpm` and `--min-replicates` expression-support thresholds.
- GTF parsing for MANE Select, MANE Plus Clinical, APPRIS principal,
  Ensembl canonical, and GENCODE basic tags.
- `transcript_prioritization.tsv` audit table containing every compatible transcript.
- Priority/expression columns in `splice_protein_consequences.tsv`.
- SQLite `transcript_prioritization` and `run_metadata` tables.
- Automatic clearing of run-specific SQLite tables at the start of a new run so stale
  rows from an older transcript-selection mode cannot remain in the database.

### Changed

- Transcript IDs from Salmon are normalized for common GENCODE pipe-delimited headers
  and numeric version suffixes before GTF matching.
- In expression-aware ranking, expression support is considered before expression tier,
  replicate support, TPM, and annotation tags.

## 1.0.1

- Fixed quoted rMATS GeneID matching to GTF genes.
- Added JC/JCEC count mode and `AUTO` de-duplication.
- Added event-to-transcript mapping diagnostics.
