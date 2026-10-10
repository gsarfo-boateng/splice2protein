# Changelog

## 1.2.1

- Removed picocli runtime dependency.
- Removed HTSJDK runtime dependency and added a local `.fai`-based FASTA reader.
- Removed SQLite JDBC and SLF4J runtime dependencies from the core program.
- Added `run_metadata.tsv` as a portable run record.
- `--interpro` now normalizes InterProScan output to `domain_hits.tsv` instead of importing it into SQLite.
- Added JDK-only `build.sh` and Windows `build.ps1` build scripts.
- Kept the output JAR name stable as `splice2protein.jar`.
- Kept automatic citation printing after successful runs.
- Added `--citation` to print the standalone software citation and exit, matching the APAURA command-line workflow.

## 1.2.0

- Added caller-independent generic TSV input.
- Added input-adapter architecture for rMATS and generic events.

## 1.2.1 current development update

- preserved gtf cds phase and incomplete-cds annotations during transcript modeling
- prevented confident nmd calls when translation boundaries are unresolved
- added cds completeness and transcript-support-aware prioritization
- changed splice2protein-generated table headers, categories, statuses, severity labels, and console summaries to lowercase while preserving source identifiers and protein sequences
- added optional plotting through the bundled `scripts/plot_splice2protein.R` companion with svg, pdf, png, html, or all output modes
- added `--structure-prep` for structure candidate selection, fasta export, and alphafold 3 json preparation
- added optional alphafold 3 confidence import through `--alphafold-results`
- restored canonical uppercase event labels `SE`, `MXE`, `RI`, `A3SS`, and `A5SS` while retaining lowercase generated consequence/status vocabulary
- added native SUPPA2 local-event `.dpsi` input with per-comparison Benjamini-Hochberg adjustment
- added conservative annotation-aware LeafCutter projection for unambiguous `SE`, `A3SS`, and `A5SS` topologies with an audit table for unresolved clusters
- added built-in `splice2protein`, `okabe_ito`, and `viridis` plot palettes plus user-defined hexadecimal colors
- retained version 1.2.1
