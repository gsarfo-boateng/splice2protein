# Splice2Protein

[![Version](https://img.shields.io/badge/version-1.2.1-blue.svg)](#citation)
[![Java](https://img.shields.io/badge/Java-17%2B-orange.svg)](#runtime-requirements)
[![License](https://img.shields.io/badge/license-Apache--2.0-green.svg)](LICENSE)

<img width="1055" height="1491" alt="Splice2Protein" src="https://github.com/user-attachments/assets/4710ddf7-90ed-4adb-add1-c7ef378b2561" />

Splice2Protein connects differential alternative-splicing events to predicted transcript and protein consequences.

It maps splicing events to compatible annotated transcripts, optionally prioritizes transcripts using annotation and Salmon abundance evidence, reconstructs competing splice forms, predicts protein consequences, and can prepare selected proteins for external structure prediction.

## Version

Current source release: **1.2.1**

## Runtime requirements

Core analysis requires:

- Java 17 or newer;
- reference genome FASTA;
- matching `.fai` index;
- transcript annotation GTF.

There are no third-party Java runtime libraries in the v1.2.1 core.

Optional plotting requires `Rscript` with `ggplot2`, `readr`, and `dplyr`.

AlphaFold is optional and external. Splice2Protein does not bundle or run AlphaFold.

## Build

Maven:

```bash
mvn clean package
```

JDK-only:

```bash
./build.sh
```

Both create:

```text
target/splice2protein.jar
```

Run the regression suite:

```bash
./smoke_test.sh
```

## Basic run

```bash
java -jar target/splice2protein.jar \
  --input /path/to/rmats/comparison \
  --gtf annotation.gtf \
  --fasta genome.fa \
  --format rmats \
  --count-mode jcec \
  --fdr 0.05 \
  --dpsi 0.10 \
  --transcript-priority annotation \
  --out results
```

## Supported input adapters

```text
rmats
leafcutter
suppa2
generic
```

The core consequence engine supports canonical event classes:

```text
SE
A5SS
A3SS
MXE
RI
```

SUPPA2 local-event `.dpsi` input supports those five event classes. By default, SUPPA2 p-values are BH-adjusted per comparison; use `--suppa-pvalue-mode as_is` when the supplied values are already corrected.

LeafCutter is junction-centric, so Splice2Protein conservatively projects only annotation-resolvable `SE`, `A3SS`, and `A5SS` topologies. Unresolved/complex clusters are recorded rather than guessed.

See `USER_MANUAL.md`, `docs/INPUT_FORMATS.md`, and `GENERIC_INPUT_FORMAT.md`.

## Transcript prioritization

Available modes:

```text
all
primary
expression
annotation
top3
```

`expression` uses a sample sheet and Salmon `quant.sf` files.

See `TRANSCRIPT_PRIORITIZATION.md`.

## Core outputs

```text
splice_protein_consequences.tsv
transcript_prioritization.tsv
predicted_proteins.fasta
run_metadata.tsv
```

Optional caller diagnostics include:

```text
suppa2_projection.tsv
leafcutter_projection.tsv
```

If `--interpro` is supplied:

```text
domain_hits.tsv
```

## Phase-aware and partial-CDS handling

Splice2Protein preserves GTF CDS phase and recognizes incomplete annotation tags including:

```text
cds_start_NF
cds_end_NF
mRNA_start_NF
mRNA_end_NF
```

Partial CDS models can support local splice-effect classification when resolvable, but unresolved translation boundaries are not forced into confident NMD or full-protein predictions.

## Plotting

Request figures directly:

```bash
--plot-format svg
--plot-format pdf
--plot-format png
--plot-format html
--plot-format all
```

Palettes:

```text
splice2protein
okabe_ito
viridis
custom
```

Custom colors:

```bash
--plot-palette custom \
--plot-colors "#1F77B4,#FF7F0E,#2CA02C,#D62728"
```

Plots can also be regenerated independently:

```bash
Rscript scripts/plot_splice2protein.R \
  --input results \
  --out results/figures \
  --format svg
```

See `docs/PLOTTING.md`.

## Structure-prediction preparation

Prepare translated splice forms for external prediction:

```bash
java -jar target/splice2protein.jar \
  --input /path/to/rmats \
  --gtf annotation.gtf \
  --fasta genome.fa \
  --out results \
  --structure-prep \
  --structure-format both
```

Outputs include:

```text
structure/structure_candidates.tsv
structure/alphafold_sequences.fasta
structure/alphafold3_inputs/*.json
```

Completed AlphaFold 3 results can be summarized with:

```bash
--structure-prep \
--alphafold-results /path/to/alphafold_results
```

This writes:

```text
structure/alphafold_summary.tsv
structure/alphafold_form_comparison.tsv
```

The imported form comparison is a confidence comparison, not an RMSD calculation or proof of structural disruption.

See `docs/STRUCTURE_PREDICTION.md`.

## Output casing

Splice2Protein-generated headers, consequence categories, statuses, severity labels, plotting labels, and command-line summaries use lowercase.

Canonical event labels remain uppercase:

```text
SE
MXE
RI
A3SS
A5SS
```

Source biological identifiers and protein sequences retain canonical case.

## Validation

Run:

```bash
mvn clean package && ./smoke_test.sh
```

The current suite exercises the generic pipeline, SUPPA2 input, LeafCutter projection, partial-CDS/phase-aware behavior, plot-script syntax, structure preparation, and AlphaFold confidence import.

See `VALIDATION.md` for what is tested and what still requires biological benchmarking.

## Citation

```bash
java -jar target/splice2protein.jar --citation
```

Current software citation:

> Boateng-Sarfo G. Splice2Protein: transcript-aware reconstruction and prediction of protein consequences from alternative splicing. Version 1.2.1, 2026.

Users should also cite upstream methods used in their workflow, such as rMATS, LeafCutter, SUPPA2, or Salmon.

## Scientific interpretation

Splice2Protein predicts potential transcript, protein, and optional structure-prediction consequences from RNA-splicing data.

Predicted proteins and predicted structures are hypotheses rather than evidence that the protein is translated, stable, or functional. Long-read RNA sequencing, Ribo-seq, proteomics, structural experiments, or targeted functional assays can provide orthogonal support.
