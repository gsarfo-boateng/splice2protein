# Splice2Protein

[![Version](https://img.shields.io/badge/version-1.1.0-blue.svg)](#citation)
[![Java](https://img.shields.io/badge/Java-8%2B-orange.svg)](#installation)
[![License](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)

<img width="1055" height="1491" alt="Splice2Protein" src="https://github.com/user-attachments/assets/4710ddf7-90ed-4adb-add1-c7ef378b2561" />

# Splice2Protein

Splice2Protein connects differential alternative-splicing events to predicted transcript and protein consequences.

The program maps an event to compatible annotated transcripts, optionally uses Salmon transcript abundance to choose a biologically supported transcript, reconstructs competing transcript forms, translates them, and reports transcript-aware protein consequences.

## version

current source release: **1.2.1**

## runtime requirements

core analysis requires:

- java 17 or newer
- reference genome fasta
- matching `.fai` index
- transcript annotation gtf

there are no third-party java runtime libraries.

optional plotting requires `Rscript` with `ggplot2`, `readr`, and `dplyr`.

alphafold is optional and external. splice2protein does not bundle or run alphafold itself.

## build

standard intellij/maven workflow:

```bash
mvn clean package
```

portable full-source build:

```bash
./build.sh
```

both create:

```text
target/splice2protein.jar
```

run the regression tests with:

```bash
./smoke_test.sh
```

see `docs/DEVELOPMENT.md`.

## basic run

```bash
java -jar target/splice2protein.jar --input /path/to/rmats/comparison --gtf annotation.gtf --fasta genome.fa  --format rmats --count-mode jcec --fdr 0.05 --dpsi 0.10 --transcript-priority annotation --out results
```

## plotting

figures can be requested directly from the analysis:

```bash
--plot-format svg
--plot-format pdf
--plot-format png
--plot-format html
--plot-format all
```

plot colors are customizable:

```bash
--plot-palette splice2protein
--plot-palette okabe_ito
--plot-palette viridis
--plot-palette custom --plot-colors "#1F77B4,#FF7F0E,#2CA02C,#D62728,#9467BD"
```

example:

```bash
java -jar target/splice2protein.jar --input rmats --gtf annotation.gtf --fasta genome.fa --out results --plot-format all
```

or regenerate plots independently:

```bash
Rscript scripts/plot_splice2protein.R --input results --out results/figures --format svg
```

see `docs/PLOTTING.md`.

## structure-prediction preparation

prepare translated splice forms for external structure prediction:

```bash
java -jar target/splice2protein.jar --input rmats --gtf annotation.gtf --fasta genome.fa --out results --structure-prep --structure-format both
```

outputs include:

```text
structure/structure_candidates.tsv
structure/alphafold_sequences.fasta
structure/alphafold3_inputs/*.json
```

completed alphafold 3 results can be summarized with:

```bash
--structure-prep --alphafold-results /path/to/alphafold_results
```

see `docs/STRUCTURE_PREDICTION.md`.

## core outputs

```text
splice_protein_consequences.tsv
transcript_prioritization.tsv
predicted_proteins.fasta
run_metadata.tsv
```

if `--interpro` is supplied:

```text
domain_hits.tsv
```

## output casing

splice2protein-generated headers, consequence categories, statuses, severity labels, plotting labels, and command-line summaries use lowercase.

canonical alternative-splicing event labels remain uppercase as `SE`, `MXE`, `RI`, `A3SS`, and `A5SS` so they retain the familiar event nomenclature used by common splicing tools.

source biological identifiers retain canonical case so they can be joined safely to external resources. examples include gene symbols such as `POFUT2`, ensembl identifiers such as `ENST00000451615`, and one-letter protein sequences.

## phase-aware and partial-cds handling

splice2protein preserves gtf cds phase and recognizes incomplete annotation tags including `cds_start_NF`, `cds_end_NF`, `mRNA_start_NF`, and `mRNA_end_NF`.

partial cds models can still support local splice-effect classification such as an in-frame deletion, but unresolved translation starts and incomplete cds ends are not forced into confident nmd or full-protein predictions.

## transcript-priority modes

```text
all
primary
expression
annotation
top3
```

`expression` requires a sample sheet and Salmon `quant.sf` files.

## supported event inputs

native input adapters:

```text
rmats
leafcutter
suppa2
splice2protein generic tsv
```

SUPPA2 local-event `.dpsi` input supports the canonical `SE`, `A5SS`, `A3SS`, `MXE`, and `RI` event classes. SUPPA2 `AF` and `AL` events are deliberately not projected because the current Splice2Protein consequence model is restricted to the five canonical event classes above. By default SUPPA2 p-values are BH-adjusted per comparison; use `--suppa-pvalue-mode as_is` when the supplied values are already corrected.

LeafCutter is intron-centric rather than exon-event-centric. Splice2Protein therefore uses the supplied GTF to conservatively project only annotation-resolvable `SE`, `A5SS`, and `A3SS` topologies. It does not infer `RI` from junction-only data, and unresolved or complex clusters are written to `leafcutter_projection.tsv` instead of being guessed.

see `docs/INPUT_FORMATS.md` and `GENERIC_INPUT_FORMAT.md` for details.

## citation

```bash
java -jar target/splice2protein.jar --citation
```

current software citation:

> Boateng-Sarfo G. Splice2Protein: transcript-aware reconstruction and prediction of protein consequences from alternative splicing. Version 1.2.1, 2026.

## scientific interpretation

splice2protein predicts potential transcript, protein, and optional structure-prediction consequences from rna-splicing data. predicted proteins and predicted structures are hypotheses rather than evidence that the protein is translated, stable, or functional. ribosome profiling, proteomics, long-read sequencing, structural experiments, or targeted validation can provide orthogonal support.


- normalized quoted rMATS identifiers before GTF lookup
- added JC/JCEC count-mode handling and `AUTO` de-duplication
- added mapping diagnostics
