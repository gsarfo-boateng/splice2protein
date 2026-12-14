# Splice2Protein

[![Version](https://img.shields.io/badge/version-1.2.1-blue.svg)](#citation)
[![Java](https://img.shields.io/badge/Java-17%2B-orange.svg)](#requirements)
[![License](https://img.shields.io/badge/license-Apache--2.0-green.svg)](LICENSE)

```text
   ____        _ _          ___  ____            _       _
  / ___| _ __ | (_) ___ ___|__ \|  _ \ _ __ ___ | |_ ___(_)_ __
  \___ \| '_ \| | |/ __/ _ \ / /| |_) | '__/ _ \| __/ _ \ | '_ \
   ___) | |_) | | | (_|  __// /_|  __/| | | (_) | ||  __/ | | | |
  |____/| .__/|_|_|\___\___|____|_|   |_|  \___/ \__\___|_|_| |_|
        |_|

  splice event  --->  transcript reconstruction  --->  protein consequence
```

**Splice2Protein** connects differential alternative-splicing events to predicted
transcript and protein consequences.

It maps events to compatible annotated transcripts, optionally prioritizes transcripts
with annotation and Salmon abundance evidence, reconstructs competing splice forms,
predicts protein consequences, and can prepare selected proteins for external structure
prediction.

## Highlights

- Native input adapters for **rMATS**, **LeafCutter**, and **SUPPA2**
- Caller-independent **generic TSV** interface
- Canonical event support: `SE`, `A5SS`, `A3SS`, `MXE`, `RI`
- Transcript prioritization with annotation and optional **Salmon** expression
- partial-CDS-aware consequence prediction (CDS phase is recorded and its chain checked; translation is not attempted from an incomplete 5' end)
- Predicted protein FASTA output
- Optional **InterProScan** normalization
- Optional plotting in SVG, PDF, PNG, and HTML
- External structure-prediction preparation and **AlphaFold 3 confidence import**
- Dependency-free Java core for portable workstation/HPC use

## Requirements

Core analysis requires:

- Java 17 or newer
- reference genome FASTA
- matching FASTA `.fai` index
- matching transcript annotation GTF

The v1.2.1 core has no third-party Java runtime-library dependency.

Optional plotting requires `Rscript` with:

```text
ggplot2
readr
dplyr
```

AlphaFold is optional and external. Splice2Protein does not bundle or execute AlphaFold.

## Build and test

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

Verify:

```bash
java -jar target/splice2protein.jar --version
```

Expected:

```text
splice2protein 1.2.1
```

## Install

User-local installation:

```bash
bash install.sh
```

If needed:

```bash
export PATH="$HOME/.local/bin:$PATH"
```

For an HPC environment where Java/Maven are provided through Apptainer:

```bash
bash scripts/install_splice2protein_hpc_apptainer.sh "$HOME/.local"
```

## Quick start

```bash
splice2protein --format rmats --input /path/to/rmats/comparison --gtf annotation.gtf --fasta genome.fa --count-mode jcec --fdr 0.05 --dpsi 0.10 --transcript-priority annotation --out results
```

## Input adapters

```text
rmats
leafcutter
suppa2
generic
```

The consequence engine supports:

```text
SE
A5SS
A3SS
MXE
RI
```

SUPPA2 local-event `.dpsi` input supports those five event classes. By default,
SUPPA2 p-values are BH-adjusted per comparison; use `--suppa-pvalue-mode as_is`
when supplied values are already corrected.

LeafCutter is junction-centric. Splice2Protein conservatively projects only
annotation-resolvable `SE`, `A3SS`, and `A5SS` topologies; unresolved or complex
clusters are reported rather than guessed.

See:

- [Input formats](docs/INPUT_FORMATS.md)
- [Generic TSV specification](docs/GENERIC_INPUT_FORMAT.md)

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

See [transcript prioritization](docs/TRANSCRIPT_PRIORITIZATION.md).

## Core outputs

```text
splice_protein_consequences.tsv
transcript_prioritization.tsv
predicted_proteins.fasta
run_metadata.tsv
```

Caller-specific diagnostic outputs can include:

```text
suppa2_projection.tsv
leafcutter_projection.tsv
```

With a domain input (`--domains`, `--hmmer-domtbl` or `--interpro`):

```text
domain_impact.tsv
```

## Domain impact

Each domain is mapped from one protein form to the other through their shared residues and reported as
retained, altered, truncated or lost. Domains can come from three sources:

- the annotated proteins, for example an Ensembl BioMart Pfam export (`--domains`), with no installation;
- HMMER/Pfam run on `predicted_proteins.fasta` (`--hmmer-domtbl`), which also covers novel proteins;
- InterProScan (`--interpro`).

`alternative_form_annotated_transcripts` names any annotated transcript whose protein is identical to the
reconstructed form.

See [domain and feature impact](docs/USER_MANUAL.md#12-domain-and-feature-impact).

## Plotting

Examples:

```bash
--plot-format svg
--plot-format pdf
--plot-format png
--plot-format html
--plot-format all
```

Available palettes:

```text
splice2protein
okabe_ito
viridis
custom
```

See [plotting documentation](docs/PLOTTING.md).

## Structure prediction

Prepare selected translated splice forms for external structure prediction:

```bash
splice2protein --input /path/to/rmats --gtf annotation.gtf --fasta genome.fa --out results --structure-prep --structure-format both
```

Outputs include:

```text
structure/structure_candidates.tsv
structure/alphafold_sequences.fasta
structure/alphafold3_inputs/*.json
```

Completed AlphaFold 3 results can be summarized with:

```bash
--structure-prep --alphafold-results /path/to/alphafold_results
```

The imported form comparison reports confidence (pTM, pLDDT) for each form, plus the C-alpha RMSD of
the residues the forms share. It is not proof of structural disruption.

See [structure prediction preparation](docs/STRUCTURE_PREDICTION.md).

## Documentation

- [User manual](docs/USER_MANUAL.md)
- [Documentation index](docs/README.md)
- [Architecture](docs/ARCHITECTURE.md)
- [Validation](docs/VALIDATION.md)
- [Development](docs/DEVELOPMENT.md)

## Validation

Run:

```bash
mvn clean package && ./smoke_test.sh
```

The current regression suite exercises:

```text
generic end-to-end analysis
SUPPA2 input
LeafCutter projection
partial-CDS / phase-aware behavior
plot-script syntax
structure preparation
AlphaFold confidence import
```

Reconstruction accuracy against GENCODE's own proteins, by event type, strand and input format:

```bash
bash validation/gencode_isoform_pairs/run.sh GTF GENOME_FA PC_TRANSLATIONS_FA
```

See [VALIDATION.md](docs/VALIDATION.md) for the distinction between software regression
testing and biological benchmarking.

## Example

An expression-aware rMATS example is available at:

```text
examples/run_expression_aware.sh
```

## Citation

```bash
splice2protein --citation
```

Current software citation:

> Boateng-Sarfo G. Splice2Protein: transcript-aware reconstruction and prediction
> of protein consequences from alternative splicing. Version 1.2.1, 2026.

Users should also cite the upstream methods used in their workflow, such as rMATS,
LeafCutter, SUPPA2, Salmon, InterProScan, or AlphaFold as applicable.

## Scientific interpretation

Splice2Protein reports computational predictions derived from transcript annotation,
sequence reconstruction, and splicing evidence.

Predicted proteins, NMD-compatible outcomes, domain changes, and structure-prediction
differences are hypotheses rather than proof that a protein is translated, stable,
structurally altered, or functional. Orthogonal evidence such as long-read RNA
sequencing, Ribo-seq, proteomics, structural experiments, or targeted functional assays
can strengthen biological interpretation.
