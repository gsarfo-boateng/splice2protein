# Splice2Protein

**Transcript-aware reconstruction and prediction of protein consequences from alternative splicing**

[![Version](https://img.shields.io/badge/version-1.2.1-blue.svg)](#citation)
[![Java](https://img.shields.io/badge/Java-17%2B-orange.svg)](#requirements)
[![License](https://img.shields.io/badge/license-Apache--2.0-green.svg)](#license)

Splice2Protein is a command-line tool that turns differential alternative-splicing events into predicted
transcript and protein consequences. For each event it rebuilds both splice forms on an annotated transcript,
translates them, and reports what changes in the protein.

Splice2Protein supports:

- rMATS, SUPPA2 and LeafCutter results, and a caller-independent generic TSV;
- the five canonical event types: `SE`, `A5SS`, `A3SS`, `MXE` and `RI`;
- transcript choice from annotation, optionally with Salmon expression;
- reconstruction and translation of both splice forms;
- consequence classes such as frameshift, in-frame deletion or premature stop;
- NMD prediction for each form, with NMD-escape flags;
- domain and feature impact per event;
- figures and a standalone HTML report;
- AlphaFold 3 input preparation and confidence import.

```text
   ____        _ _          ___  ____            _       _
  / ___| _ __ | (_) ___ ___|__ \|  _ \ _ __ ___ | |_ ___(_)_ __
  \___ \| '_ \| | |/ __/ _ \ / /| |_) | '__/ _ \| __/ _ \ | '_ \
   ___) | |_) | | | (_|  __// /_|  __/| | | (_) | ||  __/ | | | |
  |____/| .__/|_|_|\___\___|____|_|   |_|  \___/ \__\___|_|_| |_|
        |_|

  splice event  --->  transcript reconstruction  --->  protein consequence

  inputs: rmats | suppa2 | leafcutter | generic
```

---

## Installation

### Requirements

Core analysis needs:

- Java 17 or newer;
- a transcript annotation GTF;
- the matching reference genome FASTA;
- its `.fai` index.

The core has no third-party Java runtime-library dependency. If the FASTA index is missing, create it once:

```bash
samtools faidx genome.fa
```

Optional components:

| Component | Needed for |
|---|---|
| `Rscript` with `ggplot2`, `readr`, `dplyr` | figures and the HTML report |
| Salmon `quant.sf` files | expression-aware transcript choice |
| HMMER or InterProScan | domains of every reconstructed protein |
| AlphaFold 3 (external) | structure prediction of selected protein forms |

### Build from source

Maven:

```bash
mvn clean package
```

JDK only:

```bash
./build.sh
```

Both create:

```text
target/splice2protein.jar
```

### Install

User-local installation:

```bash
bash install.sh
```

This writes `$HOME/.local/bin/splice2protein` and `$HOME/.local/lib/splice2protein/splice2protein.jar`. If
needed:

```bash
export PATH="$HOME/.local/bin:$PATH"
```

For an HPC environment where Java and Maven are provided through Apptainer:

```bash
bash scripts/install_splice2protein_hpc_apptainer.sh "$HOME/.local"
```

### Verify

```bash
splice2protein --version
```

Expected:

```text
splice2protein 1.2.1
```

---

## Quick start

```bash
splice2protein --help
```

Predict the protein consequences of significant rMATS events:

```bash
splice2protein --format rmats --input /path/to/rmats/comparison --gtf annotation.gtf --fasta genome.fa --count-mode jcec --fdr 0.05 --dpsi 0.10 --transcript-priority annotation --out results
```

Add figures, domain impact and structure-prediction inputs to the same run:

```bash
splice2protein ...  --plot-format all  --domains ensembl115_pfam.tsv --structure-prep
```

Print the citation:

```bash
splice2protein --citation
```

---

## Main capabilities

| Task | Input | Splice2Protein option |
|---|---|---|
| Protein consequence of splicing events | rMATS, SUPPA2, LeafCutter or generic TSV + GTF + genome FASTA | `--format`, `--input`, `--gtf`, `--fasta` |
| Event filtering | caller statistics | `--fdr`, `--dpsi`, `--leafcutter-dpsi`, `--count-mode` |
| Transcript choice | annotation, optional Salmon `quant.sf` | `--transcript-priority`, `--sample-sheet`, `--salmon-dir` |
| NMD prediction for each form | built in | always on |
| Domain and feature impact | BioMart export, HMMER `domtblout` or InterProScan TSV | `--domains`, `--hmmer-domtbl`, `--interpro` |
| Figures and HTML report | results + `Rscript` | `--plot-format`, `--plot-palette` |
| Structure-prediction preparation | results | `--structure-prep` |
| AlphaFold 3 confidence import | AlphaFold 3 output folder | `--alphafold-results` |
| Reconstruction benchmark | GENCODE GTF, genome FASTA, protein FASTA | `validation/gencode_isoform_pairs/run.sh` |

---

## Splice2Protein model

Splice2Protein follows a layered model:

```text
splicing event (rMATS / SUPPA2 / LeafCutter / generic)
      |
      v
compatible annotated transcripts
      |
      v
transcript choice (annotation, optional Salmon expression)
      |
      v
two splice forms: the annotated form and the reconstructed form
      |
      v
translation of each form
      |
      v
consequence class + NMD sensitivity of each form
      |
      v
domain impact (optional)
      |
      v
structure-prediction candidates (optional)
```

### The two forms

Every event is reported as a pair of forms. One form follows the annotated transcript exactly
(`reference_form`); the other is reconstructed by applying the event to it.

| Event | form1 | form2 |
|---|---|---|
| `SE` | `inclusion` | `skipping` |
| `A5SS`, `A3SS` | `long` | `short` |
| `MXE` | `exon1` | `exon2` |
| `RI` | `spliced` | `retained` |

### Direction of change

Callers measure dPSI for different forms and in different directions. Splice2Protein records both and puts
every caller on one scale:

| Caller | dPSI measures | Direction |
|---|---|---|
| rMATS | inclusion, long exon, retained intron; for minus-strand `MXE`, the 2nd exon | group 1 - group 2 |
| SUPPA2 | inclusion, long exon, retained intron, `exon1` | condition 2 - condition 1 |
| LeafCutter | inclusion, long exon | condition 2 - condition 1 |
| generic | declared in the file (`dpsi_form`, `dpsi_direction`) | declared |

`form1_dpsi_group2_minus_group1` is the change in form1 usage from group 1 to group 2 for every caller.
`nmd_form_dpsi_group2_minus_group1` gives the same for the NMD-sensitive form: positive means that the
NMD-sensitive form rises in group 2.

---

# Input formats

## 1. rMATS

```bash
splice2protein --format rmats --input /path/to/rmats/comparison --gtf annotation.gtf --fasta genome.fa --out results
```

- Reads the `*.MATS.JC.txt` and `*.MATS.JCEC.txt` tables of all five event types.
- `--count-mode auto|jcec|jc|both` (default `auto`, which prefers JCEC). `both` reports each event once, with
  JCEC statistics when it is significant in both tables.

## 2. SUPPA2

```bash
splice2protein --format suppa2 --input comparison.dpsi --gtf annotation.gtf --fasta genome.fa --out results
```

- Reads local-event `.dpsi` files for `SE`, `A5SS`, `A3SS`, `MXE` and `RI`.
- p-values are Benjamini-Hochberg adjusted per `.dpsi` file and comparison. Use `--suppa-pvalue-mode as_is`
  when they are already adjusted.
- Writes `suppa2_projection.tsv`. `AF` and `AL` events are not projected.

## 3. LeafCutter

```bash
splice2protein --format leafcutter --input /path/to/leafcutter/results --comparison-name A_vs_B \
  --gtf annotation.gtf --fasta genome.fa --out results
```

- Reads paired `*_cluster_significance.txt` and `*_effect_sizes.txt` files.
- Projects only clusters that resolve to an annotated `SE`, `A5SS` or `A3SS`. Retained introns are not
  inferred from junctions, and complex clusters are reported rather than guessed.
- `--leafcutter-dpsi` sets a separate cutoff, because junction-usage changes are smaller than exon PSI changes.
- Writes `leafcutter_projection.tsv`.

## 4. Generic TSV

```bash
splice2protein --format generic --input events.s2p.tsv --gtf annotation.gtf --fasta genome.fa --out results
```

The interchange format for any caller whose events can be written as `SE`, `A5SS`, `A3SS`, `MXE` or `RI`.
Coordinates are 1-based and inclusive. See [Generic TSV specification](docs/GENERIC_INPUT_FORMAT.md).

Event coordinates, GTF and FASTA must use the same assembly and chromosome naming (`chr1` versus `1`,
GRCh37 versus GRCh38). Coordinates are never converted between assemblies.

---

# Transcript choice

One event can fit several annotated transcripts. All compatible candidates are kept in
`transcript_prioritization.tsv`, and `--transcript-priority` chooses which are analysed:

| Mode | Analyses |
|---|---|
| `all` (default) | every compatible transcript |
| `annotation` | one transcript, chosen from annotation evidence |
| `primary` | the top-ranked transcript, using expression when available |
| `expression` | the top-ranked transcript with expression support (needs `--sample-sheet`, normally `--salmon-dir`) |
| `top3` | the three top-ranked transcripts |

Coding transcripts rank above NMD-annotated and non-coding ones. For `SE` and `MXE`, transcripts that join
the event's exon(s) to the caller's flanking exons rank next; `flanks_match` records the result. A transcript
has expression support when one group has a mean of at least `--min-tpm` TPM (default 1) and at least
`--min-replicates` samples (default 2) at that level.

Expression-aware example: [`examples/run_expression_aware.sh`](examples/run_expression_aware.sh). See
[transcript prioritization](docs/TRANSCRIPT_PRIORITIZATION.md).

---

# Consequence classes

Each event-transcript pair gets one consequence. Classes are tested in this order, and the first that applies
is reported:

| Consequence | Severity | Meaning |
|---|---|---|
| `noncoding_transcript` | unclassified | the transcript has no annotated CDS |
| `start_codon_disruption` | high | one form loses the annotated start codon |
| `predicted_nmd` | high | exactly one form is NMD-sensitive; `nmd_sensitive_form` names it |
| `utr_only` | low | the event lies wholly in a UTR and does not change NMD sensitivity |
| `possible_stop_loss_or_extended_orf` | high | no stop codon is reached, or the annotated stop is lost or bypassed |
| `no_predicted_protein_change` | low | the two proteins are identical |
| `frameshift` | high | the coding-length change is not a multiple of 3 |
| `in_frame_premature_stop` | high | the change is a multiple of 3 but the protein ends early |
| `in_frame_substitution` | moderate | a frame-preserving `MXE` swap |
| `in_frame_deletion`, `in_frame_insertion` | moderate | a plain in-frame loss or gain of coding sequence |
| `in_frame_sequence_change`, `altered_protein_sequence` | moderate | other protein changes |

In-frame labels are decided by the stop codon: when both forms stop at the same codon the change is
internal; when the event contains the annotated stop codon, the label follows the alternative protein.

GTF CDS phase is kept, and incomplete models (`cds_start_NF`, `cds_end_NF`, `mRNA_start_NF`, `mRNA_end_NF`)
are recognised. A protein is not translated from an incomplete 5' end, and NMD is not called when it cannot
be assessed.

---

# NMD prediction

Each form is tested with the 50-nt rule. In the form's cDNA:

```text
d = position of the last nucleotide before the last exon-exon junction
  - position of the first nucleotide of the stop codon

d > 50  ->  NMD-sensitive
```

| `nmd_status` | Meaning |
|---|---|
| `form1_only`, `form2_only` | the event changes NMD sensitivity; consequence is `predicted_nmd` |
| `both` | both forms are NMD-sensitive (for example, an annotated 3' UTR intron); classified by protein effect |
| `neither` | neither form is NMD-sensitive |
| `not_assessable` | NMD cannot be assessed, for example because the CDS is incomplete |

For a form called NMD-sensitive, `form1_nmd_escape_flags` and `form2_nmd_escape_flags` report positions where
premature stops often escape NMD (Lindeboom et al. 2016):

- `start_proximal_ptc`: the stop codon begins less than 200 coding nucleotides after the start codon;
- `long_exon_ptc`: the stop codon lies in an exon longer than 400 nt.

Flags do not change the call.

---

# Domain and feature impact

Each domain on one form is mapped onto the other form through the residues the two forms share: the
N-terminal prefix and, when the forms come back into frame, the C-terminal suffix.

| Status | Meaning |
|---|---|
| `retained` | every residue is shared and the change falls outside the domain |
| `altered` | shared residues on both sides of the change: residues deleted, inserted or substituted inside the domain |
| `truncated` | only an N-terminal or only a C-terminal part is shared |
| `lost` | no residue is shared |

A domain on form2 that is `lost_in_<form1>` is one the event adds to form2.

Domains can come from three sources, which can be combined:

| Source | Option | Covers |
|---|---|---|
| Annotated proteins (for example an Ensembl BioMart Pfam export) | `--domains` | annotated proteins, and reconstructed forms identical to another annotated isoform; no installation needed |
| HMMER with Pfam on `predicted_proteins.fasta` | `--hmmer-domtbl` | every reconstructed protein, including novel ones |
| InterProScan on `predicted_proteins.fasta` | `--interpro` | every reconstructed protein; also writes `domain_hits.tsv` |

`--domain-databases` selects member databases (default `Pfam`; `all` for every database). For GENCODE v49,
use Ensembl release 115.

Pfam domains of the annotated human proteins, then a run that uses them:

```bash
curl -sS -G 'https://sep2025.archive.ensembl.org/biomart/martservice' --data-urlencode 'query=<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" datasetConfigVersion="0.6"><Dataset name="hsapiens_gene_ensembl" interface="default"><Attribute name="ensembl_transcript_id_version"/><Attribute name="ensembl_peptide_id_version"/><Attribute name="pfam"/><Attribute name="pfam_start"/><Attribute name="pfam_end"/></Dataset></Query>' -o ensembl115_pfam.tsv

splice2protein ... --domains ensembl115_pfam.tsv
```

Pfam domains of every reconstructed protein:

```bash
curl -O https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz && gunzip Pfam-A.hmm.gz
hmmsearch --cut_ga --cpu 8 --domtblout pfam.domtbl -o /dev/null Pfam-A.hmm results/predicted_proteins.fasta
splice2protein ... --hmmer-domtbl pfam.domtbl
```

`alternative_form_annotated_transcripts` names any annotated transcript whose protein is identical to the
reconstructed form. See [domain and feature impact](docs/USER_MANUAL.md#12-domain-and-feature-impact).

---

# Figures

Figures are drawn after the analysis when `--plot-format` is given:

```bash
--plot-format svg | pdf | png | html | all
```

`all` writes SVG, PDF and PNG files and a standalone `splice2protein_report.html`. Generated figures:

```text
consequence_summary
severity_summary
consequence_by_event_type
transcript_ambiguity
dpsi_vs_protein_length_change
```

Palettes: `splice2protein` (default), `okabe_ito`, `viridis`, or `custom` with `--plot-colors
"#1F77B4,#FF7F0E,..."`. Use `--rscript` to point to a specific R.

Figures can be redrawn without rerunning the analysis:

```bash
Rscript scripts/plot_splice2protein.R --input results --out results/figures --format pdf
```

See [plotting](docs/PLOTTING.md).

---

# Structure prediction

Splice2Protein does not bundle or run AlphaFold. It prepares jobs for an external AlphaFold 3 installation and
reads the results back.

## 1. Prepare candidates

```bash
splice2protein ... --structure-prep
```

| Option | Default | Meaning |
|---|---|---|
| `--structure-format` | `both` | `fasta`, `alphafold3` or `both` |
| `--structure-min-aa` | `30` | shortest protein to model |
| `--structure-seeds` | `1` | model seeds written into each AlphaFold 3 job |
| `--structure-include-nmd` | off | also model events predicted to cause NMD |

`structure_priority` ranks candidates by how much a model of the two forms can show. In-frame deletions,
insertions and substitutions rank highest, because both forms keep their register. Events that change only a
UTR, leave the protein unchanged, have a partial CDS or give a protein below the length threshold are not
structure-ready.

## 2. Run AlphaFold 3

```bash
python run_alphafold.py --input_dir results/structure/alphafold3_inputs --output_dir alphafold_results
```

AlphaFold 3 installation, model parameters, databases, hardware and terms of use are the responsibility of the
AlphaFold installation.

## 3. Import the results

Rerun with the same inputs plus:

```bash
--structure-prep --alphafold-results /path/to/alphafold_results
```

`alphafold_summary.tsv` reports pTM, pLDDT, fraction disordered and clashes for each form.
`alphafold_form_comparison.tsv` compares the two forms. Because the forms differ in length, it also reports:

- mean pLDDT over the residues the two forms share;
- mean pLDDT over the residues unique to each form;
- the C-alpha RMSD of the shared residues after optimal superposition.

These columns describe model confidence and model geometry only. A confident model is not evidence that a
form is produced or folds stably. See [structure prediction](docs/STRUCTURE_PREDICTION.md).

---

# Primary outputs

| File | Contents |
|---|---|
| `splice_protein_consequences.tsv` | one row per event and transcript: both forms, consequence, severity, NMD, dPSI orientation, domain summary |
| `transcript_prioritization.tsv` | every compatible transcript, its ranking evidence and whether it was selected |
| `predicted_proteins.fasta` | both protein forms of every event, when translation is supported |
| `run_metadata.tsv` | version, input mode, thresholds, reference paths and settings |
| `suppa2_projection.tsv`, `leafcutter_projection.tsv` | how each SUPPA2 or LeafCutter event was projected, or why not |
| `domain_impact.tsv` | one row per domain on either form, with its status in the other form |
| `domain_hits.tsv` | normalised InterProScan matches |
| `figures/` | figures, and `splice2protein_report.html` with `--plot-format html` or `all` |
| `structure/` | `structure_candidates.tsv`, AlphaFold 3 inputs, and the imported confidence tables |

Column definitions: [user manual, section 11](docs/USER_MANUAL.md#11-core-outputs).

---

# Testing and validation

Run the regression suite and the behaviour tests:

```bash
mvn clean package && ./smoke_test.sh
```

The suite covers generic, SUPPA2 and LeafCutter input, partial-CDS handling, plotting-script syntax,
structure preparation, AlphaFold 3 import on constructed outputs, and 86 behaviour checks of the
consequence, NMD, dPSI-orientation, transcript-choice and domain rules.

Further truth sets are kept under `validation/`:

| Suite | Tests |
|---|---|
| `all_event_types` | every event type on both strands against constructed truth |
| `consequence_edge_cases` | consequence classes and their order, UTR and partial-CDS cases |
| `real_reference` | a 30-transcript panel against official GENCODE translations |
| `real_rmats_events` | significant rMATS events against a matched genome, annotation and protein reference |
| `gencode_isoform_pairs` | reconstruction accuracy at genome scale |

## GENCODE isoform-pair benchmark

For every gene, the benchmark finds pairs of complete GENCODE transcripts that share a start codon and differ
by exactly one `SE`, `A5SS`, `A3SS`, `MXE` or `RI` event. Splice2Protein is given one transcript and the event,
and must rebuild the other transcript's official protein residue for residue.

```bash
bash validation/gencode_isoform_pairs/run.sh GTF GENOME_FA PC_TRANSLATIONS_FA
```

Result on GENCODE v49 (8,744 pairs, both strands, all five event types):

| Input | Reconstructed | 95% CI | Different protein | No result |
|---|---:|---|---:|---:|
| generic | 8,744 (100%) | 99.96-100% | 0 | 0 |
| rMATS | 8,744 (100%) | 99.96-100% | 0 | 0 |
| SUPPA2 | 8,674 (99.20%) | 98.99-99.37% | 0 | 70 |

- The 70 SUPPA2 pairs come from 19 `A5SS`/`A3SS` events whose two junctions fit more than one annotated exon
  pair. They are left unresolved rather than guessed.
- Consequence labels agreed with the annotated kind of change for 8,020 of 8,020 pairs (7,950 of 7,950 for
  SUPPA2).
- 888 of 890 targets annotated `nonsense_mediated_decay` were predicted NMD-sensitive.
- A negative control, with every rMATS start shifted by one base, reconstructed about 16% of pairs.

The benchmark tests reconstruction, coordinate conventions, transcript matching, translation and labelling
against independent truth. It does not test whether an event is real or which transcript a sample expresses.
See [validation](docs/VALIDATION.md).

---

# Current boundaries

Splice2Protein 1.2.1 has these intentional boundaries:

- each event is applied to an annotated transcript; when `flanks_match` is `false`, the reconstructed form keeps
  that transcript's flanking exons rather than the caller's;
- LeafCutter clusters are projected only when they resolve to an annotated `SE`, `A5SS` or `A3SS`;
- SUPPA2 `AF` and `AL` events are not projected;
- NMD uses the 50-nt rule; escape flags are reported but do not change the call;
- proteins are not translated from an incomplete 5' end, and NMD is not called for incomplete CDS models;
- with `--domains` alone, domains gained by a novel reconstructed protein are not detected; use
  `--hmmer-domtbl` or `--interpro` for that;
- AlphaFold is external; Splice2Protein writes and reads the local AlphaFold 3 formats only, not the AlphaFold
  Server formats;
- coordinates are never converted between genome assemblies.

---

# Documentation

- [User manual](docs/USER_MANUAL.md)
- [Documentation index](docs/README.md)
- [Input formats](docs/INPUT_FORMATS.md)
- [Generic TSV specification](docs/GENERIC_INPUT_FORMAT.md)
- [Transcript prioritization](docs/TRANSCRIPT_PRIORITIZATION.md)
- [Plotting](docs/PLOTTING.md)
- [Structure prediction](docs/STRUCTURE_PREDICTION.md)
- [Validation](docs/VALIDATION.md)
- [Architecture](docs/ARCHITECTURE.md)
- [Development](docs/DEVELOPMENT.md)

---

# Citation

```bash
splice2protein --citation
```

Please cite:

> **Boateng-Sarfo G. Splice2Protein: transcript-aware reconstruction and prediction of protein consequences
> from alternative splicing. Version 1.2.1, 2026.**

A machine-readable citation is provided in [`CITATION.cff`](CITATION.cff).

Please also cite the upstream methods used in your workflow, such as rMATS, SUPPA2, LeafCutter, Salmon,
HMMER, InterProScan or AlphaFold.

---

# License

Splice2Protein is distributed under the Apache License 2.0. See [`LICENSE`](LICENSE).

---

# Scientific interpretation

Splice2Protein reports computational predictions from transcript annotation, sequence reconstruction and
splicing evidence. Predicted proteins, NMD outcomes, domain changes and structure-prediction differences are
hypotheses, not proof that a protein is made, stable, structurally altered or functional. Long-read RNA-seq,
Ribo-seq, proteomics, structural experiments or targeted functional assays can strengthen the interpretation.
