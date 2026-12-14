# Development validation for Splice2Protein 1.2.1

## Purpose

This document records the automated development checks currently bundled with Splice2Protein 1.2.1 and separates those checks from biological benchmarking.

The regression suite is intended to catch software regressions in input handling, transcript/protein reconstruction wiring, partial-CDS behavior, plotting-script syntax, structure-preparation output, and AlphaFold confidence import.

It is not a substitute for biological validation against trusted annotations or experimental evidence.

## Build validation

The project supports both Maven and a JDK-only build.

### Maven

```bash
mvn clean package
```

Expected artifact:

```text
target/splice2protein.jar
```

The Maven build compiles the Java source with Java release 17.

### JDK-only build

```bash
./build.sh
```

The JDK-only build compiles with:

```text
javac --release 17
```

and packages the same stable JAR name:

```text
target/splice2protein.jar
```

The core v1.2.1 runtime is designed without third-party Java runtime-library dependencies.

## Regression suite

Run:

```bash
./smoke_test.sh
```

The current suite performs the checks below.

### 1. Generic TSV end-to-end smoke test

The test creates a synthetic indexed FASTA, a small GTF, and a generic skipped-exon (`SE`) event.

It verifies generation of:

```text
splice_protein_consequences.tsv
transcript_prioritization.tsv
predicted_proteins.fasta
run_metadata.tsv
structure/structure_candidates.tsv
structure/alphafold_sequences.fasta
structure/alphafold3_inputs/
```

It also verifies:

- successful generic-event processing;
- expected comparison/event identity in the consequence table;
- automatic citation output after a successful run;
- standalone `--citation` output;
- software version text.

Expected message:

```text
Smoke test passed.
```

### 2. SUPPA2 input regression test

The suite creates a synthetic SUPPA2 local-event `.dpsi` file and verifies:

```text
splice_protein_consequences.tsv
suppa2_projection.tsv
```

It confirms that the synthetic event is projected as an `SE` event and that the projection diagnostic reports a successful projection.

Expected message:

```text
SUPPA2 input regression test passed.
```

### 3. LeafCutter projection regression test

The suite creates synthetic paired LeafCutter files:

```text
test_cluster_significance.txt
test_effect_sizes.txt
```

and verifies annotation-aware projection to a skipped-exon event.

It checks:

```text
splice_protein_consequences.tsv
leafcutter_projection.tsv
```

and verifies the projected event identity/gene annotation.

LeafCutter discovery also ignores filesystem metadata such as macOS `._*` sidecar files so they are not parsed as biological input.

Expected message:

```text
LeafCutter input regression test passed.
```

### 4. Partial-CDS / phase-aware regression test

The suite creates a transcript annotated with incomplete CDS/transcript tags and non-zero CDS phases.

It verifies that a local skipped-exon event can still be classified as:

```text
in_frame_deletion
```

with:

```text
cds_nt_length_difference = -135
frame_preserved_by_length = true
cds_completeness = partial_cds_both
translation_confidence = partial_cds_both
nmd_assessable = false
transcript_support_level = 5
protein_id = PROT_PARTIAL
first_cds_phase = 1
cds_phase_chain_consistent = true
```

It also verifies that confident NMD values are not emitted when translation boundaries are unresolved and that an incomplete 5-prime CDS does not produce a full predicted protein FASTA sequence.

Expected message:

```text
Partial-CDS regression test passed.
```

### 5. Plotting-script syntax check

When `Rscript` is available, the suite parses:

```text
scripts/plot_splice2protein.R
```

to catch R syntax errors.

Expected message:

```text
plot script syntax test passed.
```

This is a syntax check, not a visual-regression test and not a test of every output format/palette.

### 6. Version check

The suite verifies:

```bash
java -jar target/splice2protein.jar --version
```

returns:

```text
splice2protein 1.2.1
```

### 7. AlphaFold 3 confidence-import regression test

The suite constructs synthetic AlphaFold-style result directories for the two splice forms and verifies import to:

```text
structure/alphafold_summary.tsv
structure/alphafold_form_comparison.tsv
```

The synthetic summaries exercise fields including:

```text
ptm
chain_ptm
ranking_score
fraction_disordered
has_clash
atom_plddts / mean_atom_plddt
```

The form-comparison output is explicitly checked for:

```text
confidence_comparison_only
```

to prevent the confidence summary from being represented as a direct structural-disruption measurement.

Expected message:

```text
alphafold import regression test passed.
```

## Expected full regression output

A successful current run reports:

```text
Smoke test passed.
SUPPA2 input regression test passed.
LeafCutter input regression test passed.
Partial-CDS regression test passed.
plot script syntax test passed.
alphafold import regression test passed.
```

The plotting line is conditional on `Rscript` being available.

## What the current automated suite does not yet prove

The current repository does not contain a comprehensive JUnit biological test suite.

The synthetic smoke/regression tests do not yet exhaustively validate:

- every event class (`SE`, `A5SS`, `A3SS`, `MXE`, `RI`) in every adapter;
- plus- and minus-strand reconstruction for every event type;
- all rMATS JC/JCEC/AUTO/BOTH combinations;
- broad chromosome/contig naming edge cases;
- transcript reconstruction across a large trusted annotation benchmark;
- exact agreement with canonical reference proteins at scale;
- NMD prediction against experimental NMD measurements;
- protein production or protein stability;
- functional effects;
- AlphaFold structural similarity/RMSD;
- plot appearance across every graphics backend.

These remain separate validation tasks.

## Recommended release-quality biological validation

A stronger benchmark should include curated events spanning:

```text
SE
A5SS
A3SS
MXE
RI
```

on both strands and should compare reconstructed transcript/protein consequences against trusted reference annotations.

Recommended checks include:

1. event-coordinate interpretation against the upstream caller;
2. compatible-transcript mapping against the GTF;
3. exon ordering and strand handling;
4. CDS phase/frame propagation;
5. reconstructed coding sequence;
6. translated protein sequence versus a trusted reference where applicable;
7. local in-frame versus frameshift classification;
8. start/stop disruption behavior;
9. NMD assessability and heuristic behavior;
10. consistency across transcript-prioritization modes.

## Real-data validation strategy

For real datasets:

1. run one comparison with standard filtering;
2. record event counts entering and leaving each processing stage;
3. inspect mapping/projection diagnostics;
4. manually validate representative events from every supported class;
5. compare a subset of reconstructed proteins with GENCODE/Ensembl reference translations;
6. compare transcript-prioritization modes (`all`, `primary`, `annotation`, `expression`, `top3`) as a sensitivity analysis;
7. only then scale to the full cohort.

## Scientific interpretation boundary

Passing the regression suite establishes that the tested software paths behave as expected on the synthetic fixtures.

It does not establish that a predicted splice-derived protein is produced in vivo.

Orthogonal biological validation can include long-read RNA sequencing, Ribo-seq, proteomics, targeted mass spectrometry, Western blotting, isoform-specific assays, or experimental structural measurements.

## All-event-type synthetic truth-set validation

Splice2Protein includes an additional synthetic biological truth set under:

`validation/all_event_types/`

Run:

`bash validation/all_event_types/run.sh`

The truth set validates all five canonical event classes on both transcript strands:

| Event class | `+` strand | `-` strand |
|---|---:|---:|
| SE | pass | pass |
| A5SS | pass | pass |
| A3SS | pass | pass |
| MXE | pass | pass |
| RI | pass | pass |

The fixtures use independently defined expected transcript and protein sequences rather
than deriving expected outputs from the Splice2Protein implementation.

The validator checks exact event and strand identity, splice-form names, transcript
nucleotide lengths, coding-nucleotide differences, frame preservation, translation
status, protein lengths, protein FASTA sequences, consequence classifications,
consequence severity, transcript selection, CDS completeness, CDS phase-chain
consistency, and absence of failed events.

Current expected consequences are:

- SE: `in_frame_deletion`, -9 nt
- A5SS: `in_frame_deletion`, -3 nt
- A3SS: `in_frame_deletion`, -3 nt
- MXE: `in_frame_insertion`, +3 nt
- RI: `in_frame_insertion`, +6 nt

Each result is tested independently on both `+` and `-` strands.

This first truth-set layer primarily validates event geometry, strand orientation,
isoform reconstruction, translation, coding-length differences, and in-frame
consequence classification.

It does not yet constitute exhaustive validation of frameshift, NMD, start-codon,
stop-loss, UTR-only, or other boundary-condition behavior. Those cases form the
next-stage validation layer.

## Consequence-classification edge-case truth set

A second synthetic truth set is maintained under:

`validation/consequence_edge_cases/`

Run:

`bash validation/consequence_edge_cases/run.sh`

This suite complements the all-event-type geometry truth set by testing consequence
classification and classifier precedence.

Current validated cases include:

| Case | Expected consequence |
|---|---|
| frameshift | `frameshift` |
| premature stop meeting NMD rule | `predicted_nmd` |
| start-codon removal | `start_codon_disruption` |
| stop-codon removal | `possible_stop_loss_or_extended_orf` |
| 5' UTR event, `+` strand | `utr_only` |
| 5' UTR event, `-` strand | `utr_only` |
| 3' UTR event, `+` strand | `utr_only` |
| 3' UTR event, `-` strand | `utr_only` |
| splice change without protein alteration | `no_predicted_protein_change` |
| partial 5' CDS | `in_frame_deletion` |
| partial 3' CDS | `in_frame_deletion` |
| partial CDS at both ends | `in_frame_deletion` |
| equal-length coding replacement | `in_frame_sequence_change` |

The validation checks exact expected output fields and independently specified protein
sequences where translation is assessable.

The suite also verifies important classification precedence rules:

- predicted NMD takes precedence over a generic frameshift label when the reconstructed
  premature termination codon satisfies the implemented NMD criterion;
- partial-CDS events are classified from the locally resolvable coding change rather
  than being overinterpreted as stop-loss events;
- UTR location takes precedence over downstream protein-change classification.

Together with `validation/all_event_types/`, the synthetic validation suite now tests
both canonical splice-event reconstruction and major protein-consequence
classification paths.

These synthetic tests do not replace validation against real annotated transcripts,
known reference proteins, experimentally supported isoforms, or independent biological
datasets.

## Real-reference GENCODE protein validation

A third validation layer uses matched real-reference annotation, genome sequence, and
official protein translations.

The current validation was performed with:

- GENCODE v49 human annotation;
- GRCh38 primary-assembly genome FASTA;
- GENCODE v49 protein-coding transcript translations.

The suite is maintained under:

`validation/real_reference/`

Run:

`bash validation/real_reference/run.sh`

The validator selects a deterministic panel of 30 complete protein-coding transcripts:

| Transcript complexity | `+` strand | `-` strand |
|---|---:|---:|
| simple, 3-5 exons | 5 | 5 |
| moderate, 6-10 exons | 5 | 5 |
| complex, >=11 exons | 5 | 5 |

The selected transcripts span proteins from small multi-exon proteins through complex
transcripts including proteins greater than 1,000 amino acids.

For every candidate transcript, an independent Python implementation first reconstructs
the native transcript directly from the reference genome and GTF. A transcript is
admitted to the panel only when that independently reconstructed protein exactly matches
the official GENCODE protein translation.

Splice2Protein is then run against a mini-GTF containing only the selected transcript
models. The native inclusion form generated by Splice2Protein is compared against both
independent references.

The strict validation criterion is:

`Splice2Protein protein == independent genome/GTF protein == official GENCODE protein`

Current result:

**30 of 30 tested transcripts passed with exact amino-acid sequence identity.**

This included:

- 15 positive-strand transcripts;
- 15 negative-strand transcripts;
- 10 simple transcript models;
- 10 moderate-complexity transcript models;
- 10 complex transcript models.

The real-reference layer therefore provides direct validation of native transcript
reconstruction, strand orientation, genomic sequence extraction, CDS/start-codon
interpretation, and protein translation on real GENCODE transcript structures.

This validation does not by itself establish the biological correctness of every
splice-altered isoform produced from real differential-splicing datasets. Validation of
real observed alternative-splicing events is maintained as a separate next-stage test.

## Real observed rMATS event validation

A fourth validation layer tests Splice2Protein against real experimentally observed
alternative-splicing events.

A private local human rMATS JCEC dataset was used for development QA with fixed
significance criteria. The underlying dataset, selected event rows, and derived
event-level outputs are not distributed with this repository.

- FDR <= 0.05
- absolute IncLevelDifference >= 0.10

The validation suite is maintained under:

`validation/real_rmats_events/`

Run:

`bash validation/real_rmats_events/run.sh`

A deterministic panel of 30 clean coding events was selected:

| Event type | Events |
|---|---:|
| SE | 10 |
| A5SS | 5 |
| A3SS | 5 |
| MXE | 5 |
| RI | 5 |
| **Total** | **30** |

Each selected event was required to map cleanly to a complete GENCODE v49
protein-coding transcript. The native transcript was independently reconstructed from
GRCh38 and required to reproduce the official GENCODE protein before the event was
accepted into the truth set.

For each event, both splice forms were then reconstructed independently from the raw
rMATS coordinates, GENCODE transcript structure, and GRCh38 genomic sequence.

Splice2Protein was run separately through its native rMATS JCEC adapter using the same
30 raw event rows.

Current result:

**30 of 30 real rMATS events matched the independently reconstructed truth set.**

Exact agreement was obtained for:

- 10/10 SE events;
- 5/5 A5SS events;
- 5/5 A3SS events;
- 5/5 MXE events;
- 5/5 RI events.

Both reconstructed protein sequences and predicted consequence classifications matched
for every tested event.

The independently derived consequence set contained:

- 12 `in_frame_deletion` events;
- 3 `in_frame_insertion` events;
- 15 `predicted_nmd` events.

This layer directly validates the rMATS JCEC input adapter, event-coordinate
interpretation, real-transcript splice-form reconstruction, protein translation, coding
length differences, frame assessment, NMD prediction, and final consequence
classification on experimentally observed splicing calls.

The result remains a curated benchmark rather than exhaustive validation of every
possible real-world annotation or event configuration.

## GENCODE isoform-pair benchmark

This layer measures reconstruction accuracy at scale against GENCODE's own proteins. It is
maintained under:

`validation/gencode_isoform_pairs/`

Run:

`bash validation/gencode_isoform_pairs/run.sh GTF GENOME_FA PROTEIN_FA`

For every gene, the benchmark finds ordered pairs of complete, independently verified transcripts
(A, B) that share the annotated start codon and differ by exactly one SE, A5SS, A3SS, MXE or RI event.
Splice2Protein is given transcript A and the event; the protein it reconstructs must equal B's official
GENCODE protein residue for residue. The same events are supplied as generic TSV, rMATS tables and SUPPA2
event IDs, so each input path's coordinate convention is tested too.

Results are reported by event type, strand and input format, with Wilson 95% confidence intervals. Failures
are split into a different protein and no result. The benchmark also compares each consequence label with
the annotated kind of change (same or moved stop codon), and each NMD call with B's GENCODE biotype. A
negative control (rMATS starts shifted by one base) must fail, which shows the benchmark can detect a
coordinate error.

Result on the official GENCODE v49 files (comprehensive annotation, GRCh38 primary assembly,
pc_translations): 202,026 transcripts admitted, 8,744 pairs, 5,762 of them protein-changing.

| Event | + strand | - strand |
|---|---:|---:|
| SE | 1,356 | 1,166 |
| A5SS | 870 | 904 |
| A3SS | 1,494 | 1,472 |
| MXE | 648 | 562 |
| RI | 127 | 145 |

| Input | Reconstructed | 95% CI | Different protein | No result |
|---|---:|---|---:|---:|
| generic | 8,744 (100%) | 99.96-100% | 0 | 0 |
| rMATS | 8,744 (100%) | 99.96-100% | 0 | 0 |
| SUPPA2 | 8,674 (99.20%) | 98.99-99.37% | 0 | 70 |

The 70 SUPPA2 pairs come from 19 A5SS/A3SS events whose two junctions fit more than one annotated exon pair.
They are reported as unresolved rather than guessed.

The consequence label agreed with the annotated kind of change for 8,020 of 8,020 pairs not labelled
`predicted_nmd` (generic and rMATS input; 7,950 of 7,950 for SUPPA2). For every reconstructed target,
`alternative_form_annotated_transcripts` named the target transcript.

Of 890 targets annotated `nonsense_mediated_decay`, 888 were predicted NMD-sensitive; the other 2 (OS9) stop 49 nt
before the last exon-exon junction, below the rule's threshold. Of 7,854 `protein_coding` targets, 28 were predicted
NMD-sensitive.

The negative control reconstructed about 16% of pairs.

Developing the benchmark found three classification errors, now fixed:

- a splice site that breaks a stop codon split across an exon junction was labelled `utr_only` (ACADM, CACNA1A);
- an MXE just before a stop codon that starts the next exon was labelled an extension (RPS24);
- an MXE exon carrying the stop codon was labelled a substitution (POMK).

The benchmark tests reconstruction, coordinate conventions, transcript matching, translation and labelling
against independent truth. It does not test whether an event is real or which transcript a sample expresses.
