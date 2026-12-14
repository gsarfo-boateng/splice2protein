# Splice2Protein 1.2.1 user manual

## 1. Overview

Splice2Protein is a Java command-line program that connects differential alternative-splicing events to predicted transcript and protein consequences.

The analysis workflow is:

1. read and filter alternative-splicing events;
2. map each event to compatible annotated transcripts;
3. optionally prioritize transcripts with annotation and Salmon abundance evidence;
4. reconstruct the competing transcript forms;
5. extract sequence from an indexed reference FASTA;
6. translate reconstructed coding sequence when translation boundaries are sufficiently resolved;
7. classify the predicted protein consequence;
8. write auditable transcript-, protein-, plotting-, annotation-, and optional structure-preparation outputs.

Splice2Protein predicts consequences from RNA-level splicing evidence. A predicted alternative protein is a hypothesis; it is not proof that the protein is translated, stable, localized, or functional.

## 2. Version and runtime requirements

Current program version:

```text
1.2.1
```

Core runtime requirements:

- Java 17 or newer;
- transcript annotation GTF;
- matching reference genome FASTA;
- matching FASTA index (`.fai`).

The v1.2.1 core has no third-party Java runtime-library dependency.

Optional plotting requires:

- `Rscript`;
- R packages `ggplot2`, `readr`, and `dplyr`.

Optional expression-aware transcript prioritization uses Salmon `quant.sf` files supplied by the user.

AlphaFold is external. Splice2Protein does not install or execute AlphaFold. It prepares selected protein sequences/AlphaFold 3 JSON jobs and can import selected AlphaFold 3 confidence outputs afterward.

## 3. Build

### Maven

```bash
mvn clean package
```

### JDK-only build

```bash
./build.sh
```

Both create:

```text
target/splice2protein.jar
```

Confirm the version:

```bash
java -jar target/splice2protein.jar --version
```

Expected:

```text
splice2protein 1.2.1
```

Run the bundled regression suite:

```bash
./smoke_test.sh
```

## 4. Installation

A user-local installation can be created with:

```bash
bash install.sh
```

The default prefix is:

```text
$HOME/.local
```

The installer writes:

```text
$HOME/.local/bin/splice2protein
$HOME/.local/lib/splice2protein/splice2protein.jar
```

If necessary:

```bash
export PATH="$HOME/.local/bin:$PATH"
```

Then:

```bash
splice2protein --help
```

## 5. Basic command

```bash
java -jar target/splice2protein.jar \
  --input /path/to/input \
  --gtf /path/to/annotation.gtf \
  --fasta /path/to/genome.fa \
  --out results
```

Required options:

| Option | Meaning |
|---|---|
| `-i`, `--input` | Caller-specific result file or directory |
| `--gtf` | Transcript annotation GTF |
| `--fasta` | Reference genome FASTA |
| `--out` | Output directory |

Core filtering defaults:

| Option | Default | Meaning |
|---|---:|---|
| `--fdr` | `0.05` | Maximum adjusted significance value |
| `--dpsi` | `0.10` | Minimum absolute delta PSI/effect size |
| `--leafcutter-dpsi` | `--dpsi` | Minimum absolute dPSI for LeafCutter input, whose junction-usage values are smaller than exon PSI changes |

## 6. Supported input formats

The `--format` option accepts:

```text
rmats
leafcutter
suppa2
generic
```

The default is `rmats`.

### 6.1 rMATS

Example:

```bash
splice2protein \
  --format rmats \
  --input /path/to/rmats/comparison \
  --gtf annotation.gtf \
  --fasta genome.fa \
  --count-mode jcec \
  --fdr 0.05 \
  --dpsi 0.10 \
  --out results
```

Supported canonical event classes:

```text
SE
A5SS
A3SS
MXE
RI
```

rMATS count modes:

```text
auto
jcec
jc
both
```

`auto` prefers JCEC when both JCEC and JC tables are available for the same event class. `both` keeps events
significant in either table and reports each event once, with its JCEC statistics when it is significant in both.

### 6.2 SUPPA2

Splice2Protein accepts SUPPA2 local-event `.dpsi` input.

Example:

```bash
splice2protein \
  --format suppa2 \
  --input comparison.dpsi \
  --gtf annotation.gtf \
  --fasta genome.fa \
  --out results
```

Supported local-event classes:

```text
SE
A5SS
A3SS
MXE
RI
```

By default, supplied SUPPA2 p-values are Benjamini-Hochberg adjusted per comparison before the `--fdr` filter is applied.

Use:

```bash
--suppa-pvalue-mode as_is
```

when the values supplied to Splice2Protein are already adjusted.

Projection diagnostics are written to:

```text
suppa2_projection.tsv
```

SUPPA2 `AF` and `AL` event classes are not projected by the current consequence model.

### 6.3 LeafCutter

LeafCutter is junction/intron-centric rather than exon-event-centric. Splice2Protein therefore performs conservative GTF-aware projection.

Example:

```bash
splice2protein \
  --format leafcutter \
  --input /path/to/leafcutter/results \
  --comparison-name A_vs_B \
  --gtf annotation.gtf \
  --fasta genome.fa \
  --out results
```

Recognized paired files use:

```text
*_cluster_significance.txt
*_effect_sizes.txt
```

Splice2Protein projects only annotation-resolvable:

```text
SE
A3SS
A5SS
```

It does not infer retained introns from junction-only LeafCutter data and does not guess unresolved/complex event topologies.

Projection diagnostics are written to:

```text
leafcutter_projection.tsv
```

Filesystem metadata such as macOS `._*` sidecar files is ignored during LeafCutter discovery.

### 6.4 Generic Splice2Protein TSV

The caller-independent generic format is selected with:

```bash
--format generic
```

Example:

```bash
splice2protein \
  --format generic \
  --input events.s2p.tsv \
  --gtf annotation.gtf \
  --fasta genome.fa \
  --out results
```

Generic event coordinates are 1-based and inclusive.

See:

```text
GENERIC_INPUT_FORMAT.md
```

for required columns and event-specific coordinate fields.

The generic adapter is the interchange path for callers that do not have a native adapter, provided their event geometry can be converted to `SE`, `A5SS`, `A3SS`, `MXE`, or `RI`.

## 7. Reference compatibility

The input event coordinates, GTF, FASTA, and FASTA index must refer to the same genome assembly and compatible annotation coordinate system.

Check for common problems such as:

```text
chr1 versus 1
GRCh37/hg19 versus GRCh38
different GENCODE/Ensembl annotation releases
```

Do not silently reinterpret coordinates across assemblies.

## 8. Transcript prioritization

One splicing event can be compatible with multiple annotated transcripts. Splice2Protein retains compatible candidates in an audit table and can restrict protein reconstruction to selected transcript models.

Modes:

```text
all
primary
expression
annotation
top3
```

### `all`

Analyze every compatible transcript.

### `primary`

Analyze the highest-ranked transcript. Expression evidence is used when available; if no candidate passes expression support, the best unsupported candidate can still be selected.

### `expression`

Analyze the highest-ranked expression-supported transcript. This mode requires:

```text
--sample-sheet
```

and normally:

```text
--salmon-dir
```

or explicit quantification paths in the sample sheet.

### `annotation`

Select one transcript using annotation evidence without requiring Salmon expression.

### `top3`

Analyze the three highest-ranked compatible transcripts.

Expression-aware example:

```bash
splice2protein \
  --format rmats \
  --input /path/to/rmats \
  --gtf annotation.gtf \
  --fasta genome.fa \
  --sample-sheet samples.tsv \
  --salmon-dir /path/to/salmon \
  --transcript-priority expression \
  --min-tpm 1 \
  --min-replicates 2 \
  --out results
```

Sample-sheet core columns:

```text
comparison
group
sample
```

When `--salmon-dir` is used, quantification is resolved as:

```text
<salmon-dir>/<sample>/quant.sf
```

See `TRANSCRIPT_PRIORITIZATION.md` for the ranking rules and audit columns.

## 9. GTF phase and partial-CDS handling

Splice2Protein preserves GTF CDS phase and recognizes incomplete-CDS/transcript tags including:

```text
cds_start_NF
cds_end_NF
mRNA_start_NF
mRNA_end_NF
```

Partial CDS models can still support local splice-effect classification when the local frame consequence is resolvable.

However, unresolved translation boundaries are not forced into confident full-protein or NMD predictions.

Relevant output fields include CDS completeness, translation confidence, NMD assessability, first CDS phase, and CDS phase-chain consistency.

## 10. Predicted consequence categories

Each event-transcript pair gets one consequence. They are assigned in this order (the first that applies wins):

| consequence | severity | meaning |
|---|---|---|
| `noncoding_transcript` | unclassified | the selected transcript has no annotated CDS |
| `start_codon_disruption` | high | one form loses the annotated start codon |
| `predicted_nmd` | high | exactly one form is NMD-sensitive under the 50-nt rule (the event changes NMD sensitivity); `nmd_sensitive_form` names it |
| `utr_only` | low | the event lies wholly in a UTR and does not change NMD sensitivity |
| `possible_stop_loss_or_extended_orf` | high | no stop codon is reached, or a frame-preserving event makes the protein longer than a plain insertion/deletion would (the annotated stop is lost or bypassed) |
| `no_predicted_protein_change` | low | the two proteins are identical |
| `frameshift` | high | the coding-length change is not a multiple of 3 |
| `in_frame_premature_stop` | high | the change is a multiple of 3 but the reconstructed protein ends early (a stop codon in the inserted or joined sequence) |
| `in_frame_substitution` | moderate | a frame-preserving MXE swap |
| `in_frame_deletion` / `in_frame_insertion` | moderate | a plain in-frame loss or gain of coding sequence |
| `in_frame_sequence_change`, `altered_protein_sequence` | moderate | other protein changes |

When the annotated transcript is itself NMD-sensitive (for example, it has a 3'UTR intron), both forms are, the
event does not change NMD sensitivity, and it is classified by its protein effect; `nmd_status` is then `both`.
A form is called NMD-sensitive when, in its cDNA, the last nucleotide before the last exon-exon junction lies more than 50 nt downstream of the first nucleotide of the stop codon.

The 50-nt rule is a heuristic: premature stops close to the start codon or in long exons often escape NMD.

Generated status/severity vocabulary is lowercase.

Canonical event labels remain uppercase:

```text
SE
MXE
RI
A3SS
A5SS
```

Source biological identifiers and protein sequences retain their original/canonical case.

## 11. Core outputs

A normal run writes:

```text
splice_protein_consequences.tsv
transcript_prioritization.tsv
predicted_proteins.fasta
run_metadata.tsv
```

### `splice_protein_consequences.tsv`

Additional columns (at the end of the table):

| column | meaning |
|---|---|
| `reference_form` | the form whose exon structure is the annotated transcript; the other form is reconstructed |
| `nmd_status` | `form1_only`, `form2_only`, `both`, `neither` or `not_assessable` |
| `nmd_sensitive_form` | the single NMD-sensitive form, when there is one |
| `dpsi_form` | the form whose usage the caller's dPSI measures |
| `dpsi_direction` | `group1_minus_group2` (rMATS) or `group2_minus_group1` (SUPPA2, LeafCutter) |
| `form1_dpsi_group2_minus_group1` | change in form1 usage from group 1 to group 2, on the same scale for every caller; empty when the convention is unknown |
| `flanks_match` | SE/MXE: `true` when the transcript joins the event's exon(s) to the caller's flanking exons, `false` when not, empty when the caller gave no flanks |
| `nmd_form_dpsi_group2_minus_group1` | change in usage of the NMD-sensitive form from group 1 to group 2 (positive: the NMD-sensitive form rises in group 2); only when exactly one form is NMD-sensitive and the dPSI convention is known |
| `form1_nmd_escape_flags`, `form2_nmd_escape_flags` | for a form the 50-nt rule calls NMD-sensitive: `start_proximal_ptc` (stop codon begins < 200 coding nt after the start codon) and/or `long_exon_ptc` (stop codon in an exon > 400 nt); PTCs in these positions often escape NMD (Lindeboom et al. 2016, Nat Genet). Flags do not change the call |
| `alternative_form_annotated_transcripts` | annotated transcripts of the gene (complete CDS) whose own protein is identical to the reconstructed form; empty when the reconstructed protein is not annotated |
| `domain_sources` | where each form's domains came from (`annotation`, `annotated_isoform:<transcript>`, `interproscan`, `hmmer`, or `none`); empty without a domain input (section 12) |
| `form1_domains`, `form2_domains` | number of domains on each form; empty when that form has no domain source |
| `domains_changed` | domains altered, truncated or lost by the event, in either direction |
| `domain_changes` | `accession:status_in_<form>` for each changed domain, for example `PF00069:truncated_in_skipping` |

For rMATS MXE events on the minus strand, rMATS reports inclusion of the 2nd exon; `dpsi_form` records this.
LeafCutter-derived values measure junction usage within a cluster, which is not on the same scale as exon PSI;
`--leafcutter-dpsi` sets a separate cutoff for them.

Selected event-transcript consequence predictions, including event identity, transcript identity, filtering values, reconstructed protein properties, consequence class, severity, CDS/translation-confidence information, and NMD-related fields.

### `transcript_prioritization.tsv`

Audit table of structurally compatible transcript candidates, rankings, annotation evidence, optional expression evidence, and selection status.

### `predicted_proteins.fasta`

Reconstructed protein sequences when protein translation is sufficiently supported.

### `run_metadata.tsv`

Portable record of the run configuration, including version, input mode, thresholds, reference paths, and transcript-prioritization settings.

Caller-specific diagnostic tables can also be produced, including:

```text
suppa2_projection.tsv
leafcutter_projection.tsv
```

## 12. Domain and feature impact

Splice2Protein can say what each event does to the domains of the protein. Each domain on one form is
mapped onto the other form through the residues the two forms share: the N-terminal prefix and, when the
forms reconverge, the C-terminal suffix. Its status in the other form is one of:

| status | meaning |
|---|---|
| `retained` | every residue is shared and the change falls outside the domain |
| `altered` | shared residues on both sides of the change: residues deleted, inserted or substituted inside the domain |
| `truncated` | only an N-terminal or only a C-terminal part is shared (frameshift, premature stop, or a change at the domain's edge) |
| `lost` | no residue is shared |

A domain on form2 that is `lost_in_<form1>` is one the event adds to form2. A shared C-terminus shorter than
3 residues is treated as chance identity. When the other form is predicted NMD-sensitive, the protein change
may not be expressed. `domain_impact.tsv` therefore carries `other_form_predicted_nmd`.

### Inputs

There are three ways to provide domains, and they can be combined.

**Domains of annotated proteins: `--domains <file>`.** No installation is needed. The domains of the
annotated transcript's protein are mapped onto the reconstructed form. When the reconstructed protein is
identical to another annotated transcript of the gene (`alternative_form_annotated_transcripts`), that
transcript's domains are used for the reconstructed form, so gains are assessed too. For a novel
reconstructed protein, only domains present on the annotated protein are assessed.

The table needs a transcript or protein ID column plus domain columns. Two layouts are accepted:

- a long table with `transcript_id` (or `protein_id`), `accession`, `start` and `end`, and optionally
  `database`, `description` and `interpro_accession`;
- an Ensembl BioMart export, with `<database> ID`, `<database> start` and `<database> end` columns.

For GENCODE v49, use Ensembl release 115 (September 2025). IDs are matched by version. A transcript listed
only at another version is skipped, because its protein may differ, and a warning is printed. Pfam domains
of all human transcripts:

```bash
curl -sS -G 'https://sep2025.archive.ensembl.org/biomart/martservice' --data-urlencode 'query=<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" datasetConfigVersion="0.6"><Dataset name="hsapiens_gene_ensembl" interface="default"><Attribute name="ensembl_transcript_id_version"/><Attribute name="ensembl_peptide_id_version"/><Attribute name="pfam"/><Attribute name="pfam_start"/><Attribute name="pfam_end"/></Dataset></Query>' -o ensembl115_pfam.tsv

splice2protein ... --domains ensembl115_pfam.tsv
```

**Domains of every reconstructed protein: `--hmmer-domtbl <file>`.** This route assesses gains on novel
proteins as well. Run HMMER with Pfam on this run's `predicted_proteins.fasta`, then run Splice2Protein
again with the same inputs plus the domain table. HMMER installs on macOS and Linux with
`conda install -c bioconda hmmer`.

```bash
curl -O https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz
gunzip Pfam-A.hmm.gz
hmmsearch --cut_ga --cpu 8 --domtblout pfam.domtbl -o /dev/null Pfam-A.hmm out/predicted_proteins.fasta

splice2protein ... --hmmer-domtbl pfam.domtbl
```

- `hmmscan` output (with `hmmpress Pfam-A.hmm` first) is read as well.
- Envelope coordinates are used.
- `--cut_ga` applies Pfam's curated per-family thresholds; without it, weak matches are included.

**InterProScan: `--interpro <file>`.** An InterProScan TSV of this run's `predicted_proteins.fasta` is used
in the same way, and is also normalized to `domain_hits.tsv` as before.

When InterProScan or HMMER matches are given, they are used for every form, because they were computed on
each exact sequence. The annotation table is then not consulted. Keep the FASTA headers unchanged: they
identify each form. A warning is printed if none of the matches belong to this run's proteins.

`--domain-databases <list>` selects member databases by name, comma-separated (default `Pfam`; `all` for
everything). Use, for example, `--domain-databases Pfam,SMART` for InterProScan output, or `InterPro` for a
BioMart InterPro export.

### Output

`domain_impact.tsv` has one row per domain on either form of each consequence row. A domain retained in
both forms is reported once. Columns:

- event and transcript identity;
- `domain_form`, `other_form`, `other_form_predicted_nmd`;
- `source`, `database`, `accession`, `description`, `interpro_accession`;
- `start_aa`, `end_aa`, `length_aa`;
- `residues_retained`, `fraction_retained`;
- `status_in_other_form`, `mapped_start_aa`, `mapped_end_aa`;
- `detected_in_other_form`: whether the other form has a match to the same accession at the mapped
  position, when the other form was annotated.

Summary columns are appended to `splice_protein_consequences.tsv` (section 11).

## 13. Plotting

Plotting can run automatically after analysis:

```bash
--plot-format svg
--plot-format pdf
--plot-format png
--plot-format html
--plot-format all
```

Example:

```bash
splice2protein \
  --input /path/to/rmats \
  --gtf annotation.gtf \
  --fasta genome.fa \
  --out results \
  --plot-format all
```

Available palettes:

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

A specific R executable can be supplied with:

```bash
--rscript /path/to/Rscript
```

Plots can also be regenerated independently:

```bash
Rscript scripts/plot_splice2protein.R \
  --input results \
  --out results/figures \
  --format svg
```

See `docs/PLOTTING.md`.

## 14. Structure-prediction preparation

Splice2Protein does not bundle or execute AlphaFold. Structure functionality is a preparation/import layer around externally run predictions.

Enable candidate preparation with:

```bash
--structure-prep
```

Optional controls:

```text
--structure-format fasta|alphafold3|both
--structure-min-aa 30
--structure-include-nmd
```

Example:

```bash
splice2protein \
  --input /path/to/rmats \
  --gtf annotation.gtf \
  --fasta genome.fa \
  --out results \
  --structure-prep \
  --structure-format both
```

Outputs are written under:

```text
structure/
├── structure_candidates.tsv
├── alphafold_sequences.fasta
└── alphafold3_inputs/
    └── *.json
```

Structure readiness excludes candidates that cannot support an appropriate protein comparison, including partial CDS models, unavailable/unchanged protein sequences, noncoding or UTR-only outcomes, and proteins below the minimum length.

Predicted NMD candidates are excluded by default; `--structure-include-nmd` includes them as low-priority candidates.

See `docs/STRUCTURE_PREDICTION.md`.

## 15. AlphaFold 3 confidence import

After external AlphaFold 3 prediction, rerun Splice2Protein with structure preparation and:

```bash
--alphafold-results /path/to/alphafold_results
```

`--alphafold-results` requires `--structure-prep` so the structure manifest can be regenerated consistently.

Imported summaries are written to:

```text
structure/alphafold_summary.tsv
structure/alphafold_form_comparison.tsv
```

The importer summarizes confidence-related fields such as:

```text
ptm
chain_ptm
ranking_score
fraction_disordered
has_clash
mean_atom_plddt
```

The form-comparison output is a confidence comparison. It does not calculate structural RMSD and should not be interpreted as proof of structural disruption.

## 16. FASTA indexing

Splice2Protein reads `.fai` files directly.

If an index is missing, create it before analysis, for example:

```bash
samtools faidx genome.fa
```

Samtools is not invoked by Splice2Protein during the run.

## 17. Help, version, and citation

Help:

```bash
splice2protein --help
```

Version:

```bash
splice2protein --version
```

Citation:

```bash
splice2protein --citation
```

Current software citation text:

> Boateng-Sarfo G. Splice2Protein: transcript-aware reconstruction and prediction of protein consequences from alternative splicing. Version 1.2.1, 2026.

The software citation is also printed automatically after a successful analysis run.

Users should additionally cite the upstream methods relevant to their analysis, such as rMATS, LeafCutter, SUPPA2, or Salmon.

## 18. Recommended validation strategy

Before interpreting large datasets:

1. confirm FASTA/GTF/input assembly compatibility;
2. run one comparison first;
3. inspect caller projection diagnostics;
4. inspect transcript-prioritization choices;
5. manually validate representative event reconstructions;
6. compare reconstructed proteins against trusted reference translations where appropriate;
7. scale to the complete dataset only after the checks above succeed.

For development regression testing, see `VALIDATION.md`.

## 19. Troubleshooting

### No recognized events

Check input naming/format and try:

```bash
splice2protein --help
```

For troubleshooting only, permissive thresholds can determine whether filtering is the reason no events remain:

```bash
--fdr 1.0 --dpsi 0.0
```

Do not use permissive thresholds as final biological criteria unless scientifically justified.

### FASTA lookup failure

Confirm both files exist:

```bash
ls -lh genome.fa genome.fa.fai
```

and verify chromosome names match the GTF/input.

### Expression mode produces no protein consequences

Inspect `transcript_prioritization.tsv`. In `expression` mode, events without an expression-supported compatible transcript remain auditable but do not necessarily emit a protein consequence.

### LeafCutter unresolved clusters

Inspect:

```text
leafcutter_projection.tsv
```

Unresolved/complex junction patterns are intentionally not guessed.

### SUPPA2 significance interpretation

Confirm whether the supplied p-values are raw or already corrected. The default mode performs BH adjustment; use `--suppa-pvalue-mode as_is` only for values that should not be readjusted.

### Plotting failure

Confirm:

```bash
Rscript --version
```

and install/check:

```text
ggplot2
readr
dplyr
```

### Structure output is empty or candidates are not ready

Inspect:

```text
structure/structure_candidates.tsv
```

and the `structure_exclusion_reason` field.

## 20. Scientific interpretation

Splice2Protein reports computational predictions derived from transcript annotation, sequence reconstruction, and splicing evidence.

Predicted frameshifts, NMD-compatible transcripts, altered proteins, domain changes, and AlphaFold confidence differences should be treated as hypotheses.

Orthogonal support may include:

- long-read RNA sequencing;
- Ribo-seq;
- proteomics or targeted mass spectrometry;
- Western blotting;
- isoform-specific perturbation;
- experimental structural methods;
- targeted functional assays.

The strongest biological conclusions should combine Splice2Protein predictions with independent evidence.
