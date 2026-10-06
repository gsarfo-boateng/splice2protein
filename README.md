# Splice2Protein

[![Version](https://img.shields.io/badge/version-0.10.1-blue.svg)](#citation)
[![Java](https://img.shields.io/badge/Java-8%2B-orange.svg)](#installation)
[![License](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)

<img width="1055" height="1491" alt="Splice2Protein" src="https://github.com/user-attachments/assets/4710ddf7-90ed-4adb-add1-c7ef378b2561" />


`splice2protein` is a standalone Java command-line program for predicting transcript
and protein consequences of alternative-splicing events.

Version **1.1.0** adds transcript prioritization directly to the Java pipeline.
Compatible transcript models can now be ranked with **Salmon transcript expression**
and **GENCODE transcript annotations** before protein reconstruction.

The current input adapter supports rMATS differential output (JC and JCEC). The
analysis engine is not tied to a particular experiment, organism, cell line, or
comparison naming convention.

## Workflow

```text
rMATS differential splicing
          |
          v
compatible GTF transcripts
          |
          +---------------------------+
          |                           |
          v                           v
Salmon expression              GTF transcript tags
(group1/group2 TPM)            MANE / APPRIS / canonical
          |                           |
          +-------------+-------------+
                        |
                        v
               transcript ranking
                        |
                        v
            selected transcript(s)
                        |
                        v
          reconstruct splice forms
                        |
                        v
                  translate ORFs
                        |
                        +--> CDS/UTR/noncoding classification
                        +--> in-frame protein change
                        +--> frameshift candidate
                        +--> start-codon disruption
                        +--> possible stop-loss / extended ORF
                        +--> predicted NMD
                        |
                        +--> splice_protein_consequences.tsv
                        +--> transcript_prioritization.tsv
                        +--> predicted_proteins.fasta
                        +--> splice2protein.sqlite
```

## Requirements

- Java 17+
- Maven 3.8+ for building from source
- matching genome FASTA and GTF
- FASTA index (`.fai`)
- optional Salmon `quant.sf` files for expression-aware transcript prioritization

Example FASTA indexing:

```bash
samtools faidx reference/GRCh38.primary_assembly.genome.fa
```

## Build

```bash
mvn -DskipTests package
```

This creates:

```text
target/splice2protein-1.1.0.jar
```

Run directly:

```bash
java -Xmx16g -jar target/splice2protein-1.1.0.jar --help
```

## HPC installation with Apptainer

For clusters where the host Java is older than Java 17 and Maven is unavailable:

```bash
module load apptainer/1.3.5
bash install_splice2protein_hpc_apptainer.sh "$HOME/.local"
export PATH="$HOME/.local/bin:$PATH"
splice2protein --version
```

The installer builds and runs Splice2Protein with a Maven + Eclipse Temurin Java 17
container. The cluster's host Java version is therefore not used by Splice2Protein.

## Standard run without transcript prioritization

This preserves the v1.0.x behavior and reports every compatible transcript:

```bash
splice2protein --format rmats --count-mode JCEC --input /path/to/rmats/results --gtf /path/to/annotation.gtf --fasta /path/to/genome.fa --transcript-priority ALL --out protein_consequences --fdr 0.05 --dpsi 0.10
```

## Expression-aware transcript prioritization

Recommended when transcript-level Salmon quantification from a matching transcriptome
reference is available:

```bash
splice2protein --format rmats --count-mode JCEC --input /path/to/rmats/results --gtf /path/to/annotation.gtf --fasta /path/to/genome.fa --sample-sheet samples.tsv --transcript-priority EXPRESSION --min-tpm 1 --min-replicates 2 --out protein_consequences --fdr 0.05 --dpsi 0.10
```

### Transcript-priority modes

| Mode | Behavior |
|---|---|
| `ALL` | Analyze every compatible transcript. Expression can still be recorded/ranked if a sample sheet is supplied. |
| `PRIMARY` | Analyze the single highest-ranked transcript. Uses expression when available, otherwise GTF annotation. If no transcript meets expression support, the best unsupported transcript is retained. |
| `EXPRESSION` | Analyze one highest-ranked **expression-supported** transcript. Requires `--sample-sheet`. If no compatible transcript is expression-supported, the event is recorded in `transcript_prioritization.tsv` but no protein consequence is emitted for that event. |
| `ANNOTATION` | Analyze one transcript ranked only by GTF annotation, ignoring Salmon expression. |
| `TOP3` | Analyze the three highest-ranked compatible transcripts. Uses expression when available. |

For primary biological figures, `EXPRESSION` is the strictest expression-aware mode.
For sensitivity analysis, compare it with `PRIMARY` or `ALL`.

## Sample sheet

The sample sheet is tab-delimited and must contain:

```text
comparison    group    sample    quant_sf
```

Example:

```text
comparison_A_vs_B    group1    A_rep1    /path/to/salmon/A_rep1/quant.sf
comparison_A_vs_B    group1    A_rep2    /path/to/salmon/A_rep2/quant.sf
comparison_A_vs_B    group1    A_rep3    /path/to/salmon/A_rep3/quant.sf
comparison_A_vs_B    group2    B_rep1    /path/to/salmon/B_rep1/quant.sf
comparison_A_vs_B    group2    B_rep2    /path/to/salmon/B_rep2/quant.sf
comparison_A_vs_B    group2    B_rep3    /path/to/salmon/B_rep3/quant.sf
```

`comparison` must exactly match the rMATS comparison-directory name.

`group` accepts `group1` and `group2` (also `1/2`, `A/B`, or `condition1/condition2`).

### Using `--salmon-dir`

If Salmon has the layout:

```text
/path/to/salmon/
  A_rep1/quant.sf
  A_rep2/quant.sf
  B_rep1/quant.sf
  ...
```

then the sample sheet can omit `quant_sf`:

```text
comparison    group    sample
comparison_A_vs_B    group1    A_rep1
comparison_A_vs_B    group1    A_rep2
comparison_A_vs_B    group2    B_rep1
comparison_A_vs_B    group2    B_rep2
```

and run:

```bash
splice2protein --sample-sheet samples.tsv --salmon-dir /path/to/salmon --transcript-priority EXPRESSION
```

Splice2Protein resolves each sample as:

```text
<salmon-dir>/<sample>/quant.sf
```

## Expression-support definition

Default:

```text
max(mean TPM in group1, mean TPM in group2) >= 1
AND
TPM >= 1 in at least 2 replicates of the same comparison group
```

The thresholds are controlled by:

```text
--min-tpm
--min-replicates
```

The maximum of the two group means is used so a condition-specific transcript is not
penalized for being absent or low in the other condition.

Expression tiers used for ranking are:

```text
HIGH          max group mean TPM >= 10
MODERATE      >= 1
LOW           >= 0.1
VERY_LOW      > 0 and < 0.1
NOT_DETECTED  0
NOT_AVAILABLE no matched Salmon transcript
```

## Ranking logic

When expression data are enabled, compatible transcripts are ranked by:

1. expression-support status,
2. expression tier,
3. number of supporting replicates,
4. maximum mean TPM across group1/group2,
5. protein-coding status,
6. MANE Select,
7. MANE Plus Clinical,
8. APPRIS principal,
9. Ensembl canonical,
10. GENCODE basic,
11. transcript ID as a deterministic tie-breaker.

`ANNOTATION` mode ignores Salmon and starts with protein-coding status followed by the
GENCODE annotation tags.

## GTF annotation tags

Splice2Protein 1.1.0 reads repeated GTF `tag` attributes directly and recognizes:

- `MANE_Select`
- `MANE_Plus_Clinical`
- `appris_principal*`
- `Ensembl_canonical`
- `basic`

The program does not require these tags. They are ranking evidence when present.

## Supported rMATS event classes

- SE
- A5SS
- A3SS
- MXE
- RI

Recognized files:

```text
SE.MATS.JCEC.txt / SE.MATS.JC.txt
A5SS.MATS.JCEC.txt / A5SS.MATS.JC.txt
A3SS.MATS.JCEC.txt / A3SS.MATS.JC.txt
MXE.MATS.JCEC.txt / MXE.MATS.JC.txt
RI.MATS.JCEC.txt / RI.MATS.JC.txt
```

`--count-mode AUTO` prefers JCEC when both JC and JCEC exist. `JCEC`, `JC`, and `BOTH`
can be requested explicitly.

## Outputs

```text
output_directory/
|
+-- splice_protein_consequences.tsv
+-- transcript_prioritization.tsv
+-- predicted_proteins.fasta
+-- splice2protein.sqlite
```

### `transcript_prioritization.tsv`

Contains **all compatible transcripts**, including transcripts that were not selected
for translation. Important columns include:

```text
comparison
event_type
event_id
gene_symbol
transcript_id
transcript_priority_rank
selected_transcript
priority_mode
expression_data_available
expression_supported
expression_tier
group1_mean_TPM
group2_mean_TPM
max_group_mean_TPM
group1_replicates_at_min_TPM
group2_replicates_at_min_TPM
protein_coding
MANE_Select
MANE_Plus_Clinical
APPRIS_principal
Ensembl_canonical
GENCODE_basic
priority_reason
```

This file provides an audit trail showing why each transcript was or was not selected.

### `splice_protein_consequences.tsv`

Contains only transcript(s) selected by `--transcript-priority`. Protein consequence
columns are followed by the same priority/expression metadata.

### SQLite

The database now contains:

```text
consequences
transcript_prioritization
domain_hits
run_metadata
```

Example selected-transcript query:

```sql
SELECT comparison,
       event_type,
       event_id,
       gene_symbol,
       transcript_id,
       transcript_priority_rank,
       max_group_mean_tpm,
       expression_supported,
       predicted_consequence,
       severity
FROM consequences
ORDER BY comparison, event_type, gene_symbol;
```

Review all candidate transcripts for one event:

```sql
SELECT transcript_id,
       transcript_priority_rank,
       selected_transcript,
       expression_tier,
       group1_mean_tpm,
       group2_mean_tpm,
       mane_select,
       appris_principal,
       ensembl_canonical
FROM transcript_prioritization
WHERE comparison = 'comparison_A_vs_B'
  AND event_type = 'SE'
  AND event_id = '123'
ORDER BY transcript_priority_rank;
```

## Reference compatibility

The rMATS coordinates, genome FASTA, GTF, and Salmon transcriptome should derive from
compatible reference/annotation versions. For expression-aware prioritization, Salmon
transcript IDs are normalized by removing common numeric version suffixes and GENCODE
pipe-delimited FASTA metadata before matching to GTF transcript IDs.

## Important interpretation notes

- RNA-seq predicts possible protein consequences; it does not prove translation.
- NMD is a sequence/structure-based prediction.
- Transcript prioritization reduces annotation ambiguity but does not prove that the
  selected transcript is the only biologically relevant isoform.
- `EXPRESSION` mode is intentionally strict and can omit events whose compatible
  transcript models do not satisfy the requested expression support.
- Retain `transcript_prioritization.tsv` for sensitivity analysis and manual review.

## Version history

### 1.1.0

- integrated Salmon expression-aware transcript prioritization into Java
- added `ALL`, `PRIMARY`, `EXPRESSION`, `ANNOTATION`, and `TOP3` modes
- added generic comparison/group/sample sheet
- added GENCODE MANE/APPRIS/canonical/basic tag parsing
- added `transcript_prioritization.tsv`
- added transcript-priority columns to the consequence TSV and SQLite database
- added SQLite `transcript_prioritization` and `run_metadata` tables

### 1.0.1

- normalized quoted rMATS identifiers before GTF lookup
- added JC/JCEC count-mode handling and `AUTO` de-duplication
- added mapping diagnostics
