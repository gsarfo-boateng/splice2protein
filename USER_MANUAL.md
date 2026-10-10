# Splice2Protein 1.2.1 user manual

## What the program does

Splice2Protein predicts transcript and protein consequences from differential alternative-splicing events. It supports native rMATS input and a caller-independent generic TSV format.

The main steps are:

1. read significant splicing events;
2. find compatible transcripts in a matching GTF;
3. optionally rank transcripts with Salmon abundance and annotation evidence;
4. reconstruct the alternative transcript forms;
5. extract sequence from the indexed reference FASTA;
6. translate the reconstructed forms;
7. classify the predicted consequence;
8. write tabular results and predicted protein sequences.

## Requirements

Runtime:

- Java 17 or newer.

Reference files:

- transcript annotation GTF;
- reference genome FASTA;
- matching FASTA index (`reference.fa.fai`).

No external Java libraries are required at runtime.

## Build

JDK-only build:

```bash
./build.sh
```

Output:

```text
target/splice2protein.jar
```

Maven can also be used:

```bash
mvn clean package
```

## Help

```bash
java -jar target/splice2protein.jar --help
```

## rMATS example

```bash
java -jar target/splice2protein.jar --input /path/to/rmats/comparison --gtf /path/to/annotation.gtf --fasta /path/to/genome.fa --format rmats --count-mode JCEC --fdr 0.05 --dpsi 0.10 --out protein_consequences
```

Supported rMATS event classes:

```text
SE
A5SS
A3SS
MXE
RI
```

Count-table modes:

```text
AUTO
JCEC
JC
BOTH
```

`AUTO` prefers JCEC if both JCEC and JC tables are present for the same event class.

## Expression-aware transcript prioritization

```bash
java -jar target/splice2protein.jar --input /path/to/rmats/comparison --gtf /path/to/annotation.gtf --fasta /path/to/genome.fa --format rmats --count-mode JCEC --sample-sheet samples.tsv --salmon-dir /path/to/salmon --transcript-priority EXPRESSION --min-tpm 1 --min-replicates 2 --fdr 0.05 --dpsi 0.10 --out protein_consequences
```

Sample-sheet format:

```text
comparison	group	sample
A_vs_B	group1	A_1
A_vs_B	group1	A_2
A_vs_B	group2	B_1
A_vs_B	group2	B_2
```

When `--salmon-dir` is supplied, each sample is resolved as:

```text
<salmon-dir>/<sample>/quant.sf
```

Transcript-priority modes:

```text
ALL
PRIMARY
EXPRESSION
ANNOTATION
TOP3
```

## Generic input

```bash
java -jar target/splice2protein.jar --format generic --input events.s2p.tsv --gtf annotation.gtf --fasta genome.fa --out protein_consequences
```

Generic input uses 1-based inclusive coordinates. See `GENERIC_INPUT_FORMAT.md` for event-specific columns.

## Outputs

A normal run produces:

```text
splice_protein_consequences.tsv
transcript_prioritization.tsv
predicted_proteins.fasta
run_metadata.tsv
```

`splice_protein_consequences.tsv` contains the selected transcript-level consequence predictions.

`transcript_prioritization.tsv` retains all compatible transcript candidates, their ranks, expression evidence, annotation flags, and selection status.

`predicted_proteins.fasta` contains reconstructed protein sequences for downstream analyses.

`run_metadata.tsv` records the software version, input format, transcript-priority mode, reference paths, thresholds, and sample-sheet path.

## InterProScan input

If an InterProScan TSV is supplied with:

```bash
--interpro interpro_results.tsv
```

Splice2Protein writes a normalized:

```text
domain_hits.tsv
```

No database driver is needed.

## FASTA indexing

Splice2Protein reads `.fai` files directly. If an index does not already exist, it can be created once with:

```bash
samtools faidx genome.fa
```

Samtools is not invoked by Splice2Protein during analysis.

## Citation

Print the software citation at any time with:

```bash
java -jar target/splice2protein.jar --citation
```

The same citation block is printed automatically after a successful run. It is not printed for `--help`, `--version`, or failed analyses.

Current software citation:

> Boateng-Sarfo G. Splice2Protein: transcript-aware reconstruction and prediction of protein consequences from alternative splicing. Version 1.2.1, 2026.

## Interpretation

The reported consequences are predictions from transcript structure and sequence. They do not prove translation, protein stability, localization, or function. Orthogonal validation can include long-read RNA sequencing, Ribo-seq, proteomics, or targeted assays.
