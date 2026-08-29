# Splice2Protein v1.1 User Manual

## 1. Purpose

`splice2protein` is a standalone Java command-line program that predicts transcript and protein consequences of alternative-splicing events. The current input adapter supports rMATS `JCEC` and `JC` differential-splicing output and optional Salmon transcript expression for transcript prioritization, while the underlying analysis engine is designed to remain independent of a particular experiment, organism, cell line, or directory naming convention.

The program combines splicing-event coordinates with a matching genome FASTA and transcript annotation GTF to reconstruct competing transcript forms and predict their protein-level consequences.

Core outputs include:

- a tab-delimited consequence table;
- reconstructed protein sequences in FASTA format; and
- a SQLite database for filtering, summaries, joins, and downstream annotation.

The workflow predicts potential protein consequences from RNA-level splicing evidence. It does not by itself prove that a reconstructed protein is translated or stable.

## 2. Analysis workflow

```text
Splicing results
      |
      v
Input adapter (rMATS JCEC/JC in v1.1)
      |
      v
Matching genome FASTA + GTF
      |
      v
Compatible transcript models
      |
      v
Reconstruct competing splice forms
      |
      v
Extract spliced transcript sequence
      |
      v
Translate reconstructed coding sequence
      |
      +-- CDS / UTR / noncoding classification
      +-- no predicted protein change
      +-- in-frame insertion/deletion
      +-- altered amino-acid sequence
      +-- frameshift candidate
      +-- start-codon disruption
      +-- possible stop-loss / extended ORF
      +-- predicted NMD
      |
      +--> splice_protein_consequences.tsv
      +--> predicted_proteins.fasta
      +--> splice2protein.sqlite
```

## 3. Supported input

### 3.1 rMATS event classes

Splice2Protein currently recognizes the five standard rMATS event classes:

- `SE`: skipped exon;
- `A5SS`: alternative 5-prime splice site;
- `A3SS`: alternative 3-prime splice site;
- `MXE`: mutually exclusive exons; and
- `RI`: retained intron.

### 3.2 Recognized rMATS files

Both JCEC and JC files are supported:

```text
SE.MATS.JCEC.txt SE.MATS.JC.txt
A5SS.MATS.JCEC.txt A5SS.MATS.JC.txt
A3SS.MATS.JCEC.txt A3SS.MATS.JC.txt
MXE.MATS.JCEC.txt MXE.MATS.JC.txt
RI.MATS.JCEC.txt RI.MATS.JC.txt
```

### 3.3 Input scope

`--input` may point to:

1. a single rMATS event file;
2. one comparison directory containing one or more supported event files; or
3. a root directory containing many comparison directories.

When a directory is supplied, Splice2Protein searches recursively for supported rMATS files. Comparison labels are taken from the parent directory of each event file; they are not hard-coded in the application.

### 3.4 Duplicate rMATS column names

Some rMATS files may contain a duplicated `ID` header. The parser makes duplicate headers unique internally (for example `ID__dup1`) while retaining the first `ID` column as the event identifier. This avoids the duplicate-column problem often encountered when importing these files into R.

## 4. Reference requirements

The genome FASTA and GTF must match the genome assembly and annotation system used to produce the rMATS coordinates.

For example, if an analysis was generated against GRCh38 with GENCODE v49, use the corresponding GRCh38 FASTA and GENCODE v49 GTF. Do not mix hg19 coordinates with GRCh38 sequence, or GENCODE/Ensembl annotation releases whose exon coordinates differ from the alignment reference.

The FASTA, GTF, and rMATS chromosome names must also agree. A common mismatch is `chr1` versus `1`.

Splice2Protein is not human-specific. It can be used with mouse or another organism when:

- the rMATS coordinates match the supplied genome assembly;
- the GTF contains exon and CDS annotations for the relevant transcripts; and
- chromosome naming is consistent between rMATS, FASTA, and GTF.

## 5. Software requirements

Required:

- Java 17 or newer;
- Maven 3.8 or newer to build from source;
- a genome FASTA;
- a matching transcript annotation GTF; and
- a FASTA index (`.fai`).

Recommended:

- `samtools` for FASTA indexing;
- `sqlite3` for interactive database queries; and
- InterProScan for downstream protein-domain annotation.

Check Java and Maven:

```bash
java -version
mvn -version
```

## 6. Build from source

Unpack the source project and enter the project directory:

```bash
unzip splice2protein-1.1.0-source.zip
cd splice2protein
```

Build the shaded executable JAR:

```bash
mvn -DskipTests package
```

The resulting file is:

```text
target/splice2protein-1.1.0.jar
```

Confirm the command-line interface:

```bash
java -jar target/splice2protein-1.1.0.jar --help
```

## 7. Install as a normal Unix command

The recommended setup is to install a small launcher named `splice2protein` rather than placing the JAR itself in `/bin`.

### 7.1 User-local installation

```bash
bash install.sh "$HOME/.local"
```

This installs approximately:

```text
$HOME/.local/bin/splice2protein
$HOME/.local/lib/splice2protein/splice2protein-1.1.0.jar
```

If necessary, add the local binary directory to `PATH`:

```bash
export PATH="$HOME/.local/bin:$PATH"
```

Then run:

```bash
splice2protein --help
```

To make the PATH change permanent, add the export command to `~/.bashrc`, `~/.zshrc`, or the appropriate shell configuration file.

### 7.2 System-wide installation

If administrator privileges are available:

```bash
sudo bash install.sh /usr/local
```

The program is then installed approximately as:

```text
/usr/local/bin/splice2protein
/usr/local/lib/splice2protein/splice2protein-1.1.0.jar
```

The public command remains:

```bash
splice2protein
```

### 7.3 Memory allocation

The launcher uses `-Xmx16g` by default. Override it through the environment variable:

```bash
export SPLICE2PROTEIN_JAVA_OPTS="-Xmx32g"
splice2protein --help
```

For smaller test sets, 4-8 GB may be sufficient. Large GTFs and many event-transcript combinations may benefit from more memory.

## 8. Prepare the reference FASTA

Create the FASTA index before running Splice2Protein:

```bash
samtools faidx /path/to/genome.fa
```

This creates:

```text
/path/to/genome.fa.fai
```

Keep the `.fai` file next to the FASTA.

## 9. Command-line options

Basic syntax:

```bash
splice2protein [OPTIONS]
```

| Option | Required | Default | Meaning |
|---|---|---|---|
| `-i`, `--input` | Yes | - | rMATS file, comparison directory, or root directory |
| `--format` | No | `rmats` | Input format; v1.1 supports `rmats` |
| `--count-mode` | No | `AUTO` | Select rMATS `AUTO`, `JCEC`, `JC`, or `BOTH` files |
| `--gtf` | Yes | - | Transcript annotation GTF matching the assembly |
| `--fasta` | Yes | - | Reference genome FASTA matching GTF and coordinates |
| `--out` | Yes | - | Output directory |
| `--fdr` | No | `0.05` | Maximum rMATS FDR retained |
| `--dpsi` | No | `0.10` | Minimum absolute IncLevelDifference retained |
| `--transcript-priority` | No | `ALL` | `ALL`, `PRIMARY`, `EXPRESSION`, `ANNOTATION`, or `TOP3` |
| `--sample-sheet` | No* | - | Comparison/group/sample mapping for Salmon expression; required for `EXPRESSION` |
| `--salmon-dir` | No | - | Salmon root used as `<dir>/<sample>/quant.sf` when sample-sheet paths are omitted |
| `--min-tpm` | No | `1.0` | TPM threshold for expression support |
| `--min-replicates` | No | `2` | Replicates at the TPM threshold required in at least one group |
| `--interpro` | No | - | Optional InterProScan TSV to import into SQLite |
| `-h`, `--help` | No | - | Show help |
| `-V`, `--version` | No | - | Show version |

The filtering rule is:

```text
FDR <= --fdr
AND
abs(IncLevelDifference) >= --dpsi
```

## 10. Typical usage

### 10.1 Analyze an entire rMATS project

```bash
splice2protein --format rmats --input /path/to/rmats/results --gtf /path/to/annotation.gtf --fasta /path/to/genome.fa --out /path/to/protein_consequences --fdr 0.05 --dpsi 0.10
```

The input directory may contain any number of comparison folders. Splice2Protein recursively discovers supported rMATS event files.

### 10.2 Analyze one comparison

```bash
splice2protein --input /path/to/rmats/conditionA_vs_conditionB --gtf /path/to/annotation.gtf --fasta /path/to/genome.fa --out results/conditionA_vs_conditionB
```

### 10.3 Analyze one event file

```bash
splice2protein --input /path/to/SE.MATS.JCEC.txt --gtf /path/to/annotation.gtf --fasta /path/to/genome.fa --out results/se_test
```

### 10.4 Test with stricter significance criteria

```bash
splice2protein --input /path/to/rmats/results --gtf /path/to/annotation.gtf --fasta /path/to/genome.fa --out results/strict --fdr 0.01 --dpsi 0.20
```

## 11. Recommended first test

Before processing an entire large project:

1. select one comparison directory;
2. confirm FASTA/GTF compatibility;
3. run Splice2Protein on that comparison;
4. inspect the TSV and FASTA outputs;
5. validate a few known transcripts/proteins; and
6. only then scale to the complete dataset.

Example:

```bash
splice2protein --input test_comparison  --gtf reference/annotation.gtf --fasta reference/genome.fa --out test_output
```

## 12. What the program does internally

### 12.1 Read and filter splicing events

Each supported rMATS file is parsed and filtered by FDR and absolute delta PSI.

### 12.2 Find candidate transcripts

The program uses `GeneID` and, if necessary, `geneSymbol` to find candidate transcripts in the GTF. Version suffixes on gene IDs are removed when matching.

### 12.3 Test transcript compatibility

A transcript must contain or overlap the genomic structure required by the event class. The same event may be compatible with more than one transcript.

### 12.4 Reconstruct competing isoforms

- SE: inclusion versus exon skipping;
- A5SS/A3SS: long versus short splice-site form;
- MXE: exon 1 versus exon 2;
- RI: spliced versus intron-retained form.

### 12.5 Reconstruct transcript sequence

Exons are ordered in transcript direction. Minus-strand sequences are reverse-complemented. The spliced cDNA is assembled from genomic FASTA sequence.

### 12.6 Translate reconstructed sequence

The annotated start codon is used when available; otherwise the CDS boundary is used as a fallback. The reconstructed coding sequence is translated using the standard genetic code.

### 12.7 Predict NMD

The current NMD heuristic marks a stop codon as NMD-compatible when it is more than approximately 50 nt upstream of the final exon-exon junction. The output is explicitly a prediction, not experimental proof of NMD.

### 12.8 Classify the protein consequence

Possible classifications include:

- `UTR_ONLY`;
- `NONCODING_TRANSCRIPT`;
- `NO_PREDICTED_PROTEIN_CHANGE`;
- `IN_FRAME_DELETION`;
- `IN_FRAME_INSERTION`;
- `IN_FRAME_SEQUENCE_CHANGE`;
- `ALTERED_PROTEIN_SEQUENCE`;
- `FRAMESHIFT`;
- `START_CODON_DISRUPTION`;
- `POSSIBLE_STOP_LOSS_OR_EXTENDED_ORF`; and
- `PREDICTED_NMD`.

Severity categories are currently:

- `HIGH`: start-codon disruption, predicted NMD, frameshift, or possible stop-loss/extended ORF;
- `MODERATE`: in-frame or other amino-acid sequence changes; and
- `LOW`: UTR-only or no predicted protein change.

## 13. Output files

Each run produces:

```text
output_directory/
|
+-- splice_protein_consequences.tsv
+-- predicted_proteins.fasta
+-- splice2protein.sqlite
```

### 13.1 splice_protein_consequences.tsv

One row represents an event-transcript combination. Therefore one rMATS event may appear in multiple rows when it is compatible with multiple annotated transcripts.

Important columns include:

- `comparison`;
- `event_type`;
- `event_id`;
- `gene_id`;
- `gene_symbol`;
- `transcript_id`;
- `FDR`;
- `dPSI`;
- `cds_location`;
- `form1_name`, `form2_name`;
- `form1_protein_length`, `form2_protein_length`;
- `form1_predicted_NMD`, `form2_predicted_NMD`;
- `protein_sequence_changed`;
- `first_aa_difference`;
- `protein_length_difference`;
- `frame_preserved_by_length`;
- `predicted_consequence`; and
- `severity`.

### 13.2 predicted_proteins.fasta

Contains reconstructed protein sequences for the two competing forms when translation succeeds.

FASTA identifiers use fields separated by `|`:

```text
comparison|event_type|event_id|gene_symbol|transcript_id|isoform_form
```

Example:

```text
>conditionA_vs_conditionB|SE|42|GENE1|ENST00000000001.5|inclusion
MST...
>conditionA_vs_conditionB|SE|42|GENE1|ENST00000000001.5|skipping
MST...
```

These sequences can be supplied directly to InterProScan or other protein-domain tools.

### 13.3 splice2protein.sqlite

The SQLite database provides a convenient way to query large result sets without repeatedly loading the TSV into R or Python.

Open it with:

```bash
sqlite3 output_directory/splice2protein.sqlite
```

Useful SQLite commands:

```sql
.headers on
.mode column
.tables
.schema consequences
```

## 14. SQL examples

### 14.1 High-impact predictions

```sql
SELECT comparison,
       event_type,
       event_id,
       gene_symbol,
       transcript_id,
       fdr,
       dpsi,
       predicted_consequence,
       severity
FROM consequences
WHERE severity = 'HIGH'
ORDER BY ABS(dpsi) DESC, fdr ASC;
```

### 14.2 Predicted NMD candidates

```sql
SELECT comparison,
       event_type,
       gene_symbol,
       transcript_id,
       form1_name,
       form1_predicted_nmd,
       form2_name,
       form2_predicted_nmd
FROM consequences
WHERE form1_predicted_nmd = 1
   OR form2_predicted_nmd = 1
ORDER BY gene_symbol;
```

### 14.3 Count predicted consequences by comparison

```sql
SELECT comparison,
       event_type,
       predicted_consequence,
       COUNT(*) AS n
FROM consequences
GROUP BY comparison, event_type, predicted_consequence
ORDER BY comparison, event_type, n DESC;
```

### 14.4 Count severity classes

```sql
SELECT comparison,
       event_type,
       severity,
       COUNT(*) AS n
FROM consequences
GROUP BY comparison, event_type, severity
ORDER BY comparison, event_type, severity;
```

### 14.5 Search one gene

```sql
SELECT *
FROM consequences
WHERE gene_symbol = 'SF3B1'
ORDER BY comparison, event_type, transcript_id;
```

### 14.6 Export a query to TSV

From the SQLite shell:

```sql
.headers on
.mode tabs
.output high_impact.tsv
SELECT * FROM consequences WHERE severity = 'HIGH';
.output stdout
```

## 15. InterProScan integration

After the main run, analyze the reconstructed proteins using InterProScan:

```bash
interproscan.sh -i output_directory/predicted_proteins.fasta -f TSV -dp -goterms -pa-o output_directory/interproscan.tsv
```

Import that result into the SQLite database by rerunning Splice2Protein with `--interpro` and the same analysis inputs:

```bash
splice2protein --input /path/to/rmats/results --gtf /path/to/annotation.gtf --fasta /path/to/genome.fa --out output_directory --interpro output_directory/interproscan.tsv
```

InterProScan hits are stored in `domain_hits`.

Example join:

```sql
SELECT c.comparison,
       c.event_type,
       c.gene_symbol,
       c.transcript_id,
       d.isoform_form,
       d.analysis,
       d.signature_accession,
       d.signature_description
FROM consequences c
JOIN domain_hits d
  ON c.comparison = d.comparison
 AND c.event_type = d.event_type
 AND c.event_id = d.event_id
 AND c.transcript_id = d.transcript_id
ORDER BY c.gene_symbol, c.transcript_id;
```

## 16. Running on another organism or project

No experiment-specific names are embedded in the application. To move from one project to another, supply a new input directory and the correct FASTA/GTF pair.

Human example:

```bash
splice2protein --input /data/human_project/splicing --gtf /refs/human/annotation.gtf --fasta /refs/human/genome.fa --out /data/human_project/protein_consequences
```

Mouse example:

```bash
splice2protein --input /data/mouse_project/splicing --gtf /refs/mouse/annotation.gtf --fasta /refs/mouse/genome.fa --out /data/mouse_project/protein_consequences
```

The event-file format remains rMATS in v1.1. Additional input adapters can be added later without rewriting the transcript/protein analysis engine.

## 17. Recommended validation

Before using the predictions as biological conclusions, perform several validation checks.

### 17.1 Reference validation

Confirm that chromosome names are shared between:

- rMATS output;
- GTF; and
- FASTA index.

Examples:

```bash
head genome.fa.fai
head -50 annotation.gtf | grep -v '^#'
head SE.MATS.JCEC.txt
```

### 17.2 Translation validation

For a small set of known protein-coding transcripts, compare the sequence reconstructed from the GTF/FASTA to the corresponding reference protein sequence from GENCODE or Ensembl. This validates exon ordering, strand handling, start-codon placement, and translation.

### 17.3 Event-level inspection

Manually inspect several events representing:

- one SE event;
- one A5SS event;
- one A3SS event;
- one MXE event; and
- one RI event.

Compare reconstructed exon coordinates with the original rMATS row and a genome browser.

### 17.4 Experimental interpretation

Remember that RNA-level alternative splicing does not guarantee that the predicted alternative protein is present. Strong validation can include:

- ribosome profiling;
- mass spectrometry;
- targeted proteomics;
- Western blotting; and
- isoform-specific functional assays.

## 18. Troubleshooting

### 18.1 `splice2protein: command not found`

Confirm that the installation bin directory is on PATH:

```bash
echo "$PATH"
ls -l "$HOME/.local/bin/splice2protein"
export PATH="$HOME/.local/bin:$PATH"
```

### 18.2 `UnsupportedClassVersionError`

The runtime Java version is too old. Confirm:

```bash
java -version
```

Use Java 17 or newer.

### 18.3 FASTA sequence lookup fails

Confirm that the FASTA index exists:

```bash
ls -lh genome.fa genome.fa.fai
```

If not:

```bash
samtools faidx genome.fa
```

### 18.4 No recognized event files found

Check the input directory:

```bash
find /path/to/input -name '*.MATS.JCEC.txt' -o -name '*.MATS.JC.txt'
```

Splice2Protein v1.1 recognizes the standard SE/A5SS/A3SS/MXE/RI filenames listed earlier.

### 18.5 No event-transcript results are produced

Common causes include:

- FASTA/GTF/rMATS assembly mismatch;
- gene IDs that do not match the supplied GTF;
- chromosome naming mismatch;
- event coordinates that are absent from the annotation; or
- all events being filtered out by `--fdr` and `--dpsi`.

Try a less restrictive test and inspect the input:

```bash
splice2protein --input test_comparison --gtf annotation.gtf --fasta genome.fa --out test_output --fdr 1.0 --dpsi 0.0
```

Use permissive cutoffs only for troubleshooting, not for final biological interpretation.

### 18.6 Out-of-memory error

Increase Java heap size:

```bash
export SPLICE2PROTEIN_JAVA_OPTS="-Xmx32g"
splice2protein ...
```

### 18.7 `chr1` versus `1`

The rMATS, FASTA, and GTF chromosome names must agree. Do not silently reinterpret chromosome names without confirming the assembly and annotation convention.

### 18.8 Duplicate `ID` columns

No manual correction is normally required. Splice2Protein automatically makes duplicated input headers unique and retains the first `ID` as the event identifier.

## 19. Interpreting predictions carefully

A prediction such as `FRAMESHIFT` means the reconstructed forms differ by a nucleotide length that does not preserve the reading frame and produce different protein sequences under the current transcript model. It does not prove the alternative transcript is translated.

`PREDICTED_NMD` means the translated form contains a stop codon in a position compatible with the current NMD heuristic. It should not be described as experimentally confirmed nonsense-mediated decay.

`UTR_ONLY` means the affected interval does not overlap the annotated CDS for that transcript. Such an event can still influence translation efficiency, mRNA stability, localization, RBP binding, or other regulatory processes even when the encoded amino-acid sequence is unchanged.

Different transcripts of the same gene may receive different predictions for the same genomic splicing event. This is expected and is one reason the output is stored at the event-transcript level.

## 20. Suggested analysis strategy

A practical order for downstream analysis is:

1. run Splice2Protein with biologically justified FDR/dPSI thresholds;
2. inspect event and transcript counts by comparison;
3. prioritize HIGH-severity predictions;
4. inspect predicted NMD and frameshift events;
5. identify in-frame sequence changes;
6. run InterProScan on reconstructed proteins;
7. compare domain gain/loss between forms;
8. integrate with transcript abundance or isoform expression where available;
9. integrate with DEG, APA, pathway, or phenotype data; and
10. experimentally validate the strongest candidates.

## 21. Version information

Manual version: 1.0

Program version:

```bash
splice2protein --version
```

The v1.1 input adapter supports rMATS JCEC and JC output. The program architecture is intended to allow additional splicing formats in future versions.


## 18. Transcript prioritization in v1.1.0

Version 1.1.0 performs transcript prioritization inside the Java pipeline. This is
recommended when an rMATS event maps to multiple compatible GTF transcripts.

### 18.1 Why prioritize transcripts?

Without prioritization, one biological splicing event can contribute several
`event x transcript` predictions. Genes with many annotated isoforms can therefore
contribute more observations than genes with fewer isoforms, and low-expression or
unexpressed annotation models can influence protein-consequence summaries.

Splice2Protein now separates two questions:

```text
Which transcripts are structurally compatible with the event?
                  |
                  v
Which compatible transcript is best supported in this experiment?
```

All candidates remain in `transcript_prioritization.tsv`, but the consequence engine can
be restricted to selected transcripts.

### 18.2 Sample sheet

For Salmon-aware prioritization, supply a tab-delimited sample sheet:

```text
comparison\tgroup\tsample\tquant_sf
comparison_A_vs_B\tgroup1\tA_rep1\t/path/A_rep1/quant.sf
comparison_A_vs_B\tgroup1\tA_rep2\t/path/A_rep2/quant.sf
comparison_A_vs_B\tgroup2\tB_rep1\t/path/B_rep1/quant.sf
comparison_A_vs_B\tgroup2\tB_rep2\t/path/B_rep2/quant.sf
```

The `comparison` value must exactly match the name of the rMATS comparison directory.

If Salmon follows `<salmon-dir>/<sample>/quant.sf`, omit the `quant_sf` column and use:

```bash
--sample-sheet samples.tsv \
--salmon-dir /path/to/salmon
```

### 18.3 Recommended strict expression-aware run

```bash
splice2protein --input /path/to/rmats --gtf /path/to/annotation.gtf --fasta /path/to/genome.fa --count-mode JCEC --sample-sheet samples.tsv --salmon-dir /path/to/salmon --transcript-priority EXPRESSION --min-tpm 1 --min-replicates 2 --fdr 0.05 --dpsi 0.10  --out protein_consequences
```

### 18.4 Priority modes

- `ALL`: analyze all compatible transcripts.
- `PRIMARY`: analyze the highest-ranked transcript; if none is expression-supported,
  the best unsupported candidate can still be selected.
- `EXPRESSION`: analyze one expression-supported primary transcript; events without
  expression-supported compatible transcripts are retained in the prioritization audit
  table but do not emit protein consequences.
- `ANNOTATION`: select one transcript using protein-coding/MANE/APPRIS/canonical/basic
  annotation only.
- `TOP3`: analyze the three highest-ranked compatible transcripts.

### 18.5 Expression-support definition

With the defaults, a transcript is expression-supported when:

```text
max(mean TPM group1, mean TPM group2) >= 1
AND
at least 2 replicates in one group have TPM >= 1
```

The maximum group mean protects condition-specific transcripts from being diluted by
averaging across both sides of the comparison.

### 18.6 Ranking order

With expression data enabled:

1. expression-supported status;
2. expression tier;
3. number of supporting replicates;
4. maximum group mean TPM;
5. protein-coding status;
6. MANE Select;
7. MANE Plus Clinical;
8. APPRIS principal;
9. Ensembl canonical;
10. GENCODE basic;
11. transcript ID for deterministic tie-breaking.

### 18.7 New output: `transcript_prioritization.tsv`

This table contains every structurally compatible transcript and records:

```text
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

This output should be retained even when only one selected transcript is sent to the
protein-consequence engine because it provides the audit trail for transcript choice.

### 18.8 Recommended interpretation

Use `EXPRESSION` for main expression-supported protein-consequence figures and compare
against `PRIMARY` or `ALL` as a sensitivity analysis. A pattern that remains stable
across these transcript-selection strategies is less likely to be driven by annotation
multiplicity.
