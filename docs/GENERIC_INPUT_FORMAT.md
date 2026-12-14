# Generic splice-event TSV input

Splice2Protein 1.2.0 introduced a caller-independent input adapter:

```bash
--format generic
```

The generic adapter allows events from other splicing workflows to be converted
into one canonical TSV rather than requiring the core consequence engine to know
how every upstream caller stores coordinates.

This is a **generic interchange format** for callers that do not have a native
Splice2Protein adapter. Splice2Protein 1.2.1 has native adapters for rMATS,
LeafCutter, and SUPPA2. Other callers such as MAJIQ, Whippet, SplAdder, or DEXSeq
must be converted to the generic event schema when their event geometry can be
represented as one of the supported canonical event classes.

## Coordinate convention

All generic event coordinates are:

```text
1-based, inclusive
```

Splice2Protein converts these internally before using its reconstruction engine.
Do not provide rMATS 0-based start coordinates to `--format generic`.

## Common columns

Every row requires:

| Column | Meaning |
|---|---|
| `comparison` | Differential comparison name. Must match the sample-sheet comparison when expression prioritization is used. |
| `event_type` | `SE`, `A5SS`, `A3SS`, `MXE`, or `RI`. |
| `event_id` | Event identifier unique within a comparison/event type. |
| `gene_id` | Gene identifier. May be blank if `gene_symbol` is populated. |
| `gene_symbol` | Gene symbol. May be blank if `gene_id` is populated. |
| `chr` | Chromosome/contig name matching the GTF and FASTA. |
| `strand` | `+` or `-`. |
| `fdr` | Adjusted significance value used by `--fdr`. |
| `dpsi` | Differential PSI/effect size used by `--dpsi`. |

At least one of `gene_id` or `gene_symbol` must be populated for each row.

Accepted aliases include `chrom`/`chromosome`, `q_value`/`qvalue`/`padj`, and
`delta_psi` for `dpsi`.

## Optional dPSI convention columns

Splice2Protein reports `form1_dpsi_group2_minus_group1`, the change in form1 usage from
group 1 to group 2, on the same scale for every caller. For generic input it can only do
this if you declare what your `dpsi` measures:

| column | values |
|---|---|
| `dpsi_form` | `form1`, `form2`, or a form name: `inclusion`/`skipping` (SE), `long`/`short` (A5SS, A3SS), `exon1`/`exon2` (MXE, genomic order), `spliced`/`retained` (RI) |
| `dpsi_direction` | `group2_minus_group1` or `group1_minus_group2` |

Without them the oriented column is left empty and `dpsi` is passed through unchanged.

## Event-specific columns

### Skipped exon (`SE`)

```text
exon_start
exon_end
```

Optional for `SE` and `MXE`: `upstream_exon_end` and `downstream_exon_start` (1-based), the two
ends of the caller's skipping junction. When given (both or neither), transcripts that join the
event's exon(s) to these flanking exons are preferred, and `flanks_match` reports the result.

### Alternative 5' splice site (`A5SS`)

```text
long_exon_start
long_exon_end
short_exon_start
short_exon_end
```

### Alternative 3' splice site (`A3SS`)

```text
long_exon_start
long_exon_end
short_exon_start
short_exon_end
```

### Mutually exclusive exon (`MXE`)

```text
exon1_start
exon1_end
exon2_start
exon2_end
```

### Retained intron (`RI`)

```text
upstream_exon_start
upstream_exon_end
downstream_exon_start
downstream_exon_end
retained_region_start
retained_region_end
```

For RI, `retained_region_start` to `retained_region_end` should describe the
continuous exon-like interval in the retained form that replaces the two flanking
exons plus intervening intron in the current reconstruction model.

## Mixed event-type file

A single TSV may contain all five event types. Use a superset header containing
all event-specific coordinate columns and leave irrelevant columns blank.

See:

```text
tests/behaviour_tests.py (which writes a complete generic events table)
```

## Example command

```bash
splice2protein \
  --format generic \
  --input events.s2p.tsv \
  --gtf annotation.gtf \
  --fasta genome.fa \
  --fdr 0.05 \
  --dpsi 0.10 \
  --transcript-priority ANNOTATION \
  --out protein_consequences
```

Expression-aware prioritization works exactly as it does for rMATS:

```bash
splice2protein \
  --format generic \
  --input events.s2p.tsv \
  --gtf annotation.gtf \
  --fasta genome.fa \
  --sample-sheet samples.tsv \
  --salmon-dir /path/to/salmon \
  --transcript-priority EXPRESSION \
  --min-tpm 1 \
  --min-replicates 2 \
  --out protein_consequences
```

The `comparison` values in `events.s2p.tsv` must match those in the sample sheet.

## Directory input

A single generic TSV can always be supplied directly. If `--input` points to a
directory, Splice2Protein recursively discovers files with these names/suffixes:

```text
*.s2p.tsv
*.splice2protein.tsv
*.generic.tsv
generic_events.tsv
```

This restriction prevents unrelated TSV files such as sample sheets from being
mistaken for event tables.

## Important limitations

The generic adapter does not infer splice-event geometry from junction-only or
transcript-only caller output. The converter upstream of Splice2Protein must map
that caller's event representation to one of the five supported event geometries.

The current consequence engine still supports these event classes:

```text
SE
A5SS
A3SS
MXE
RI
```

Adding the generic adapter separates input parsing from consequence prediction,
which makes future native caller adapters possible without rewriting the core
translation and consequence logic.
