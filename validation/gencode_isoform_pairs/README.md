# GENCODE isoform-pair benchmark

This benchmark measures how often Splice2Protein reconstructs the annotated protein of one GENCODE
transcript from a second transcript of the same gene plus the single splicing event that separates
them. The result is reported by event type, strand and input format, for example:

```text
rmats    reconstructs the annotated protein for 100.00% of N GENCODE isoform pairs (95% CI ...)
```

## How the pairs are chosen

`build_pairs.py` reads the GTF, the genome and the GENCODE translations FASTA. It admits a transcript
only if all of the following hold:

- it is on a primary chromosome (chr1-22, X, Y);
- its biotype is `protein_coding` or `nonsense_mediated_decay`;
- it has annotated start and stop codons;
- it carries no `cds_start_NF`, `cds_end_NF`, `mRNA_start_NF`, `mRNA_end_NF`, `readthrough_transcript`,
  `PAR`, `selenocysteine` or `non_canonical_genetic_code` tag;
- its official protein uses only the 20 standard amino acids;
- an independent Python translation of the transcript, from the genome and the GTF, equals its
  official GENCODE protein exactly.

The final check means that every reference protein in the benchmark has been reproduced once already
without Splice2Protein.

For every ordered pair of admitted transcripts of one gene (A, the transcript Splice2Protein is given;
B, the target), the pair is kept when B differs from A by exactly one canonical event and both use the
same annotated start codon:

| Event | B compared with A | Directions |
|---|---|---|
| SE | lacks one internal exon of A | A carries the exon |
| RI | joins two adjacent exons of A, keeping the intron | A is spliced |
| MXE | swaps one internal exon for a non-overlapping one, same neighbours | both |
| A5SS / A3SS | moves one splice site of one exon; the other boundary is unchanged, and the moved boundary is not the transcript's first or last base | both |

A5SS and A3SS follow strand. On `+`, a moved exon end is a donor (A5SS) and a moved start is an
acceptor (A3SS); on `-` the reverse.

SE and RI run in one direction only because Splice2Protein builds the alternative form from a
transcript that carries the exon (SE) or splices the intron (RI).

## What is run

The same events are written three ways and Splice2Protein runs on each, using a GTF of the paired
transcripts with `--transcript-priority all`:

- `generic/events.s2p.tsv`: generic TSV, 1-based coordinates;
- `rmats/GENCODE_PAIRS/*.MATS.JC.txt`: rMATS tables with 0-based starts and rMATS flank columns;
- `suppa2/GENCODE_PAIRS.dpsi`: SUPPA2 local-event IDs, resolved against the annotation.

The three runs therefore test each caller's coordinate convention as well as the reconstruction.

## What is scored

`score_pairs.py` reads the row for transcript A and scores four things.

- **Target protein (the headline).** The form that Splice2Protein reconstructs must translate to B's
  official GENCODE protein, residue for residue. Failures are split into *different protein* (wrong
  sequence) and *no result* (the event was not projected or matched).
- **Reference protein.** The form that Splice2Protein reports as A's own structure must translate to
  A's official protein.
- **Consequence label.** The label is compared with the annotated kind of change:
  - *identical* proteins should be labelled `utr_only` or `no_predicted_protein_change`;
  - when both transcripts use the same annotated stop codon, the change is internal and in frame, and
    should get an in-frame label;
  - when the stop codon moves, the C-terminus changes, and the label should be a frameshift,
    premature-stop or extension label.

  The stop codon is taken from the GTF, so this truth does not depend on Splice2Protein's own
  translation. Rows labelled `predicted_nmd` are excluded from this comparison.
- **NMD.** The NMD call for the reconstructed form is compared with B's biotype
  (`nonsense_mediated_decay` or `protein_coding`). GENCODE assigns this biotype largely by the same
  50-nt rule, so agreement shows that the rule is implemented as GENCODE applies it. It is not a
  biological validation of NMD.

  Splice2Protein calls a form NMD-sensitive when, in its cDNA, the last nucleotide before the last
  exon-exon junction lies more than 50 nt downstream of the first nucleotide of the stop codon.

Each table is reported for all pairs, and separately for pairs whose two official proteins differ.
Pairs with identical proteins (the event lies in the UTR) are the easier half.

The 95% confidence intervals are Wilson score intervals.

## Negative control

`run.sh` also re-runs the rMATS tables with every 0-based start shifted by one base, which is the
commonest coordinate mistake in this kind of tool. The run fails if that control still reconstructs
more than half of the pairs, so a perfect score cannot come from a benchmark that cannot fail.

## Run

```bash
bash validation/gencode_isoform_pairs/run.sh \
  /path/to/gencode.v49.annotation.gtf.gz \
  /path/to/GRCh38.primary_assembly.genome.fa \
  /path/to/gencode.v49.pc_translations.fa.gz
```

Or set `S2P_GTF`, `S2P_GENOME` and `S2P_PROTEINS` and run `bash validation/gencode_isoform_pairs/run.sh`.

- The GTF and the translations FASTA may be gzipped.
- The genome must be uncompressed, with a `.fai` index; the runner creates the index with `samtools`
  if it is missing.
- `S2P_MAX_PER_TYPE=N` keeps a random N pairs per event type, reproducible with seed 1.
- `S2P_SKIP_BUILD=1` reuses `target/splice2protein.jar`.
- Python 3 standard library only; Java 17.

## Output

In `build/validation/gencode_isoform_pairs/`:

| File | Contents |
|---|---|
| `accuracy_all_formats.tsv` | pairs, reconstructed, different protein, no result, accuracy and 95% CI by input format, event type and strand, for all pairs and for protein-changing pairs |
| `score_<format>/pair_results.tsv` | one row per pair |
| `score_<format>/mismatches.tsv` | pairs not reconstructed, with the reason |
| `score_<format>/label_concordance.tsv` | official kind of change against the label group |
| `score_<format>/nmd_concordance.tsv` | NMD call against the GENCODE biotype |
| `pairs/build_summary.tsv` | transcripts admitted and excluded (by reason), and pairs by event type and strand |
| `pairs/expected.tsv` | each pair, its event ID in each input format, and both official proteins |

## Result on GENCODE v49

| Input | Pairs | Reconstructed | 95% CI | Different protein | No result |
|---|---:|---:|---|---:|---:|
| generic | 8,744 | 8,744 (100%) | 99.96-100% | 0 | 0 |
| rMATS | 8,744 | 8,744 (100%) | 99.96-100% | 0 | 0 |
| SUPPA2 | 8,744 | 8,674 (99.20%) | 98.99-99.37% | 0 | 70 |

Counts by event type and strand, labels, NMD and the negative control are in `docs/VALIDATION.md`.

## Scope

The benchmark tests event parsing, coordinate conventions, transcript matching, isoform construction,
translation and consequence labelling against an independent truth: GENCODE's own proteins. It does not
test whether an event is real or which transcript is expressed in a sample; the transcript is given.
Those questions belong to the real-data suites and to `--transcript-priority expression`.

SUPPA2 describes an alternative splice site by its two junctions only. When the annotation offers more
than one exon pair with those junctions, Splice2Protein reports the event as unresolved in
`suppa2_projection.tsv` rather than choosing one. Such pairs count as *no result*.
