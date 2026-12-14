# input formats

splice2protein 1.2.1 accepts caller-specific differential-splicing outputs through input adapters and converts them to one internal event representation.

## rmats

```bash
--format rmats
```

supported event classes are `SE`, `MXE`, `RI`, `A3SS`, and `A5SS`. `--count-mode` controls JC/JCEC discovery:
`auto` (default) uses JCEC when both tables exist for an event class, `jc` or `jcec` uses only that table, and
`both` keeps events significant in either table, reporting each event once (with its JCEC statistics when it
is significant in both).

## suppa2

```bash
--format suppa2 \
--input comparison.dpsi
```

splice2protein accepts SUPPA2 local-event `.dpsi` output. SUPPA2 event labels are normalized as:

```text
SE -> SE
MX -> MXE
RI -> RI
A3 -> A3SS
A5 -> A5SS
```

`AF` and `AL` are skipped because they are outside the current five-event protein-consequence model. SUPPA2 `.dpsi` files contain p-values rather than a uniform FDR column. By default, splice2protein applies Benjamini-Hochberg adjustment separately within each `.dpsi` file and comparison, and applies `--fdr` to the resulting adjusted values. If SUPPA2 was run once per event type (one `.dpsi` file per type), each event type is therefore corrected separately:

```bash
--suppa-pvalue-mode bh
```

If the supplied SUPPA2 `.dpsi` p-values were already corrected, for example by running SUPPA2 with gene-level correction, use:

```bash
--suppa-pvalue-mode as_is
```

In `as_is` mode the supplied significance value is retained without another adjustment. A `suppa2_projection.tsv` audit file records projected, skipped, or unresolved local events.

## leafcutter

```bash
--format leafcutter \
--input /path/to/leafcutter/results \
--comparison-name treated_vs_control
```

accepted result pairs are:

```text
<prefix>_cluster_significance.txt
<prefix>_effect_sizes.txt
```

LeafCutter tests differential intron usage in intron clusters rather than emitting exon-defined event classes directly. Splice2Protein therefore uses the supplied GTF as an annotation projection layer.

The current conservative projector emits:

```text
SE
A3SS
A5SS
```

only when the junction topology maps unambiguously to annotated exons. For `SE`, the event dPSI is defined as the negative LeafCutter deltaPSI of the skipping junction. For `A3SS/A5SS`, dPSI is the LeafCutter deltaPSI of the junction corresponding to the longer exon form. These definitions are recorded in the event fields and projection diagnostics.

Junction usage is a share of all reads in the cluster, and both inclusion junctions count toward it, so these values are smaller than exon-inclusion PSI changes for the same event (for example, inclusion going from 50/50/50 to 80/80/20 reads moves exon PSI by 0.30 but skip-junction usage by 0.22). `--leafcutter-dpsi <x>` sets a separate |dPSI| cutoff for LeafCutter input; without it `--dpsi` is used. The cutoff applied is recorded as `dpsi_cutoff` in `run_metadata.tsv`.

Splice2Protein does not infer `RI` from LeafCutter junction-only results because intron retention requires retained-intron evidence that is not encoded by an excised-junction cluster alone. Complex or ambiguous clusters are retained in `leafcutter_projection.tsv` as unresolved rather than forced into a canonical event class.

## generic tsv

```bash
--format generic
```

see `GENERIC_INPUT_FORMAT.md` for the caller-independent schema.

## coordinate and annotation requirements

The GTF and FASTA must use the same genome assembly. Caller coordinates must also refer to that assembly. Splice2Protein normalizes common `chr` versus non-`chr` chromosome naming while projecting SUPPA2 and LeafCutter events, but it does not perform genome-build lift-over.
