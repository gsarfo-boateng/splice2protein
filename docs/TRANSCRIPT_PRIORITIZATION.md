# Transcript prioritization in Splice2Protein 1.2.1

## Why prioritization is necessary

A single differential splicing event can be compatible with multiple annotated
transcripts. Treating all compatible transcripts as independent biological outcomes
can overweight genes with many annotated isoforms and can include transcript models
that are not detectably expressed in the samples.

Splice2Protein therefore retains every compatible transcript in an audit table but can
select one or a small number of biologically supported transcript models before protein
reconstruction.

## Expression evidence

For each comparison, the sample sheet defines `group1` and `group2`. Salmon TPM is
summarized independently for each transcript in each group.

The core expression value is:

```text
max_group_mean_TPM = max(group1_mean_TPM, group2_mean_TPM)
```

This prevents a transcript that is strongly expressed in only one condition from being
penalized by averaging its TPM across both conditions.

A transcript is expression-supported when one and the same group has both:

```text
group mean TPM >= --min-tpm
number of replicates with TPM >= --min-tpm >= --min-replicates
```

Defaults are TPM >= 1 and at least 2 replicates. A warning is printed if `--min-replicates`
exceeds the size of every group, since nothing can then be supported.

Expression tiers scale with `--min-tpm` (t): high >= 10t, moderate >= t, low >= 0.1t,
very_low > 0. At the default t = 1 TPM these are 10 / 1 / 0.1 TPM.

## Ranking

For SE and MXE events, the second key is whether the transcript joins the event's exon(s) to
the flanking exons the caller reported: the exon just upstream must end where the caller's
upstream exon ends and the exon just downstream must start where the caller's downstream exon
starts, i.e. the transcript uses the caller's skipping junction. rMATS reports these flanks;
SUPPA2 and LeafCutter projections carry them from the event coordinates; generic input can give
`upstream_exon_end` and `downstream_exon_start`. The result is recorded in `flanks_match`
(`true`, `false`, or empty when the caller gave no flanks), in both output tables. All
transcripts of one event share the same flank information, so the key has no effect on events
without flanks.

In every mode, the first key is the coding class: transcripts with an annotated CDS
rank ahead of CDS-bearing NMD / non-stop-decay models, which rank ahead of transcripts
without a CDS. Protein consequences can only be predicted from a CDS, so a coding model
is never displaced by a better-expressed non-coding one.

With Salmon expression enabled:

```text
coding class
    > flanks match (SE, MXE)
    > expression supported
    > expression tier
    > max group mean TPM
    > replicate support
    > CDS completeness
    > protein-coding status
    > MANE Select
    > MANE Plus Clinical
    > APPRIS principal
    > Ensembl canonical
    > GENCODE basic
    > transcript ID
```

The final transcript ID criterion only makes ties deterministic.

## Selection modes

### ALL

Every compatible transcript is analyzed. This is the broad sensitivity-analysis mode.

### PRIMARY

The highest-ranked transcript is analyzed. Expression is used when a sample sheet is
provided. If no transcript meets expression support, the best unsupported transcript is
still used.

### EXPRESSION

The highest-ranked expression-supported transcript is analyzed. If no compatible
transcript passes support, no protein consequence is emitted for that event. The
candidate transcripts and their rankings remain in `transcript_prioritization.tsv`.

### ANNOTATION

One transcript is selected using coding class, flank match, CDS completeness, then
protein-coding/MANE/APPRIS/canonical/basic annotations, without Salmon expression.

### TOP3

The three highest-ranked compatible transcripts are analyzed.

## Recommended analysis strategy

For main biological figures:

```text
--transcript-priority EXPRESSION
--min-tpm 1
--min-replicates 2
```

For sensitivity analysis, compare the consequence distribution against:

```text
--transcript-priority PRIMARY
```

and, when needed:

```text
--transcript-priority ALL
```

A conclusion that remains stable across these levels is less likely to be driven by
annotation multiplicity.
