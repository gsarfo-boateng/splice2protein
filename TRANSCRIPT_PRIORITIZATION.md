# Transcript prioritization in Splice2Protein 1.1.0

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

A transcript is expression-supported when:

```text
max_group_mean_TPM >= --min-tpm
```

and at least one group has:

```text
number of replicates with TPM >= --min-tpm >= --min-replicates
```

Defaults are TPM >= 1 and at least 2 replicates.

## Ranking

With Salmon expression enabled:

```text
expression supported
    > expression tier
    > replicate support
    > max group mean TPM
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

One transcript is selected using protein-coding/MANE/APPRIS/canonical/basic annotations
without Salmon expression.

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
