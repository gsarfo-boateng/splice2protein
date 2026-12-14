# Real-reference GENCODE protein validation

This is the third Splice2Protein validation layer. It uses a matched annotation GTF,
genome FASTA, and official GENCODE protein-translation FASTA.

The suite selects a deterministic 30-transcript panel:

| Complexity | `+` strand | `-` strand |
|---|---:|---:|
| simple, 3-5 exons | 5 | 5 |
| moderate, 6-10 exons | 5 | 5 |
| complex, >=11 exons | 5 | 5 |

Selection is restricted to complete protein-coding transcripts on primary chromosomes
with annotated start/stop codons, standard amino-acid sequences, and an internal fully
coding exon whose length is divisible by three. One transcript per gene is retained.

Before Splice2Protein is run, an independent Python reconstruction translates each
native transcript directly from the genome and GTF. Only transcripts whose independent
protein exactly matches the official GENCODE protein are admitted to the panel.

A mini-GTF containing only the selected transcripts removes transcript-prioritization
ambiguity. A synthetic SE event targets one native internal exon; therefore the
Splice2Protein `inclusion` form is the native annotated transcript.

The strict pass criterion is:

```text
Splice2Protein inclusion protein
    == independent genome + GTF reconstruction
    == official GENCODE protein
```

Run with the default local GENCODE v49 / GRCh38 reference paths:

```bash
bash validation/real_reference/run.sh
```

Or supply three explicit matched reference files:

```bash
bash validation/real_reference/run.sh \
  /path/to/annotation.gtf \
  /path/to/genome.fa \
  /path/to/pc_translations.fa
```

The genome FASTA must have a matching `.fai` index. If it is absent and `samtools` is
available, the runner creates the index automatically.
