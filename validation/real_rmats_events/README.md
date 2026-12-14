# Real observed rMATS event validation

Layer 4 provides a reusable framework for validating significant real rMATS JCEC events against a matched genome, annotation, and protein reference. Private development datasets and event-level outputs are not distributed.

Selection thresholds remain fixed at `FDR <= 0.05` and `|IncLevelDifference| >= 0.10`. The deterministic target panel contains 10 SE and 5 each of A5SS, A3SS, MXE, and RI events (30 total).

An event is admitted only when it maps cleanly to a complete protein-coding GENCODE transcript, the native transcript independently reproduces the official GENCODE protein, the rMATS geometry is compatible with that transcript, the altered region is in coding space, and both splice forms can be independently translated to a stop codon.

Expected proteins are reconstructed independently from raw rMATS coordinates + GENCODE v49 transcript structure + GRCh38 genomic sequence. The selected raw rMATS rows are written to a filtered five-file JCEC directory and passed through Splice2Protein's native rMATS adapter using a one-transcript-per-gene mini-GTF.

The validator requires exact agreement for transcript selection, form names, both protein sequences and lengths, coding nucleotide delta, frame status, NMD status, consequence, severity, FDR, and delta-PSI.

Run:

```bash
bash validation/real_rmats_events/run.sh
```
