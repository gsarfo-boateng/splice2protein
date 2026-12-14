# Consequence edge-case synthetic truth set

This suite complements `validation/all_event_types/`.

The all-event-type suite validates event geometry and strand reconstruction. This suite
targets consequence-classification behavior and classifier precedence.

Current fixtures cover:

- frameshift;
- predicted NMD;
- start-codon disruption;
- possible stop loss / extended ORF;
- 5' UTR-only events on `+` and `-` strands;
- 3' UTR-only events on `+` and `-` strands;
- no predicted protein change despite splice-boundary movement;
- partial 5' CDS;
- partial 3' CDS;
- partial CDS at both ends;
- equal-length MXE exon swap (`in_frame_substitution`).

Important precedence rules tested include:

```text
predicted NMD (the event changes NMD sensitivity) > UTR-only > frameshift
partial-CDS local classification > stop-loss classification
UTR-only classification > downstream protein consequence labels
```

Expected proteins are defined independently in the fixture generator and are checked
against `predicted_proteins.fasta`.

Run from the repository root:

```bash
bash validation/consequence_edge_cases/run.sh
```

The runner performs a full Maven build, the existing regression suite, and then the
edge-case truth-set validation.
