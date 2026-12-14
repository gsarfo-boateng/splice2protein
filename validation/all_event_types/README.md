# All-event-type synthetic truth set

This validation suite tests the core reconstruction/consequence engine across the
complete canonical event-by-strand matrix:

| Event | `+` strand | `-` strand |
|---|---:|---:|
| SE | yes | yes |
| A5SS | yes | yes |
| A3SS | yes | yes |
| MXE | yes | yes |
| RI | yes | yes |

The first-stage truth set deliberately uses complete CDS models and in-frame events.
Its purpose is to validate event geometry, strand handling, transcript reconstruction,
coding-length differences, exact translated proteins, and consequence labels before
adding more difficult frameshift/NMD/start/stop cases.

Expected protein sequences are defined independently in the fixture generator. Examples
include:

```text
SE inclusion: MAAAEEEGGG
SE skipping:  MAAAGGG

RI spliced:   MAAAGGG
RI retained:  MAAAPPGGG
```

The validator checks:

- exactly 10 consequence rows;
- all five event types on both strands;
- exact form names;
- exact transcript nucleotide lengths;
- exact coding-nucleotide differences;
- frame preservation;
- exact protein lengths;
- exact protein FASTA sequences;
- expected consequence/severity;
- complete-CDS status;
- CDS phase-chain consistency;
- one selected transcript per event;
- zero failed events.

Run from the repository root:

```bash
bash validation/all_event_types/run.sh
```

The runner intentionally performs:

```text
mvn clean package
./smoke_test.sh
10-event synthetic truth-set validation
```

so the new validation does not replace the existing regression suite.

After this geometry matrix is stable, the next validation layer should add controlled
fixtures for frameshift, predicted NMD, start-codon disruption, stop-loss/extended ORF,
UTR-only changes, and partial-CDS behavior.
