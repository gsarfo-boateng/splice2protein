# Input architecture in Splice2Protein

The consequence engine is now separated from caller-specific parsing.

```text
rMATS JC/JCEC -----------------> RmatsInputAdapter ----+
                                                       |
Generic event TSV ------------> GenericTsvInputAdapter +--> SpliceEvent
                                                               |
                                                               v
                                                     transcript compatibility
                                                               |
                                                               v
                                                     transcript prioritization
                                                               |
                                                               v
                                                     isoform reconstruction
                                                               |
                                                               v
                                                        protein prediction
```

Core classes now consume `SpliceEvent`, not `RmatsEvent`.

This means future native adapters can translate caller-specific output into the
same interface without rewriting the protein-consequence engine.

Candidate future adapters include:

```text
SUPPA2
MAJIQ
Whippet
SplAdder
long-read event callers
```

Splice2Protein currently provides native input adapters for rMATS, LeafCutter,
and SUPPA2, together with a caller-independent generic TSV interface. Additional
splicing callers can be integrated through the generic TSV schema where the
required event geometry is available, or through a dedicated input adapter.
