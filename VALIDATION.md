# Development validation for Splice2Protein 1.2.1

The dependency-free source tree was checked with the JDK compiler using:

```bash
javac --release 17
```

The resulting JAR was inspected with `jdeps`; it resolves only to `java.base`.

A synthetic smoke test is included as `smoke_test.sh`. The test builds a small indexed FASTA, GTF, and generic SE event, runs the complete pipeline, and checks that the expected output files and automatic citation block are produced.

Run:

```bash
./build.sh
./smoke_test.sh
```

Expected result:

```text
Smoke test passed.
```

This smoke test checks program wiring and the local FASTA reader. It is not a biological benchmark. Release-quality validation should additionally compare reconstructed canonical proteins against trusted reference translations and benchmark event reconstruction across all supported event classes.
