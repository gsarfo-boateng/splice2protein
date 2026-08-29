# Development validation for 1.1.0

The 1.1.0 source tree was checked with Java 17 syntax/type compilation using local
stubs for the two external APIs used by the project (picocli and HTSJDK). All project
Java source files compiled successfully under `javac --release 17`.

The new transcript-prioritization components were additionally exercised with small
synthetic files for:

- sample-sheet parsing;
- Salmon `quant.sf` parsing;
- GENCODE-style pipe-delimited transcript names;
- numeric transcript-version normalization;
- group-specific mean TPM calculations;
- replicate support calculations;
- expression-tier ranking;
- expression-based primary transcript selection;
- annotation-only MANE/APPRIS/canonical ranking; and
- GTF repeated `tag` parsing.

A full Maven build was not executed in the authoring environment because Maven and
external network dependency retrieval were unavailable there. The supplied HPC
Apptainer installer performs the real Maven build with Java 17 on the target cluster.
