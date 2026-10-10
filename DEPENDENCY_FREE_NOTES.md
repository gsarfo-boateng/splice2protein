# Dependency-free core notes

Splice2Protein 1.2.1 removes the four Java runtime dependencies used in earlier builds.

| Earlier component | 1.2.1 replacement |
|---|---|
| picocli | small command-line parser in `cli/CliOptions.java` |
| HTSJDK | indexed FASTA reader in `io/FastaReference.java` |
| SQLite JDBC | TSV/FASTA outputs plus `run_metadata.tsv` |
| SLF4J NOP | standard output/error streams |

The goal is not to avoid established software for its own sake. The pieces replaced here are small enough to maintain locally and removing them makes the core JAR easier to move between workstations, clusters, and operating systems.

The reference FASTA still needs a `.fai` index. The index is a simple text format and is read directly by Splice2Protein. Creating that file is a preprocessing step and is not a runtime dependency.

The code intentionally favors direct, ordinary Java over framework-heavy abstractions. Input adapters remain separate because rMATS and generic TSV coordinates require different parsing rules, while the biological consequence engine is shared.
