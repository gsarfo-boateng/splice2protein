package org.splice2protein;

import picocli.CommandLine;
import picocli.CommandLine.*;
import org.splice2protein.util.CitationPrinter;
import java.nio.file.Path;
import java.util.concurrent.Callable;

@Command(
        name = "splice2protein",
        mixinStandardHelpOptions = true,
        version = "1.1.0",
        description = "Predict transcript and protein consequences of alternative-splicing events."
)
public class Main implements Callable<Integer> {

    @Option(names="--gtf", required=true, description="Transcript annotation GTF matching the input genome assembly")
    Path gtf;

    @Option(names="--fasta", required=true, description="Reference genome FASTA matching the annotation and splicing coordinates")
    Path fasta;

    @Option(
            names={"-i","--input"},
            required=true,
            description="Input rMATS file, comparison directory, or root directory containing one or more comparisons"
    )
    Path input;

    @Option(
            names="--format",
            defaultValue="rmats",
            description="Input format. Currently supported: ${COMPLETION-CANDIDATES}"
    )
    InputFormat format;

    @Option(
            names="--count-mode",
            defaultValue="AUTO",
            description="rMATS count table selection: ${COMPLETION-CANDIDATES}. AUTO prefers JCEC when both JCEC and JC exist."
    )
    CountMode countMode;

    @Option(names="--out", required=true, description="Output directory")
    Path out;

    @Option(names="--fdr", defaultValue="0.05", description="FDR cutoff")
    double fdr;

    @Option(names="--dpsi", defaultValue="0.10", description="Absolute delta PSI cutoff")
    double dpsi;

    @Option(
            names="--transcript-priority",
            defaultValue="ALL",
            description="Transcript selection: ${COMPLETION-CANDIDATES}. EXPRESSION requires --sample-sheet."
    )
    TranscriptPriorityMode transcriptPriority;

    @Option(
            names="--sample-sheet",
            description="TSV mapping comparison/group/sample to Salmon quant.sf for expression-aware transcript ranking"
    )
    Path sampleSheet;

    @Option(
            names="--salmon-dir",
            description="Optional Salmon root directory. Used as <salmon-dir>/<sample>/quant.sf when quant_sf is omitted from the sample sheet"
    )
    Path salmonDir;

    @Option(
            names="--min-tpm",
            defaultValue="1.0",
            description="Minimum TPM used for expression support"
    )
    double minTpm;

    @Option(
            names="--min-replicates",
            defaultValue="2",
            description="Minimum number of replicates at --min-tpm in at least one comparison group"
    )
    int minReplicates;

    @Option(names="--interpro", description="Optional InterProScan TSV to import into SQLite")
    Path interpro;

    public enum InputFormat {
        rmats
    }

    public enum CountMode {
        AUTO,
        JCEC,
        JC,
        BOTH
    }

    public enum TranscriptPriorityMode {
        ALL,
        PRIMARY,
        EXPRESSION,
        ANNOTATION,
        TOP3
    }

    @Override
    public Integer call() throws Exception {
        if (minTpm < 0) {
            throw new IllegalArgumentException("--min-tpm must be >= 0");
        }
        if (minReplicates < 1) {
            throw new IllegalArgumentException("--min-replicates must be >= 1");
        }
        if (transcriptPriority == TranscriptPriorityMode.EXPRESSION && sampleSheet == null) {
            throw new IllegalArgumentException(
                    "--transcript-priority EXPRESSION requires --sample-sheet"
            );
        }
        if (salmonDir != null && sampleSheet == null) {
            throw new IllegalArgumentException(
                    "--salmon-dir requires --sample-sheet so samples can be assigned to comparisons/groups"
            );
        }

        new Pipeline(
                gtf,
                fasta,
                input,
                out,
                fdr,
                dpsi,
                interpro,
                format,
                countMode,
                transcriptPriority,
                sampleSheet,
                salmonDir,
                minTpm,
                minReplicates
        ).run();
        // Print citation only after a successful run
        CitationPrinter.printCitation();

        return 0;
    }

    public static void main(String[] args) {
        int code = new CommandLine(new Main()).execute(args);
        System.exit(code);
    }
}
