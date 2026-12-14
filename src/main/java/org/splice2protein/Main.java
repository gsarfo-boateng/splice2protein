package org.splice2protein;

import org.splice2protein.cli.CliOptions;
import org.splice2protein.plot.PlotRunner;
import org.splice2protein.structure.AlphaFoldResultImporter;
import org.splice2protein.util.CitationPrinter;

import java.util.Locale;

public final class Main {

    public static final String VERSION = "1.2.1";

    public enum InputFormat {
        rmats,
        leafcutter,
        suppa2,
        generic
    }

    public enum CountMode {
        AUTO,
        JCEC,
        JC,
        BOTH
    }

    public enum SuppaPvalueMode {
        BH,
        AS_IS
    }

    public enum TranscriptPriorityMode {
        ALL,
        PRIMARY,
        EXPRESSION,
        ANNOTATION,
        TOP3
    }

    public enum PlotFormat {
        none,
        svg,
        pdf,
        png,
        html,
        all
    }

    public enum StructureFormat {
        fasta,
        alphafold3,
        both
    }

    private Main() {
    }

    public static void main(String[] args) {
        int exitCode = run(args);
        if (exitCode != 0) {
            System.exit(exitCode);
        }
    }

    static int run(String[] args) {
        try {
            CliOptions options = CliOptions.parse(args);

            if (options.help()) {
                CliOptions.printHelp(System.out);
                return 0;
            }

            if (options.version()) {
                System.out.println("splice2protein " + VERSION);
                return 0;
            }

            if (options.citation()) {
                CitationPrinter.printSoftwareCitation();
                return 0;
            }

            options.validate();

            new Pipeline(
                    options.gtf(),
                    options.fasta(),
                    options.input(),
                    options.out(),
                    options.fdr(),
                    options.effectiveDpsi(),
                    options.interpro(),
                    options.format(),
                    options.countMode(),
                    options.transcriptPriority(),
                    options.sampleSheet(),
                    options.salmonDir(),
                    options.minTpm(),
                    options.minReplicates(),
                    options.structurePrep(),
                    options.structureFormat(),
                    options.structureMinAa(),
                    options.structureSeeds(),
                    options.structureIncludeNmd(),
                    options.comparisonName(),
                    options.suppaPvalueMode(),
                    options.domains(),
                    options.hmmerDomtbl(),
                    options.domainDatabases()
            ).run();

            if (options.alphafoldResults() != null) {
                int imported = AlphaFoldResultImporter.importResults(
                        options.out().resolve("structure"),
                        options.alphafoldResults()
                );
                System.err.println("alphafold results imported: " + imported);
                System.err.println("alphafold summary: "
                        + options.out().resolve("structure/alphafold_summary.tsv"));
            }

            if (options.plotFormat() != PlotFormat.none) {
                PlotRunner.run(
                        options.out(),
                        options.plotFormat(),
                        options.rscript(),
                        options.plotPalette(),
                        options.plotColors()
                );
            }

            CitationPrinter.printCitation(
                    options.format(),
                    options.transcriptPriority()
            );

            return 0;
        } catch (IllegalArgumentException e) {
            System.err.println("error: " + e.getMessage());
            System.err.println();
            System.err.println("run 'splice2protein --help' for usage.");
            return 2;
        } catch (Exception e) {
            System.err.println("error: " + e.getMessage());
            e.printStackTrace(System.err);
            return 1;
        }
    }

    public static String lowerEnum(Enum<?> value) {
        return value == null ? "" : value.name().toLowerCase(Locale.ROOT);
    }
}
