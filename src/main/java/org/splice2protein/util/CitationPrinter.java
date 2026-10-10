package org.splice2protein.util;

import org.splice2protein.Main;

public final class CitationPrinter {

    private CitationPrinter() {
    }

    public static void printSoftwareCitation() {
        System.out.println("If you use Splice2Protein, please cite:");
        System.out.println(
                "Boateng-Sarfo G. Splice2Protein: transcript-aware reconstruction and prediction "
                        + "of protein consequences from alternative splicing. Version "
                        + Main.VERSION + ", 2026."
        );
        System.out.println();
        System.out.println("Splice2Protein v" + Main.VERSION);
        System.out.println(
                "Transcript-aware reconstruction and prediction of protein consequences "
                        + "from alternative splicing"
        );
        System.out.println("https://github.com/gsarfo-boateng/splice2protein");
    }

    public static void printCitation(
            Main.InputFormat format,
            Main.TranscriptPriorityMode transcriptPriority
    ) {
        System.out.println();
        printSoftwareCitation();

        if (format == Main.InputFormat.rmats
                || format == Main.InputFormat.leafcutter
                || format == Main.InputFormat.suppa2
                || transcriptPriority == Main.TranscriptPriorityMode.EXPRESSION) {
            System.out.println();
            System.out.println("Input-method reminders:");

            if (format == Main.InputFormat.rmats) {
                System.out.println("- rMATS input: please also cite rMATS.");
            }
            if (format == Main.InputFormat.leafcutter) {
                System.out.println("- LeafCutter input: please also cite LeafCutter.");
            }
            if (format == Main.InputFormat.suppa2) {
                System.out.println("- SUPPA2 input: please also cite SUPPA2.");
            }

            if (transcriptPriority == Main.TranscriptPriorityMode.EXPRESSION) {
                System.out.println(
                        "- Expression-aware transcript prioritization: please also cite Salmon."
                );
            }
        }

        System.out.println();
    }
}
