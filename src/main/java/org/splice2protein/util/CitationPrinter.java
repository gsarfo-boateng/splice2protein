package org.splice2protein.util;

public final class CitationPrinter {

    private CitationPrinter() {
        // Utility class
    }

    public static void printCitation() {

        System.out.println();
        System.out.println("Splice2Protein citation");
        System.out.println("=======================");
        System.out.println("Boateng-Sarfo G. Splice2Protein v1.1.1:");
        System.out.println(
                "transcript-aware prediction of protein consequences from alternative splicing."
        );
        System.out.println("GitHub repository:");
        System.out.println(
                "https://github.com/gsarfo-boateng/splice2protein"
        );
        System.out.println();
        System.out.println(
                "If Splice2Protein contributed to your analysis, please cite the software."
        );
        System.out.println();
        System.out.println("Input-method reminders:");
        System.out.println(
                "- rMATS input: please also cite rMATS."
        );
        System.out.println(
                "- Expression-aware transcript prioritization: please also cite Salmon."
        );
        System.out.println();
    }
}