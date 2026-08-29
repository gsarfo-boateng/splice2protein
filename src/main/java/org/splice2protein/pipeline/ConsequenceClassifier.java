package org.splice2protein.pipeline;

import org.splice2protein.model.*;

import java.util.*;

public class ConsequenceClassifier {

    public static String cdsLocation(RmatsEvent event, TranscriptModel tx) {
        if (tx == null || tx.cds.isEmpty()) return "noncoding_transcript";

        Map<String,GenomicInterval> r = EventRanges.get(event);
        List<GenomicInterval> affected = switch (event.eventType()) {
            case "SE" -> List.of(r.get("target"));
            case "A5SS", "A3SS" -> List.of(r.get("long"));
            case "MXE" -> List.of(r.get("exon1"), r.get("exon2"));
            case "RI" -> List.of(r.get("retained"));
            default -> List.of();
        };

        boolean overlapsCds = affected.stream().anyMatch(
                a -> tx.cds.stream().anyMatch(c -> a.overlaps(c, true))
        );

        if (overlapsCds) return "CDS";

        int cdsStart = tx.cds.stream().mapToInt(GenomicInterval::start).min().orElseThrow();
        int cdsEnd = tx.cds.stream().mapToInt(GenomicInterval::end).max().orElseThrow();
        int eventStart = affected.stream().mapToInt(GenomicInterval::start).min().orElseThrow();
        int eventEnd = affected.stream().mapToInt(GenomicInterval::end).max().orElseThrow();

        if (tx.strand == '+') {
            if (eventEnd < cdsStart) return "5UTR";
            if (eventStart > cdsEnd) return "3UTR";
        } else if (tx.strand == '-') {
            if (eventStart > cdsEnd) return "5UTR";
            if (eventEnd < cdsStart) return "3UTR";
        }

        return "noncoding_or_complex";
    }

    public static Comparison compare(
            TranslationResult a,
            TranslationResult b,
            int ntLengthDifference
    ) {
        if (a.protein() == null || b.protein() == null) {
            return new Comparison(null, null, null, null, "unable_to_translate");
        }

        boolean changed = !a.protein().equals(b.protein());
        Integer firstDiff = firstDifference(a.protein(), b.protein());
        int delta = b.proteinLength() - a.proteinLength();
        boolean framePreserved = Math.abs(ntLengthDifference) % 3 == 0;

        String base;
        if (!changed) base = "protein_sequence_unchanged";
        else if (framePreserved) base = "in_frame_protein_change";
        else base = "frameshift_candidate";

        return new Comparison(changed, firstDiff, delta, framePreserved, base);
    }

    public static String classify(
            String cdsLocation,
            TranslationResult tr1,
            TranslationResult tr2,
            Comparison c,
            boolean nmd1,
            boolean nmd2
    ) {
        if (cdsLocation.equals("5UTR") || cdsLocation.equals("3UTR")) return "UTR_ONLY";
        if (cdsLocation.equals("noncoding_transcript")) return "NONCODING_TRANSCRIPT";

        if ("start_codon_lost".equals(tr1.status()) || "start_codon_lost".equals(tr2.status())) {
            return "START_CODON_DISRUPTION";
        }

        if (nmd1 || nmd2) return "PREDICTED_NMD";

        if ("no_stop_found".equals(tr1.status()) || "no_stop_found".equals(tr2.status())) {
            return "POSSIBLE_STOP_LOSS_OR_EXTENDED_ORF";
        }

        if ("protein_sequence_unchanged".equals(c.baseConsequence())) {
            return "NO_PREDICTED_PROTEIN_CHANGE";
        }

        if ("frameshift_candidate".equals(c.baseConsequence())) {
            return "FRAMESHIFT";
        }

        if ("in_frame_protein_change".equals(c.baseConsequence())) {
            if (c.proteinLengthDifference() != null && c.proteinLengthDifference() < 0) {
                return "IN_FRAME_DELETION";
            }
            if (c.proteinLengthDifference() != null && c.proteinLengthDifference() > 0) {
                return "IN_FRAME_INSERTION";
            }
            return "IN_FRAME_SEQUENCE_CHANGE";
        }

        return "ALTERED_PROTEIN_SEQUENCE";
    }

    public static String severity(String consequence) {
        return switch (consequence) {
            case "START_CODON_DISRUPTION",
                 "PREDICTED_NMD",
                 "FRAMESHIFT",
                 "POSSIBLE_STOP_LOSS_OR_EXTENDED_ORF" -> "HIGH";

            case "IN_FRAME_DELETION",
                 "IN_FRAME_INSERTION",
                 "IN_FRAME_SEQUENCE_CHANGE",
                 "ALTERED_PROTEIN_SEQUENCE" -> "MODERATE";

            case "UTR_ONLY",
                 "NO_PREDICTED_PROTEIN_CHANGE" -> "LOW";

            default -> "UNCLASSIFIED";
        };
    }

    private static Integer firstDifference(String a, String b) {
        int min = Math.min(a.length(), b.length());

        for (int i = 0; i < min; i++) {
            if (a.charAt(i) != b.charAt(i)) return i + 1;
        }

        if (a.length() != b.length()) return min + 1;
        return null;
    }

    public record Comparison(
            Boolean proteinSequenceChanged,
            Integer firstAaDifference,
            Integer proteinLengthDifference,
            Boolean framePreservedByLength,
            String baseConsequence
    ) {}
}
