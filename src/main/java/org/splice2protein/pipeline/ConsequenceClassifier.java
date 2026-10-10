package org.splice2protein.pipeline;

import org.splice2protein.model.*;

import java.util.*;

public class ConsequenceClassifier {

    public static String cdsLocation(SpliceEvent event, TranscriptModel tx) {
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

        if (overlapsCds) return "cds";

        int cdsStart = tx.cds.stream().mapToInt(GenomicInterval::start).min().orElseThrow();
        int cdsEnd = tx.cds.stream().mapToInt(GenomicInterval::end).max().orElseThrow();
        int eventStart = affected.stream().mapToInt(GenomicInterval::start).min().orElseThrow();
        int eventEnd = affected.stream().mapToInt(GenomicInterval::end).max().orElseThrow();

        if (tx.strand == '+') {
            if (eventEnd < cdsStart) return "5utr";
            if (eventStart > cdsEnd) return "3utr";
        } else if (tx.strand == '-') {
            if (eventStart > cdsEnd) return "5utr";
            if (eventEnd < cdsStart) return "3utr";
        }

        return "noncoding_or_complex";
    }

    public static Integer codingNtDifference(IsoformPair pair, TranscriptModel tx) {
        if (tx == null || tx.cds.isEmpty()) return null;

        int form1Coding = codingNtLength(pair.form1(), tx);
        int form2Coding = codingNtLength(pair.form2(), tx);
        return form2Coding - form1Coding;
    }

    private static int codingNtLength(List<GenomicInterval> exons, TranscriptModel tx) {
        int cdsStart = tx.cds.stream().mapToInt(GenomicInterval::start).min().orElseThrow();
        int cdsEnd = tx.cds.stream().mapToInt(GenomicInterval::end).max().orElseThrow();

        int total = 0;
        for (GenomicInterval exon : exons) {
            int start = Math.max(exon.start(), cdsStart);
            int end = Math.min(exon.end(), cdsEnd);
            if (start <= end) total += end - start + 1;
        }
        return total;
    }

    public static Comparison compare(
            TranslationResult a,
            TranslationResult b,
            Integer cdsNtLengthDifference
    ) {
        Boolean framePreserved = cdsNtLengthDifference == null
                ? null
                : Math.floorMod(Math.abs(cdsNtLengthDifference), 3) == 0;

        if (a.protein() == null || b.protein() == null) {
            String localBase;
            if (framePreserved == null) {
                localBase = "unable_to_translate";
            } else if (framePreserved) {
                localBase = "in_frame_protein_change";
            } else {
                localBase = "frameshift_candidate";
            }

            return new Comparison(
                    null,
                    null,
                    null,
                    framePreserved,
                    cdsNtLengthDifference,
                    localBase
            );
        }

        boolean changed = !a.protein().equals(b.protein());
        Integer firstDiff = firstDifference(a.protein(), b.protein());
        int delta = b.proteinLength() - a.proteinLength();

        String base;
        if (!changed) base = "protein_sequence_unchanged";
        else if (Boolean.TRUE.equals(framePreserved)) base = "in_frame_protein_change";
        else if (Boolean.FALSE.equals(framePreserved)) base = "frameshift_candidate";
        else base = "altered_protein_sequence";

        return new Comparison(
                changed,
                firstDiff,
                delta,
                framePreserved,
                cdsNtLengthDifference,
                base
        );
    }

    public static String classify(
            String cdsLocation,
            TranslationResult tr1,
            TranslationResult tr2,
            Comparison c,
            Boolean nmd1,
            Boolean nmd2,
            boolean cdsStartComplete,
            boolean cdsEndComplete
    ) {
        if (cdsLocation.equals("5utr") || cdsLocation.equals("3utr")) return "utr_only";
        if (cdsLocation.equals("noncoding_transcript")) return "noncoding_transcript";

        if (cdsStartComplete
                && ("start_codon_lost".equals(tr1.status())
                || "start_codon_lost".equals(tr2.status()))) {
            return "start_codon_disruption";
        }

        if (Boolean.TRUE.equals(nmd1) || Boolean.TRUE.equals(nmd2)) {
            return "predicted_nmd";
        }

        boolean partialCds = !cdsStartComplete || !cdsEndComplete;
        if (partialCds) {
            return classifyLocalCdsChange(c);
        }

        if ("no_stop_found".equals(tr1.status()) || "no_stop_found".equals(tr2.status())) {
            return "possible_stop_loss_or_extended_orf";
        }

        if ("protein_sequence_unchanged".equals(c.baseConsequence())) {
            return "no_predicted_protein_change";
        }

        if ("frameshift_candidate".equals(c.baseConsequence())) {
            return "frameshift";
        }

        if ("in_frame_protein_change".equals(c.baseConsequence())) {
            return inFrameConsequence(c);
        }

        if ("altered_protein_sequence".equals(c.baseConsequence())) {
            return "altered_protein_sequence";
        }

        return "altered_protein_sequence";
    }

    private static String classifyLocalCdsChange(Comparison c) {
        if ("frameshift_candidate".equals(c.baseConsequence())) {
            return "frameshift";
        }

        if ("in_frame_protein_change".equals(c.baseConsequence())) {
            return inFrameConsequence(c);
        }

        if ("protein_sequence_unchanged".equals(c.baseConsequence())) {
            return "no_predicted_protein_change";
        }

        return "altered_protein_sequence";
    }

    private static String inFrameConsequence(Comparison c) {
        Integer codingDelta = c.cdsNtLengthDifference();
        if (codingDelta != null) {
            if (codingDelta < 0) return "in_frame_deletion";
            if (codingDelta > 0) return "in_frame_insertion";
        }

        if (c.proteinLengthDifference() != null) {
            if (c.proteinLengthDifference() < 0) return "in_frame_deletion";
            if (c.proteinLengthDifference() > 0) return "in_frame_insertion";
        }

        return "in_frame_sequence_change";
    }

    public static String severity(String consequence) {
        return switch (consequence) {
            case "start_codon_disruption",
                 "predicted_nmd",
                 "frameshift",
                 "possible_stop_loss_or_extended_orf" -> "high";

            case "in_frame_deletion",
                 "in_frame_insertion",
                 "in_frame_sequence_change",
                 "altered_protein_sequence" -> "moderate";

            case "utr_only",
                 "no_predicted_protein_change" -> "low";

            default -> "unclassified";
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
            Integer cdsNtLengthDifference,
            String baseConsequence
    ) {}
}
