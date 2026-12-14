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

        // GTF CDS records exclude the stop codon; an event that moves a splice site through
        // the stop codon changes the protein, so the stop codon counts as coding here.
        List<GenomicInterval> coding = new ArrayList<>(tx.cds);
        coding.addAll(tx.stopCodons);

        boolean overlapsCds = affected.stream().anyMatch(
                a -> coding.stream().anyMatch(c -> a.overlaps(c, true))
        );

        if (overlapsCds) return "cds";

        int cdsStart = coding.stream().mapToInt(GenomicInterval::start).min().orElseThrow();
        int cdsEnd = coding.stream().mapToInt(GenomicInterval::end).max().orElseThrow();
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

    /**
     * NMD status of the two forms under the 50-nt rule.
     *
     * @return form1_only, form2_only, both, neither, or not_assessable
     */
    public static String nmdStatus(Boolean nmd1, Boolean nmd2) {
        if (nmd1 == null || nmd2 == null) return "not_assessable";
        if (nmd1 && nmd2) return "both";
        if (nmd1) return "form1_only";
        if (nmd2) return "form2_only";
        return "neither";
    }

    /** Name of the single NMD-sensitive form, or null when zero or both forms are sensitive. */
    public static String nmdSensitiveForm(String nmdStatus, String form1Name, String form2Name) {
        return switch (nmdStatus) {
            case "form1_only" -> form1Name;
            case "form2_only" -> form2Name;
            default -> null;
        };
    }

    /**
     * Classify the predicted consequence of one event on one transcript.
     *
     * NMD is called only when the event changes NMD sensitivity (exactly one form is
     * sensitive). When the annotated transcript is itself NMD-sensitive, both forms are,
     * and the event is classified by its effect on the protein instead; nmd_status
     * reports "both". NMD is evaluated before the UTR short-circuit because UTR events
     * (for example, 3'UTR introns) can create or remove the junction that triggers it.
     *
     * @param referenceForm name of the form that equals the annotated transcript
     */
    public static String classify(
            String cdsLocation,
            TranslationResult tr1,
            TranslationResult tr2,
            Comparison c,
            Boolean nmd1,
            Boolean nmd2,
            boolean cdsStartComplete,
            boolean cdsEndComplete,
            String eventType,
            String form1Name,
            String referenceForm
    ) {
        if (cdsLocation.equals("noncoding_transcript")) return "noncoding_transcript";

        if (cdsStartComplete
                && ("start_codon_lost".equals(tr1.status())
                || "start_codon_lost".equals(tr2.status()))) {
            return "start_codon_disruption";
        }

        String nmd = nmdStatus(nmd1, nmd2);
        if (nmd.equals("form1_only") || nmd.equals("form2_only")) {
            return "predicted_nmd";
        }

        // A UTR event leaves the protein alone; if the translations differ anyway, the location
        // call missed something (for example a stop codon split across the junction), so the
        // protein comparison decides.
        boolean utr = cdsLocation.equals("5utr") || cdsLocation.equals("3utr");
        if (utr && !Boolean.TRUE.equals(c.proteinSequenceChanged())) return "utr_only";

        boolean partialCds = !cdsStartComplete || !cdsEndComplete;
        if (partialCds) {
            return classifyLocalCdsChange(c, eventType);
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
            // Both forms stop at the same codon: the change is internal, whatever the lengths say.
            Boolean sameStop = sameStopCodon(tr1, tr2);
            if (Boolean.TRUE.equals(sameStop)) return inFrameConsequence(c, eventType);

            Integer deviation = alternativeFormLengthDeviation(c, form1Name, referenceForm);
            if (deviation != null && deviation < 0) return "in_frame_premature_stop";
            if (deviation != null && deviation > 0) return "possible_stop_loss_or_extended_orf";

            // Different stop codons although the lengths match an in-frame change: the event
            // contains the reference stop codon, so compare the alternative protein's length.
            if (Boolean.FALSE.equals(sameStop) && referenceForm != null && c.proteinLengthDifference() != null) {
                int altMinusRef = referenceForm.equals(form1Name)
                        ? c.proteinLengthDifference() : -c.proteinLengthDifference();
                if (altMinusRef < 0) return "in_frame_premature_stop";
                if (altMinusRef > 0) return "possible_stop_loss_or_extended_orf";
            }
            return inFrameConsequence(c, eventType);
        }

        return "altered_protein_sequence";
    }

    /**
     * Whether both forms stop at the same genomic codon. The two forms share their 3' end, so
     * they do exactly when the stop codon lies the same distance from the end of each cDNA.
     * Null when either form has no stop codon.
     */
    static Boolean sameStopCodon(TranslationResult tr1, TranslationResult tr2) {
        Integer d1 = stopToCdnaEnd(tr1);
        Integer d2 = stopToCdnaEnd(tr2);
        if (d1 == null || d2 == null) return null;
        return d1.equals(d2);
    }

    private static Integer stopToCdnaEnd(TranslationResult tr) {
        if (tr == null || tr.cdna() == null || tr.startCdna() == null || tr.stopAa() == null) return null;
        if (!"stop_found".equals(tr.status())) return null;
        // startCdna is 1-based; the stop codon ends at 0-based (startCdna - 1) + 3 * stopAa, exclusive
        return tr.cdna().length() - (tr.startCdna() - 1 + tr.stopAa() * 3);
    }

    /**
     * For a frame-preserving event, how many residues longer (+) or shorter (-) the
     * reconstructed (non-reference) protein is than a simple in-frame insertion or
     * deletion of cdsNtLengthDifference / 3 residues would give. Negative means a stop
     * codon was introduced; positive means the annotated stop was lost or bypassed.
     */
    public static Integer alternativeFormLengthDeviation(Comparison c, String form1Name, String referenceForm) {
        if (c.proteinLengthDifference() == null || c.cdsNtLengthDifference() == null) return null;
        if (Math.floorMod(c.cdsNtLengthDifference(), 3) != 0) return null;

        int expected = c.cdsNtLengthDifference() / 3;           // form2 - form1, in residues
        int actual = c.proteinLengthDifference();               // form2 - form1, in residues
        boolean referenceIsForm2 = referenceForm != null && !referenceForm.equals(form1Name);
        return referenceIsForm2 ? expected - actual : actual - expected;
    }

    private static String classifyLocalCdsChange(Comparison c, String eventType) {
        if ("frameshift_candidate".equals(c.baseConsequence())) {
            return "frameshift";
        }

        if ("in_frame_protein_change".equals(c.baseConsequence())) {
            return inFrameConsequence(c, eventType);
        }

        if ("protein_sequence_unchanged".equals(c.baseConsequence())) {
            return "no_predicted_protein_change";
        }

        return "altered_protein_sequence";
    }

    private static String inFrameConsequence(Comparison c, String eventType) {
        // Mutually exclusive exons swap one segment for another, whatever their lengths.
        if ("MXE".equalsIgnoreCase(eventType)) return "in_frame_substitution";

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
                 "in_frame_premature_stop",
                 "possible_stop_loss_or_extended_orf" -> "high";

            case "in_frame_deletion",
                 "in_frame_insertion",
                 "in_frame_substitution",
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
