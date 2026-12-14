package org.splice2protein.model;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;

public class TranscriptModel {
    public final String transcriptId;
    public String transcriptName;
    public String geneId;
    public String geneName;
    public String transcriptType;
    public String chr;
    public char strand = '.';

    public boolean maneSelect = false;
    public boolean manePlusClinical = false;
    public boolean apprisPrincipal = false;
    public boolean ensemblCanonical = false;
    public boolean gencodeBasic = false;

    public boolean cdsStartNotFound = false;
    public boolean cdsEndNotFound = false;
    public boolean mrnaStartNotFound = false;
    public boolean mrnaEndNotFound = false;

    public Integer transcriptSupportLevel;
    public String proteinId;

    public final List<GenomicInterval> exons = new ArrayList<>();
    public final List<GenomicInterval> cds = new ArrayList<>();
    public final List<CdsSegment> cdsSegments = new ArrayList<>();
    public final List<GenomicInterval> startCodons = new ArrayList<>();
    public final List<GenomicInterval> stopCodons = new ArrayList<>();

    public TranscriptModel(String transcriptId) {
        this.transcriptId = transcriptId;
    }

    public boolean isProteinCoding() {
        return "protein_coding".equalsIgnoreCase(transcriptType) || !cds.isEmpty();
    }

    public boolean cdsStartComplete() {
        return isProteinCoding() && !cdsStartNotFound;
    }

    public boolean cdsEndComplete() {
        return isProteinCoding() && !cdsEndNotFound;
    }

    public boolean completeCds() {
        return isProteinCoding() && cdsStartComplete() && cdsEndComplete();
    }

    public boolean nmdAssessable() {
        return completeCds();
    }

    public String cdsCompleteness() {
        if (!isProteinCoding()) return "noncoding";
        if (cdsStartNotFound && cdsEndNotFound) return "partial_cds_both";
        if (cdsStartNotFound) return "partial_cds_5p";
        if (cdsEndNotFound) return "partial_cds_3p";
        return "complete_cds";
    }

    public String translationConfidence() {
        if (!isProteinCoding()) return "noncoding";
        if (cdsStartNotFound && cdsEndNotFound) return "partial_cds_both";
        if (cdsStartNotFound) return "partial_cds_5p";
        if (cdsEndNotFound) return "partial_cds_3p";
        if (!startCodons.isEmpty() && !stopCodons.isEmpty()) return "complete_cds";
        return "cds_boundary_inferred";
    }

    /**
     * First ranking key for every priority mode: 2 = has an annotated CDS and is not an
     * NMD / non-stop-decay model, 1 = has a CDS but is annotated as an NMD or non-stop-decay
     * model, 0 = no CDS. Protein consequences can only be predicted from a CDS, so a
     * coding model is preferred over a better-expressed non-coding one.
     */
    public int codingClassRank() {
        if (cds.isEmpty()) return 0;
        String t = transcriptType == null ? "" : transcriptType.toLowerCase(java.util.Locale.ROOT);
        if (t.equals("nonsense_mediated_decay") || t.equals("non_stop_decay")) return 1;
        return 2;
    }

    public int codingCompletenessRank() {
        if (!isProteinCoding()) return 0;
        if (completeCds()) return 3;
        if (cdsStartNotFound ^ cdsEndNotFound) return 2;
        return 1;
    }

    public int transcriptSupportRank() {
        return transcriptSupportLevel == null ? Integer.MAX_VALUE : transcriptSupportLevel;
    }

    public Integer firstCdsPhase() {
        if (cdsSegments.isEmpty()) return null;
        return cdsSegments.get(0).phase();
    }

    public boolean cdsPhaseChainConsistent() {
        if (cdsSegments.size() < 2) return true;

        for (int i = 0; i < cdsSegments.size() - 1; i++) {
            CdsSegment current = cdsSegments.get(i);
            CdsSegment next = cdsSegments.get(i + 1);

            if (current.phase() == null || next.phase() == null) continue;

            int codingBasesInCurrent = current.width() - current.phase();
            int expectedNextPhase = (3 - Math.floorMod(codingBasesInCurrent, 3)) % 3;

            if (expectedNextPhase != next.phase()) return false;
        }

        return true;
    }

    public void sortTranscriptDirection() {
        Comparator<GenomicInterval> cmp = Comparator.comparingInt(GenomicInterval::start);
        exons.sort(cmp);
        cds.sort(cmp);
        startCodons.sort(cmp);
        stopCodons.sort(cmp);
        cdsSegments.sort(Comparator.comparingInt(x -> x.interval().start()));

        if (strand == '-') {
            exons.sort(cmp.reversed());
            cds.sort(cmp.reversed());
            startCodons.sort(cmp.reversed());
            stopCodons.sort(cmp.reversed());
            cdsSegments.sort(
                    Comparator.comparingInt((CdsSegment x) -> x.interval().start()).reversed()
            );
        }
    }

    public Integer translationStartGenomic() {
        if (!isProteinCoding() || cdsStartNotFound) return null;

        if (!startCodons.isEmpty()) {
            if (strand == '+') {
                return startCodons.stream().mapToInt(GenomicInterval::start).min().orElseThrow();
            }
            return startCodons.stream().mapToInt(GenomicInterval::end).max().orElseThrow();
        }

        if (cds.isEmpty()) return null;

        if (strand == '+') {
            return cds.stream().mapToInt(GenomicInterval::start).min().orElseThrow();
        }
        return cds.stream().mapToInt(GenomicInterval::end).max().orElseThrow();
    }
}
