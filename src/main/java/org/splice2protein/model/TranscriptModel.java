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

    public final List<GenomicInterval> exons = new ArrayList<>();
    public final List<GenomicInterval> cds = new ArrayList<>();
    public final List<GenomicInterval> startCodons = new ArrayList<>();
    public final List<GenomicInterval> stopCodons = new ArrayList<>();

    public TranscriptModel(String transcriptId) {
        this.transcriptId = transcriptId;
    }

    public boolean isProteinCoding() {
        return "protein_coding".equalsIgnoreCase(transcriptType) || !cds.isEmpty();
    }

    public void sortTranscriptDirection() {
        Comparator<GenomicInterval> cmp = Comparator.comparingInt(GenomicInterval::start);
        exons.sort(cmp);
        cds.sort(cmp);
        startCodons.sort(cmp);
        stopCodons.sort(cmp);

        if (strand == '-') {
            exons.sort(cmp.reversed());
            cds.sort(cmp.reversed());
            startCodons.sort(cmp.reversed());
            stopCodons.sort(cmp.reversed());
        }
    }

    public Integer translationStartGenomic() {
        if (!startCodons.isEmpty()) {
            if (strand == '+') {
                return startCodons.stream().mapToInt(GenomicInterval::start).min().orElseThrow();
            } else {
                return startCodons.stream().mapToInt(GenomicInterval::end).max().orElseThrow();
            }
        }

        if (cds.isEmpty()) return null;

        if (strand == '+') {
            return cds.stream().mapToInt(GenomicInterval::start).min().orElseThrow();
        } else {
            return cds.stream().mapToInt(GenomicInterval::end).max().orElseThrow();
        }
    }
}
