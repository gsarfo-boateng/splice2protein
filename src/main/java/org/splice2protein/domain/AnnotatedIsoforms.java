package org.splice2protein.domain;

import org.splice2protein.io.FastaReference;
import org.splice2protein.model.TranscriptModel;
import org.splice2protein.model.TranslationResult;
import org.splice2protein.pipeline.Translator;

import java.util.*;

/**
 * Finds annotated transcripts whose own protein equals a reconstructed protein form. Each
 * annotated transcript (complete CDS only) is translated once from its own start codon and cached.
 */
public final class AnnotatedIsoforms {

    private final FastaReference fasta;
    private final Map<String, String> proteinByTranscript = new HashMap<>();

    public AnnotatedIsoforms(FastaReference fasta) {
        this.fasta = fasta;
    }

    /** Transcript IDs, in the order given, whose complete-CDS protein equals {@code protein}. */
    public List<String> matching(String protein, Collection<TranscriptModel> geneTranscripts) {
        if (protein == null || protein.isEmpty()) return List.of();
        List<String> out = new ArrayList<>();
        for (TranscriptModel tx : geneTranscripts) {
            if (protein.equals(proteinOf(tx))) out.add(tx.transcriptId);
        }
        return out;
    }

    private String proteinOf(TranscriptModel tx) {
        return proteinByTranscript.computeIfAbsent(tx.transcriptId, id -> {
            if (tx.cds.isEmpty() || !tx.cdsStartComplete() || !tx.cdsEndComplete()) return "";
            TranslationResult t = Translator.translateIsoform(
                    tx.exons, tx.translationStartGenomic(), tx.strand, fasta, "translation_start_unresolved");
            return "stop_found".equals(t.status()) && t.protein() != null ? t.protein() : "";
        });
    }
}
