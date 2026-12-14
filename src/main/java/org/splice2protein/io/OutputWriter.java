package org.splice2protein.io;

import org.splice2protein.model.ConsequenceResult;
import org.splice2protein.model.ExpressionMetrics;
import org.splice2protein.model.ResultAnnotations;
import org.splice2protein.model.TranscriptPriority;

import java.io.*;
import java.nio.file.*;
import java.util.*;

public class OutputWriter implements AutoCloseable {
    private final BufferedWriter tsv;
    private final BufferedWriter fasta;
    private final BufferedWriter priority;

    public OutputWriter(Path outDir) throws IOException {
        Files.createDirectories(outDir);
        tsv = Files.newBufferedWriter(outDir.resolve("splice_protein_consequences.tsv"));
        fasta = Files.newBufferedWriter(outDir.resolve("predicted_proteins.fasta"));
        priority = Files.newBufferedWriter(outDir.resolve("transcript_prioritization.tsv"));
        writeHeaders();
    }

    private void writeHeaders() throws IOException {
        tsv.write(String.join("\t",
                "comparison","event_type","event_id","gene_id","gene_symbol","transcript_id",
                "transcript_type","strand","fdr","dpsi","cds_location","form1_name","form2_name",
                "form1_nt_length","form2_nt_length","nt_length_difference",
                "form1_translation_status","form2_translation_status",
                "form1_protein_length","form2_protein_length",
                "form1_stop_aa","form2_stop_aa",
                "form1_predicted_nmd","form2_predicted_nmd",
                "protein_sequence_changed","first_aa_difference","protein_length_difference",
                "frame_preserved_by_length","predicted_consequence","severity",
                "transcript_priority_rank","selected_transcript","priority_mode",
                "expression_data_available","expression_supported","expression_tier",
                "group1_mean_tpm","group2_mean_tpm","max_group_mean_tpm",
                "group1_replicates_at_min_tpm","group2_replicates_at_min_tpm",
                "min_tpm","min_replicates",
                "protein_coding","mane_select","mane_plus_clinical","appris_principal",
                "ensembl_canonical","gencode_basic","priority_reason",
                "cds_nt_length_difference","cds_start_complete","cds_end_complete",
                "cds_completeness","translation_confidence","nmd_assessable",
                "transcript_support_level","protein_id","first_cds_phase",
                "cds_phase_chain_consistent",
                "reference_form","nmd_status","nmd_sensitive_form",
                "dpsi_form","dpsi_direction","form1_dpsi_group2_minus_group1",
                "flanks_match","nmd_form_dpsi_group2_minus_group1",
                "form1_nmd_escape_flags","form2_nmd_escape_flags",
                "alternative_form_annotated_transcripts",
                "domain_sources","form1_domains","form2_domains","domains_changed","domain_changes"
        ));
        tsv.newLine();

        priority.write(String.join("\t",
                "comparison","event_type","event_id","gene_id","gene_symbol",
                "transcript_id","transcript_type","transcript_priority_rank","selected_transcript",
                "priority_mode","expression_data_available","expression_supported","expression_tier",
                "group1_mean_tpm","group2_mean_tpm","max_group_mean_tpm",
                "group1_replicates_at_min_tpm","group2_replicates_at_min_tpm",
                "group1_replicates","group2_replicates","min_tpm","min_replicates",
                "protein_coding","mane_select","mane_plus_clinical","appris_principal",
                "ensembl_canonical","gencode_basic","priority_reason",
                "cds_start_complete","cds_end_complete","cds_completeness",
                "translation_confidence","nmd_assessable","transcript_support_level",
                "protein_id","first_cds_phase","cds_phase_chain_consistent",
                "flanks_match"
        ));
        priority.newLine();
    }

    public void write(ConsequenceResult r, TranscriptPriority p) throws IOException {
        write(r, p, ResultAnnotations.EMPTY);
    }

    public void write(ConsequenceResult r, TranscriptPriority p, ResultAnnotations a) throws IOException {
        ExpressionMetrics e = p.expression();

        List<String> x = List.of(
                s(r.comparison()), canonicalEventType(r.eventType()), s(r.eventId()), s(r.geneId()), s(r.geneSymbol()),
                s(r.transcriptId()), s(r.transcriptType()), Character.toString(r.strand()),
                Double.toString(r.fdr()), Double.toString(r.dpsi()), lower(r.cdsLocation()),
                lower(r.form1Name()), lower(r.form2Name()),
                Integer.toString(r.form1NtLength()), Integer.toString(r.form2NtLength()),
                Integer.toString(r.ntLengthDifference()), lower(r.form1TranslationStatus()),
                lower(r.form2TranslationStatus()), s(r.form1ProteinLength()), s(r.form2ProteinLength()),
                s(r.form1StopAa()), s(r.form2StopAa()),
                s(r.form1PredictedNmd()), s(r.form2PredictedNmd()),
                s(r.proteinSequenceChanged()), s(r.firstAaDifference()), s(r.proteinLengthDifference()),
                s(r.framePreservedByLength()), lower(r.predictedConsequence()), lower(r.severity()),
                Integer.toString(p.rank()), Boolean.toString(p.selected()), lower(p.priorityMode()),
                Boolean.toString(e.available()), Boolean.toString(e.supported()), lower(e.tier()),
                d(e.group1MeanTpm()), d(e.group2MeanTpm()), d(e.maxGroupMeanTpm()),
                Integer.toString(e.group1ReplicatesAtThreshold()),
                Integer.toString(e.group2ReplicatesAtThreshold()),
                d(e.minimumTpm()), Integer.toString(e.minimumReplicates()),
                Boolean.toString(p.proteinCoding()), Boolean.toString(p.maneSelect()),
                Boolean.toString(p.manePlusClinical()), Boolean.toString(p.apprisPrincipal()),
                Boolean.toString(p.ensemblCanonical()), Boolean.toString(p.gencodeBasic()),
                s(p.priorityReason()),
                s(r.cdsNtLengthDifference()), Boolean.toString(p.cdsStartComplete()),
                Boolean.toString(p.cdsEndComplete()), lower(p.cdsCompleteness()),
                lower(p.translationConfidence()), Boolean.toString(p.nmdAssessable()),
                s(p.transcriptSupportLevel()), s(p.proteinId()), s(p.firstCdsPhase()),
                Boolean.toString(p.cdsPhaseChainConsistent()),
                lower(r.referenceForm()), lower(r.nmdStatus()), lower(r.nmdSensitiveForm()),
                lower(r.dpsiForm()), lower(r.dpsiDirection()), s(r.form1DpsiGroup2MinusGroup1()),
                s(p.flanksMatch()), s(r.nmdFormDpsiGroup2MinusGroup1()),
                s(r.form1NmdEscapeFlags()), s(r.form2NmdEscapeFlags()),
                s(a.alternativeFormAnnotatedTranscripts()),
                s(a.domainSources()), s(a.form1Domains()), s(a.form2Domains()),
                s(a.domainsChanged()), s(a.domainChanges())
        );

        tsv.write(String.join("\t", x));
        tsv.newLine();

        writeProtein(r, r.form1Name(), r.form1Protein());
        writeProtein(r, r.form2Name(), r.form2Protein());
    }

    public void writePriority(TranscriptPriority p) throws IOException {
        ExpressionMetrics e = p.expression();

        List<String> x = List.of(
                s(p.comparison()), canonicalEventType(p.eventType()), s(p.eventId()), s(p.geneId()), s(p.geneSymbol()),
                s(p.transcriptId()), s(p.transcriptType()), Integer.toString(p.rank()),
                Boolean.toString(p.selected()), lower(p.priorityMode()),
                Boolean.toString(e.available()), Boolean.toString(e.supported()), lower(e.tier()),
                d(e.group1MeanTpm()), d(e.group2MeanTpm()), d(e.maxGroupMeanTpm()),
                Integer.toString(e.group1ReplicatesAtThreshold()),
                Integer.toString(e.group2ReplicatesAtThreshold()),
                Integer.toString(e.group1Replicates()), Integer.toString(e.group2Replicates()),
                d(e.minimumTpm()), Integer.toString(e.minimumReplicates()),
                Boolean.toString(p.proteinCoding()), Boolean.toString(p.maneSelect()),
                Boolean.toString(p.manePlusClinical()), Boolean.toString(p.apprisPrincipal()),
                Boolean.toString(p.ensemblCanonical()), Boolean.toString(p.gencodeBasic()),
                s(p.priorityReason()),
                Boolean.toString(p.cdsStartComplete()), Boolean.toString(p.cdsEndComplete()),
                lower(p.cdsCompleteness()), lower(p.translationConfidence()),
                Boolean.toString(p.nmdAssessable()), s(p.transcriptSupportLevel()),
                s(p.proteinId()), s(p.firstCdsPhase()), Boolean.toString(p.cdsPhaseChainConsistent()),
                s(p.flanksMatch())
        );

        priority.write(String.join("\t", x));
        priority.newLine();
    }

    /** The predicted_proteins.fasta header (without '>') of one form of a result. */
    public static String fastaId(ConsequenceResult r, String form) {
        return String.join("|",
                clean(r.comparison()), clean(canonicalEventType(r.eventType())), clean(r.eventId()),
                clean(r.geneSymbol()), clean(r.transcriptId()), clean(lower(form))
        );
    }

    private void writeProtein(ConsequenceResult r, String form, String protein) throws IOException {
        if (protein == null || protein.isBlank()) return;

        String id = fastaId(r, form);

        fasta.write(">" + id);
        fasta.newLine();
        // Protein sequences retain standard one-letter amino-acid casing.
        fasta.write(protein);
        fasta.newLine();
    }

    private static String s(Object x) {
        return x == null ? "" : x.toString().replace("\t", " ");
    }

    private static String lower(String x) {
        return x == null ? "" : x.toLowerCase(Locale.ROOT).replace("\t", " ");
    }

    private static String canonicalEventType(String x) {
        if (x == null) return "";
        String eventType = x.trim().toUpperCase(Locale.ROOT);
        return switch (eventType) {
            case "SE", "MXE", "RI", "A3SS", "A5SS" -> eventType;
            case "MX" -> "MXE";
            case "A3" -> "A3SS";
            case "A5" -> "A5SS";
            default -> eventType;
        };
    }

    private static String d(double x) {
        return String.format(Locale.ROOT, "%.6f", x);
    }

    private static String clean(String x) {
        if (x == null) return "";
        return x.replaceAll("[^A-Za-z0-9_.:-]", "_");
    }

    @Override
    public void close() throws IOException {
        tsv.close();
        fasta.close();
        priority.close();
    }
}
