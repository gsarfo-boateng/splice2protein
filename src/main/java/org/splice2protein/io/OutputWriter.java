package org.splice2protein.io;

import org.splice2protein.model.ConsequenceResult;
import org.splice2protein.model.ExpressionMetrics;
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
                "transcript_type","strand","FDR","dPSI","cds_location","form1_name","form2_name",
                "form1_nt_length","form2_nt_length","nt_length_difference",
                "form1_translation_status","form2_translation_status",
                "form1_protein_length","form2_protein_length",
                "form1_stop_aa","form2_stop_aa",
                "form1_predicted_NMD","form2_predicted_NMD",
                "protein_sequence_changed","first_aa_difference","protein_length_difference",
                "frame_preserved_by_length","predicted_consequence","severity",
                "transcript_priority_rank","selected_transcript","priority_mode",
                "expression_data_available","expression_supported","expression_tier",
                "group1_mean_TPM","group2_mean_TPM","max_group_mean_TPM",
                "group1_replicates_at_min_TPM","group2_replicates_at_min_TPM",
                "min_TPM","min_replicates",
                "protein_coding","MANE_Select","MANE_Plus_Clinical","APPRIS_principal",
                "Ensembl_canonical","GENCODE_basic","priority_reason"
        ));
        tsv.newLine();

        priority.write(String.join("\t",
                "comparison","event_type","event_id","gene_id","gene_symbol",
                "transcript_id","transcript_type","transcript_priority_rank","selected_transcript",
                "priority_mode","expression_data_available","expression_supported","expression_tier",
                "group1_mean_TPM","group2_mean_TPM","max_group_mean_TPM",
                "group1_replicates_at_min_TPM","group2_replicates_at_min_TPM",
                "group1_replicates","group2_replicates","min_TPM","min_replicates",
                "protein_coding","MANE_Select","MANE_Plus_Clinical","APPRIS_principal",
                "Ensembl_canonical","GENCODE_basic","priority_reason"
        ));
        priority.newLine();
    }

    public void write(ConsequenceResult r, TranscriptPriority p) throws IOException {
        ExpressionMetrics e = p.expression();

        List<String> x = List.of(
                s(r.comparison()), s(r.eventType()), s(r.eventId()), s(r.geneId()), s(r.geneSymbol()),
                s(r.transcriptId()), s(r.transcriptType()), Character.toString(r.strand()),
                Double.toString(r.fdr()), Double.toString(r.dpsi()), s(r.cdsLocation()),
                s(r.form1Name()), s(r.form2Name()),
                Integer.toString(r.form1NtLength()), Integer.toString(r.form2NtLength()),
                Integer.toString(r.ntLengthDifference()), s(r.form1TranslationStatus()),
                s(r.form2TranslationStatus()), s(r.form1ProteinLength()), s(r.form2ProteinLength()),
                s(r.form1StopAa()), s(r.form2StopAa()),
                Boolean.toString(r.form1PredictedNmd()), Boolean.toString(r.form2PredictedNmd()),
                s(r.proteinSequenceChanged()), s(r.firstAaDifference()), s(r.proteinLengthDifference()),
                s(r.framePreservedByLength()), s(r.predictedConsequence()), s(r.severity()),
                Integer.toString(p.rank()), Boolean.toString(p.selected()), s(p.priorityMode()),
                Boolean.toString(e.available()), Boolean.toString(e.supported()), s(e.tier()),
                d(e.group1MeanTpm()), d(e.group2MeanTpm()), d(e.maxGroupMeanTpm()),
                Integer.toString(e.group1ReplicatesAtThreshold()),
                Integer.toString(e.group2ReplicatesAtThreshold()),
                d(e.minimumTpm()), Integer.toString(e.minimumReplicates()),
                Boolean.toString(p.proteinCoding()), Boolean.toString(p.maneSelect()),
                Boolean.toString(p.manePlusClinical()), Boolean.toString(p.apprisPrincipal()),
                Boolean.toString(p.ensemblCanonical()), Boolean.toString(p.gencodeBasic()),
                s(p.priorityReason())
        );

        tsv.write(String.join("\t", x));
        tsv.newLine();

        writeProtein(r, r.form1Name(), r.form1Protein());
        writeProtein(r, r.form2Name(), r.form2Protein());
    }

    public void writePriority(TranscriptPriority p) throws IOException {
        ExpressionMetrics e = p.expression();

        List<String> x = List.of(
                s(p.comparison()), s(p.eventType()), s(p.eventId()), s(p.geneId()), s(p.geneSymbol()),
                s(p.transcriptId()), s(p.transcriptType()), Integer.toString(p.rank()),
                Boolean.toString(p.selected()), s(p.priorityMode()),
                Boolean.toString(e.available()), Boolean.toString(e.supported()), s(e.tier()),
                d(e.group1MeanTpm()), d(e.group2MeanTpm()), d(e.maxGroupMeanTpm()),
                Integer.toString(e.group1ReplicatesAtThreshold()),
                Integer.toString(e.group2ReplicatesAtThreshold()),
                Integer.toString(e.group1Replicates()), Integer.toString(e.group2Replicates()),
                d(e.minimumTpm()), Integer.toString(e.minimumReplicates()),
                Boolean.toString(p.proteinCoding()), Boolean.toString(p.maneSelect()),
                Boolean.toString(p.manePlusClinical()), Boolean.toString(p.apprisPrincipal()),
                Boolean.toString(p.ensemblCanonical()), Boolean.toString(p.gencodeBasic()),
                s(p.priorityReason())
        );

        priority.write(String.join("\t", x));
        priority.newLine();
    }

    private void writeProtein(ConsequenceResult r, String form, String protein) throws IOException {
        if (protein == null || protein.isBlank()) return;

        String id = String.join("|",
                clean(r.comparison()), clean(r.eventType()), clean(r.eventId()),
                clean(r.geneSymbol()), clean(r.transcriptId()), clean(form)
        );

        fasta.write(">" + id);
        fasta.newLine();
        fasta.write(protein);
        fasta.newLine();
    }

    private static String s(Object x) {
        return x == null ? "" : x.toString().replace("\t", " ");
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
