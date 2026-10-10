package org.splice2protein.io;

import org.splice2protein.model.CdsSegment;
import org.splice2protein.model.GenomicInterval;
import org.splice2protein.model.TranscriptModel;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

public class GtfParser {

    public static Map<String, TranscriptModel> parse(Path gtf) throws IOException {
        Map<String, TranscriptModel> transcripts = new HashMap<>();

        try (BufferedReader br = open(gtf)) {
            String line;

            while ((line = br.readLine()) != null) {
                if (line.isBlank() || line.startsWith("#")) continue;

                String[] f = line.split("\t");
                if (f.length < 9) continue;

                String chr = f[0];
                String feature = f[2];
                int start = Integer.parseInt(f[3]);
                int end = Integer.parseInt(f[4]);
                char strand = f[6].isBlank() ? '.' : f[6].charAt(0);

                Map<String,String> attrs = parseAttributes(f[8]);
                String transcriptId = attrs.get("transcript_id");
                if (transcriptId == null || transcriptId.isBlank()) continue;

                TranscriptModel tx = transcripts.computeIfAbsent(transcriptId, TranscriptModel::new);
                tx.geneId = attrs.getOrDefault("gene_id", tx.geneId);
                tx.geneName = attrs.getOrDefault("gene_name", tx.geneName);
                tx.transcriptName = attrs.getOrDefault("transcript_name", tx.transcriptName);
                tx.transcriptType = attrs.getOrDefault(
                        "transcript_type",
                        attrs.getOrDefault("transcript_biotype", tx.transcriptType)
                );
                tx.chr = chr;
                tx.strand = strand;

                tx.maneSelect |= hasTag(f[8], "MANE_Select");
                tx.manePlusClinical |= hasTag(f[8], "MANE_Plus_Clinical");
                tx.apprisPrincipal |= hasTagPrefix(f[8], "appris_principal");
                tx.ensemblCanonical |= hasTag(f[8], "Ensembl_canonical");
                tx.gencodeBasic |= hasTag(f[8], "basic");

                tx.cdsStartNotFound |= hasTag(f[8], "cds_start_NF");
                tx.cdsEndNotFound |= hasTag(f[8], "cds_end_NF");
                tx.mrnaStartNotFound |= hasTag(f[8], "mRNA_start_NF");
                tx.mrnaEndNotFound |= hasTag(f[8], "mRNA_end_NF");

                if (tx.transcriptSupportLevel == null) {
                    tx.transcriptSupportLevel = parseTranscriptSupportLevel(
                            attrs.get("transcript_support_level")
                    );
                }

                if (tx.proteinId == null || tx.proteinId.isBlank()) {
                    String proteinId = attrs.get("protein_id");
                    if (proteinId != null && !proteinId.isBlank()) {
                        tx.proteinId = proteinId;
                    }
                }

                GenomicInterval gi = new GenomicInterval(chr, start, end, strand);

                switch (feature) {
                    case "exon" -> tx.exons.add(gi);
                    case "CDS" -> {
                        tx.cds.add(gi);
                        tx.cdsSegments.add(new CdsSegment(gi, parsePhase(f[7])));
                    }
                    case "start_codon" -> tx.startCodons.add(gi);
                    case "stop_codon" -> tx.stopCodons.add(gi);
                }
            }
        }

        transcripts.values().forEach(TranscriptModel::sortTranscriptDirection);
        return transcripts;
    }

    public static Map<String,List<String>> indexGeneToTranscripts(Map<String, TranscriptModel> txs) {
        Map<String,List<String>> out = new HashMap<>();

        for (TranscriptModel tx : txs.values()) {
            if (tx.geneId != null) {
                out.computeIfAbsent(stripVersion(tx.geneId), k -> new ArrayList<>()).add(tx.transcriptId);
            }
            if (tx.geneName != null) {
                out.computeIfAbsent("SYMBOL:" + tx.geneName, k -> new ArrayList<>()).add(tx.transcriptId);
            }
        }
        return out;
    }

    public static String stripVersion(String id) {
        return IdentifierNormalizer.geneKey(id);
    }

    private static Integer parsePhase(String phase) {
        if (phase == null || phase.isBlank() || ".".equals(phase)) return null;
        try {
            int value = Integer.parseInt(phase);
            return value >= 0 && value <= 2 ? value : null;
        } catch (NumberFormatException e) {
            return null;
        }
    }

    private static Integer parseTranscriptSupportLevel(String value) {
        if (value == null || value.isBlank() || "NA".equalsIgnoreCase(value)) return null;

        int end = 0;
        while (end < value.length() && Character.isDigit(value.charAt(end))) {
            end++;
        }

        if (end == 0) return null;

        try {
            int tsl = Integer.parseInt(value.substring(0, end));
            return tsl >= 1 && tsl <= 5 ? tsl : null;
        } catch (NumberFormatException e) {
            return null;
        }
    }

    private static boolean hasTag(String attributes, String tag) {
        return attributes.contains("tag \"" + tag + "\"");
    }

    private static boolean hasTagPrefix(String attributes, String prefix) {
        return attributes.contains("tag \"" + prefix);
    }

    private static Map<String,String> parseAttributes(String s) {
        Map<String,String> out = new HashMap<>();
        for (String token : s.split(";")) {
            token = token.trim();
            if (token.isBlank()) continue;
            int sp = token.indexOf(' ');
            if (sp < 0) continue;
            String key = token.substring(0, sp).trim();
            String value = token.substring(sp + 1).trim();
            if (value.startsWith("\"") && value.endsWith("\"") && value.length() >= 2) {
                value = value.substring(1, value.length() - 1);
            }
            out.putIfAbsent(key, value);
        }
        return out;
    }

    private static BufferedReader open(Path p) throws IOException {
        InputStream in = Files.newInputStream(p);
        if (p.toString().endsWith(".gz")) in = new GZIPInputStream(in);
        return new BufferedReader(new InputStreamReader(in));
    }
}
