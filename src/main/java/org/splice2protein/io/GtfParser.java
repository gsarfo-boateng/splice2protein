package org.splice2protein.io;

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

                // GENCODE permits repeated tag attributes. parseAttributes() is intended
                // for one-value attributes, so transcript-priority tags are read directly
                // from the raw attribute string.
                tx.maneSelect |= hasTag(f[8], "MANE_Select");
                tx.manePlusClinical |= hasTag(f[8], "MANE_Plus_Clinical");
                tx.apprisPrincipal |= hasTagPrefix(f[8], "appris_principal");
                tx.ensemblCanonical |= hasTag(f[8], "Ensembl_canonical");
                tx.gencodeBasic |= hasTag(f[8], "basic");

                GenomicInterval gi = new GenomicInterval(chr, start, end, strand);

                switch (feature) {
                    case "exon" -> tx.exons.add(gi);
                    case "CDS" -> tx.cds.add(gi);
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
            // Keep the first occurrence of repeated attributes such as tag.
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
