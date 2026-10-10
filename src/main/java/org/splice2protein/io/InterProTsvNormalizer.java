package org.splice2protein.io;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;

public final class InterProTsvNormalizer {

    private InterProTsvNormalizer() {
    }

    public static long normalize(Path interproTsv, Path outputFile) throws IOException {
        long rows = 0;

        try (BufferedReader reader = Files.newBufferedReader(interproTsv);
             BufferedWriter writer = Files.newBufferedWriter(outputFile)) {

            writer.write(String.join("\t",
                    "comparison",
                    "event_type",
                    "event_id",
                    "gene_symbol",
                    "transcript_id",
                    "isoform_form",
                    "protein_id",
                    "analysis",
                    "signature_accession",
                    "signature_description",
                    "start_aa",
                    "end_aa",
                    "interpro_accession",
                    "interpro_description",
                    "go_terms",
                    "pathways"
            ));
            writer.newLine();

            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isBlank()) continue;

                String[] fields = line.split("\t", -1);
                if (fields.length < 12) continue;

                ProteinId id = ProteinId.parse(fields[0]);

                writer.write(String.join("\t",
                        clean(id.comparison),
                        clean(id.eventType),
                        clean(id.eventId),
                        clean(id.geneSymbol),
                        clean(id.transcriptId),
                        clean(id.isoformForm),
                        clean(get(fields, 0)),
                        clean(get(fields, 3)),
                        clean(get(fields, 4)),
                        clean(get(fields, 5)),
                        clean(get(fields, 6)),
                        clean(get(fields, 7)),
                        clean(get(fields, 11)),
                        clean(get(fields, 12)),
                        clean(get(fields, 13)),
                        clean(get(fields, 14))
                ));
                writer.newLine();
                rows++;
            }
        }

        return rows;
    }

    private static String get(String[] fields, int index) {
        return index < fields.length ? fields[index] : "";
    }

    private static String clean(String value) {
        return value == null ? "" : value.replace('\t', ' ');
    }

    private static final class ProteinId {
        private String comparison = "";
        private String eventType = "";
        private String eventId = "";
        private String geneSymbol = "";
        private String transcriptId = "";
        private String isoformForm = "";

        private static ProteinId parse(String proteinId) {
            String[] parts = proteinId.split("\\|", -1);
            ProteinId out = new ProteinId();

            if (parts.length > 0) out.comparison = parts[0];
            if (parts.length > 1) out.eventType = parts[1];
            if (parts.length > 2) out.eventId = parts[2];
            if (parts.length > 3) out.geneSymbol = parts[3];
            if (parts.length > 4) out.transcriptId = parts[4];
            if (parts.length > 5) out.isoformForm = parts[5];

            return out;
        }
    }
}
