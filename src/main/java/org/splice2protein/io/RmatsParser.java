package org.splice2protein.io;

import org.splice2protein.model.RmatsEvent;

import java.io.*;
import java.nio.file.*;
import java.util.*;

public class RmatsParser {

    public static List<RmatsEvent> read(
            Path file,
            String eventType,
            String comparison,
            double fdrCutoff,
            double dpsiCutoff
    ) throws IOException {

        List<RmatsEvent> out = new ArrayList<>();

        try (BufferedReader br = Files.newBufferedReader(file)) {
            String headerLine = br.readLine();
            if (headerLine == null) return out;

            String[] rawHeader = headerLine.split("\t", -1);

            // Clean the header as well, including any UTF-8 BOM on column 1.
            for (int i = 0; i < rawHeader.length; i++) {
                rawHeader[i] = cleanField(rawHeader[i]);
            }

            String[] header = makeUniqueHeader(rawHeader);

            String line;
            while ((line = br.readLine()) != null) {
                if (line.isBlank()) continue;

                String[] values = line.split("\t", -1);
                Map<String,String> m = new LinkedHashMap<>();

                for (int i = 0; i < header.length; i++) {
                    String value = i < values.length ? values[i] : "";
                    m.put(header[i], cleanField(value));
                }

                // rMATS tables may contain a duplicated ID column after joins.
                // makeUniqueHeader() renames later copies, so the first ID remains
                // the event identifier used throughout Splice2Protein.
                String id = m.get("ID");

                double fdr = parseDouble(m.get("FDR"));
                double dpsi = parseDouble(m.get("IncLevelDifference"));

                if (Double.isNaN(fdr) || Double.isNaN(dpsi)) continue;
                if (fdr > fdrCutoff || Math.abs(dpsi) < dpsiCutoff) continue;

                String strandStr = m.getOrDefault("strand", ".");
                char strand = strandStr.isBlank() ? '.' : strandStr.charAt(0);

                out.add(new RmatsEvent(
                        comparison,
                        eventType,
                        id,
                        m.get("GeneID"),
                        m.get("geneSymbol"),
                        m.get("chr"),
                        strand,
                        fdr,
                        dpsi,
                        m
                ));
            }
        }

        return out;
    }

    /**
     * Normalize a tabular field before identifier matching.
     *
     * rMATS output commonly contains quoted GeneID values such as
     * "ENSG00000123456.8". A raw Java split preserves those quote
     * characters, whereas R/fread usually removes them automatically.
     * If the quotes are retained, the rMATS GeneID cannot match the
     * gene_id parsed from the GTF and every event receives zero
     * candidate transcripts.
     */
    private static String cleanField(String s) {
        if (s == null) return null;

        String x = s.replace("\uFEFF", "").trim();

        boolean changed = true;
        while (changed && x.length() >= 2) {
            changed = false;

            if ((x.startsWith("\"") && x.endsWith("\""))
                    || (x.startsWith("'") && x.endsWith("'"))) {
                x = x.substring(1, x.length() - 1).trim();
                changed = true;
            }
        }

        return x;
    }

    private static String[] makeUniqueHeader(String[] raw) {
        Map<String,Integer> seen = new HashMap<>();
        String[] out = new String[raw.length];

        for (int i = 0; i < raw.length; i++) {
            String name = raw[i];
            int n = seen.getOrDefault(name, 0);
            seen.put(name, n + 1);
            out[i] = n == 0 ? name : name + "__dup" + n;
        }

        return out;
    }

    private static double parseDouble(String s) {
        try {
            return Double.parseDouble(s);
        } catch (Exception e) {
            return Double.NaN;
        }
    }
}
