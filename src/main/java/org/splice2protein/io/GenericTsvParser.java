package org.splice2protein.io;

import org.splice2protein.model.GenericSpliceEvent;
import org.splice2protein.model.SpliceEvent;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/**
 * Parser for the caller-independent Splice2Protein generic event TSV format.
 *
 * Generic coordinates are 1-based and inclusive. The parser translates them
 * into the internal coordinate keys currently consumed by EventRanges.
 */
public final class GenericTsvParser {

    private static final Set<String> EVENT_TYPES = Set.of(
            "SE", "A5SS", "A3SS", "MXE", "RI"
    );

    private GenericTsvParser() {}

    public static List<SpliceEvent> read(
            Path file,
            double fdrCutoff,
            double dpsiCutoff
    ) throws IOException {

        List<SpliceEvent> out = new ArrayList<>();

        try (BufferedReader br = Files.newBufferedReader(file)) {
            String headerLine = nextDataLine(br);
            if (headerLine == null) return out;

            String[] rawHeader = headerLine.split("\t", -1);
            String[] header = new String[rawHeader.length];
            for (int i = 0; i < rawHeader.length; i++) {
                header[i] = normalizeHeader(cleanField(rawHeader[i]));
            }

            validateCommonHeaders(header, file);

            String line;
            long lineNumber = 1;

            while ((line = br.readLine()) != null) {
                lineNumber++;
                if (line.isBlank() || line.stripLeading().startsWith("#")) continue;

                String[] values = line.split("\t", -1);
                Map<String,String> row = new LinkedHashMap<>();

                for (int i = 0; i < header.length; i++) {
                    String value = i < values.length ? values[i] : "";
                    row.put(header[i], cleanField(value));
                }

                String comparison = required(row, file, lineNumber, "comparison");
                String eventType = required(row, file, lineNumber, "event_type").toUpperCase(Locale.ROOT);
                String eventId = required(row, file, lineNumber, "event_id");
                String chr = required(row, file, lineNumber, "chr", "chrom", "chromosome");
                String strandText = required(row, file, lineNumber, "strand");

                if (!EVENT_TYPES.contains(eventType)) {
                    throw rowError(file, lineNumber,
                            "Unsupported event_type '" + eventType
                                    + "'. Supported values: SE, A5SS, A3SS, MXE, RI");
                }

                char strand = strandText.charAt(0);
                if (strand != '+' && strand != '-') {
                    throw rowError(file, lineNumber,
                            "strand must be '+' or '-' but found '" + strandText + "'");
                }

                String geneId = optional(row, "gene_id", "geneid");
                String geneSymbol = optional(row, "gene_symbol", "genesymbol", "symbol");

                if ((geneId == null || geneId.isBlank())
                        && (geneSymbol == null || geneSymbol.isBlank())) {
                    throw rowError(file, lineNumber,
                            "At least one of gene_id or gene_symbol must be populated");
                }

                double fdr = parseRequiredDouble(
                        row, file, lineNumber, "fdr", "q_value", "qvalue", "padj"
                );
                double dpsi = parseRequiredDouble(
                        row, file, lineNumber, "dpsi", "delta_psi", "delta_psi_value", "incleveldifference"
                );

                if (fdr > fdrCutoff || Math.abs(dpsi) < dpsiCutoff) continue;

                Map<String,String> fields = new LinkedHashMap<>(row);
                translateCoordinates(eventType, row, fields, file, lineNumber);

                out.add(new GenericSpliceEvent(
                        comparison,
                        eventType,
                        eventId,
                        geneId,
                        geneSymbol,
                        chr,
                        strand,
                        fdr,
                        dpsi,
                        Collections.unmodifiableMap(fields)
                ));
            }
        }

        return out;
    }

    private static void translateCoordinates(
            String eventType,
            Map<String,String> row,
            Map<String,String> fields,
            Path file,
            long lineNumber
    ) {
        switch (eventType) {
            case "SE" -> {
                Interval exon = interval(row, file, lineNumber,
                        "exon_start", "exon_end");
                putRmatsRange(fields, "exonStart_0base", "exonEnd", exon);
                putOptionalFlanks(row, fields, file, lineNumber);
            }

            case "A5SS", "A3SS" -> {
                Interval longExon = interval(row, file, lineNumber,
                        "long_exon_start", "long_exon_end");
                Interval shortExon = interval(row, file, lineNumber,
                        "short_exon_start", "short_exon_end");

                putRmatsRange(fields, "longExonStart_0base", "longExonEnd", longExon);
                putRmatsRange(fields, "shortES", "shortEE", shortExon);
            }

            case "MXE" -> {
                Interval exon1 = interval(row, file, lineNumber,
                        "exon1_start", "exon1_end");
                Interval exon2 = interval(row, file, lineNumber,
                        "exon2_start", "exon2_end");

                putRmatsRange(fields, "1stExonStart_0base", "1stExonEnd", exon1);
                putRmatsRange(fields, "2ndExonStart_0base", "2ndExonEnd", exon2);
                putOptionalFlanks(row, fields, file, lineNumber);
            }

            case "RI" -> {
                Interval upstream = interval(row, file, lineNumber,
                        "upstream_exon_start", "upstream_exon_end");
                Interval downstream = interval(row, file, lineNumber,
                        "downstream_exon_start", "downstream_exon_end");
                Interval retained = interval(row, file, lineNumber,
                        "retained_region_start", "retained_region_end");

                putRmatsRange(fields, "upstreamES", "upstreamEE", upstream);
                putRmatsRange(fields, "downstreamES", "downstreamEE", downstream);
                putRmatsRange(fields, "riExonStart_0base", "riExonEnd", retained);
            }

            default -> throw rowError(file, lineNumber,
                    "Unsupported event_type '" + eventType + "'");
        }
    }

    /**
     * Optional for SE and MXE: upstream_exon_end and downstream_exon_start (1-based), the two
     * ends of the caller's skipping junction. Used to prefer transcripts that join the event's
     * exon(s) to the same flanking exons. Both must be given, or neither.
     */
    private static void putOptionalFlanks(Map<String,String> row, Map<String,String> fields, Path file, long lineNumber) {
        String up = row.get("upstream_exon_end");
        String down = row.get("downstream_exon_start");
        boolean hasUp = up != null && !up.isBlank();
        boolean hasDown = down != null && !down.isBlank();
        if (!hasUp && !hasDown) return;
        if (hasUp != hasDown) {
            throw rowError(file, lineNumber,
                    "give both upstream_exon_end and downstream_exon_start, or neither");
        }
        int upEnd = parseRequiredInt(row, file, lineNumber, "upstream_exon_end");
        int downStart = parseRequiredInt(row, file, lineNumber, "downstream_exon_start");
        if (downStart <= upEnd) {
            throw rowError(file, lineNumber, "downstream_exon_start must be greater than upstream_exon_end");
        }
        fields.put("upstreamEE", Integer.toString(upEnd));
        fields.put("downstreamES", Integer.toString(downStart - 1));
    }

    private static Interval interval(
            Map<String,String> row,
            Path file,
            long lineNumber,
            String startColumn,
            String endColumn
    ) {
        int start = parseRequiredInt(row, file, lineNumber, startColumn);
        int end = parseRequiredInt(row, file, lineNumber, endColumn);

        if (start < 1) {
            throw rowError(file, lineNumber,
                    startColumn + " must be >= 1 because generic coordinates are 1-based inclusive");
        }
        if (end < start) {
            throw rowError(file, lineNumber,
                    endColumn + " must be >= " + startColumn);
        }

        return new Interval(start, end);
    }

    private static void putRmatsRange(
            Map<String,String> fields,
            String start0Key,
            String end1Key,
            Interval interval
    ) {
        fields.put(start0Key, Integer.toString(interval.start() - 1));
        fields.put(end1Key, Integer.toString(interval.end()));
    }

    private static void validateCommonHeaders(String[] header, Path file) {
        Set<String> names = new HashSet<>(Arrays.asList(header));

        List<String> required = List.of(
                "comparison", "event_type", "event_id", "strand"
        );

        List<String> missing = required.stream().filter(x -> !names.contains(x)).toList();
        if (!missing.isEmpty()) {
            throw new IllegalArgumentException(
                    "Generic TSV is missing required column(s) "
                            + String.join(", ", missing) + ": " + file
            );
        }

        if (!hasAny(names, "chr", "chrom", "chromosome")) {
            throw new IllegalArgumentException(
                    "Generic TSV is missing chromosome column (chr/chrom/chromosome): " + file
            );
        }
        if (!hasAny(names, "gene_id", "geneid", "gene_symbol", "genesymbol", "symbol")) {
            throw new IllegalArgumentException(
                    "Generic TSV must contain gene_id and/or gene_symbol: " + file
            );
        }
        if (!hasAny(names, "fdr", "q_value", "qvalue", "padj")) {
            throw new IllegalArgumentException(
                    "Generic TSV is missing FDR/q-value column: " + file
            );
        }
        if (!hasAny(names, "dpsi", "delta_psi", "delta_psi_value", "incleveldifference")) {
            throw new IllegalArgumentException(
                    "Generic TSV is missing dPSI column: " + file
            );
        }
    }

    private static boolean hasAny(Set<String> values, String... keys) {
        for (String key : keys) if (values.contains(key)) return true;
        return false;
    }

    private static String required(
            Map<String,String> row,
            Path file,
            long lineNumber,
            String... keys
    ) {
        String value = optional(row, keys);
        if (value == null || value.isBlank()) {
            throw rowError(file, lineNumber,
                    "Missing required value for " + String.join("/", keys));
        }
        return value;
    }

    private static String optional(Map<String,String> row, String... keys) {
        for (String key : keys) {
            String value = row.get(normalizeHeader(key));
            if (value != null && !value.isBlank()) return value;
        }
        return "";
    }

    private static double parseRequiredDouble(
            Map<String,String> row,
            Path file,
            long lineNumber,
            String... keys
    ) {
        String value = required(row, file, lineNumber, keys);
        try {
            return Double.parseDouble(value);
        } catch (NumberFormatException e) {
            throw rowError(file, lineNumber,
                    "Expected numeric value for " + String.join("/", keys)
                            + " but found '" + value + "'");
        }
    }

    private static int parseRequiredInt(
            Map<String,String> row,
            Path file,
            long lineNumber,
            String key
    ) {
        String value = required(row, file, lineNumber, key);
        try {
            return Integer.parseInt(value);
        } catch (NumberFormatException e) {
            throw rowError(file, lineNumber,
                    "Expected integer value for " + key + " but found '" + value + "'");
        }
    }

    private static IllegalArgumentException rowError(
            Path file,
            long lineNumber,
            String message
    ) {
        return new IllegalArgumentException(
                file + ": line " + lineNumber + ": " + message
        );
    }

    private static String nextDataLine(BufferedReader br) throws IOException {
        String line;
        while ((line = br.readLine()) != null) {
            if (line.isBlank() || line.stripLeading().startsWith("#")) continue;
            return line;
        }
        return null;
    }

    private static String normalizeHeader(String s) {
        if (s == null) return "";
        return s.trim()
                .toLowerCase(Locale.ROOT)
                .replace('-', '_')
                .replace(' ', '_');
    }

    private static String cleanField(String s) {
        if (s == null) return "";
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

    private record Interval(int start, int end) {}
}
