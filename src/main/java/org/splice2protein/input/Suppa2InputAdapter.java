package org.splice2protein.input;

import org.splice2protein.Main;
import org.splice2protein.model.GenericSpliceEvent;
import org.splice2protein.model.SpliceEvent;
import org.splice2protein.model.TranscriptModel;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.Stream;

/** Adapter for SUPPA2 local-event .dpsi output. */
public final class Suppa2InputAdapter implements SpliceEventInputAdapter {
    private final Map<String, TranscriptModel> transcripts;
    private final Main.SuppaPvalueMode pvalueMode;
    private final List<Diagnostic> diagnostics = new ArrayList<>();

    public Suppa2InputAdapter(
            Map<String, TranscriptModel> transcripts,
            Main.SuppaPvalueMode pvalueMode
    ) {
        this.transcripts = transcripts;
        this.pvalueMode = pvalueMode;
    }

    @Override
    public String name() {
        return "SUPPA2 local-event dpsi";
    }

    @Override
    public List<SpliceEvent> read(Path input, double fdrCutoff, double dpsiCutoff) throws Exception {
        List<Path> files = discover(input);
        System.err.println("SUPPA2 dpsi files discovered: " + files.size());
        System.err.println("SUPPA2 p-value mode: " + pvalueMode.name().toLowerCase(Locale.ROOT));
        if (pvalueMode == Main.SuppaPvalueMode.BH) {
            System.err.println("SUPPA2 p-values are BH-adjusted within each .dpsi file and comparison before --fdr filtering"
                    + " (one file per event type means one correction per event type);"
                    + " if diffSplice was run with -gc, use --suppa-pvalue-mode as_is");
        } else {
            System.err.println("SUPPA2 p-values are treated as already adjusted and used as supplied");
        }

        List<SpliceEvent> out = new ArrayList<>();
        for (Path file : files) {
            System.err.println("reading SUPPA2: " + file);
            out.addAll(readOne(file, fdrCutoff, dpsiCutoff));
        }
        return out;
    }

    @Override
    public void writeDiagnostics(Path outDir) throws Exception {
        if (diagnostics.isEmpty()) return;
        Path file = outDir.resolve("suppa2_projection.tsv");
        try (BufferedWriter bw = Files.newBufferedWriter(file)) {
            bw.write("source_file\tcomparison\tevent_id\tsource_event_type\tprojection_status\tprojected_event_type\treason");
            bw.newLine();
            for (Diagnostic d : diagnostics) {
                bw.write(String.join("\t", d.sourceFile, d.comparison, d.eventId, d.sourceType,
                        d.status, d.projectedType, d.reason));
                bw.newLine();
            }
        }
        System.err.println("SUPPA2 projection diagnostics: " + file);
    }

    private List<SpliceEvent> readOne(Path file, double fdrCutoff, double dpsiCutoff) throws Exception {
        List<String> lines = Files.readAllLines(file).stream()
                .filter(x -> !x.isBlank() && !x.stripLeading().startsWith("#"))
                .toList();
        if (lines.isEmpty()) return List.of();

        String[] header = split(lines.get(0));
        if (header.length < 2 || header.length % 2 != 0) {
            throw new IllegalArgumentException(
                    "SUPPA2 dpsi header must contain dPSI/p-value pairs (event-id column is intentionally absent): " + file
            );
        }

        int comparisons = header.length / 2;
        List<Raw> raw = new ArrayList<>();
        for (int lineIndex = 1; lineIndex < lines.size(); lineIndex++) {
            String[] f = split(lines.get(lineIndex));
            if (f.length < 1 + header.length) continue;
            String eventId = f[0];
            for (int c = 0; c < comparisons; c++) {
                double dpsi = parseDouble(f[1 + 2 * c]);
                double p = parseDouble(f[2 + 2 * c]);
                if (Double.isNaN(dpsi) || Double.isNaN(p)) continue;
                raw.add(new Raw(
                        eventId,
                        comparisonFromHeader(header[2 * c]),
                        dpsi,
                        p,
                        file.getFileName().toString()
                ));
            }
        }

        Map<String,List<Raw>> byComparison = new LinkedHashMap<>();
        for (Raw r : raw) byComparison.computeIfAbsent(r.comparison, k -> new ArrayList<>()).add(r);

        List<SpliceEvent> out = new ArrayList<>();
        for (Map.Entry<String,List<Raw>> entry : byComparison.entrySet()) {
            List<Raw> rows = entry.getValue();
            double[] p = rows.stream().mapToDouble(x -> x.p).toArray();
            double[] q = pvalueMode == Main.SuppaPvalueMode.BH
                    ? InputAdapterSupport.bhAdjust(p)
                    : Arrays.copyOf(p, p.length);

            for (int i = 0; i < rows.size(); i++) {
                Raw r = rows.get(i);
                if (q[i] > fdrCutoff || Math.abs(r.dpsi) < dpsiCutoff) continue;
                SpliceEvent projected = project(r, q[i]);
                if (projected != null) out.add(projected);
            }
        }
        return out;
    }

    private SpliceEvent project(Raw raw, double q) {
        ParsedId p;
        try {
            p = parseEventId(raw.eventId);
        } catch (Exception e) {
            diagnostics.add(new Diagnostic(raw.sourceFile, raw.comparison, raw.eventId, "",
                    "unresolved", "", "invalid_event_id:" + cleanReason(e.getMessage())));
            return null;
        }

        String sourceType = p.type;
        String targetType = switch (sourceType) {
            case "SE" -> "SE";
            case "A5" -> "A5SS";
            case "A3" -> "A3SS";
            case "MX" -> "MXE";
            case "RI" -> "RI";
            default -> "";
        };
        if (targetType.isBlank()) {
            diagnostics.add(new Diagnostic(raw.sourceFile, raw.comparison, raw.eventId, sourceType,
                    "skipped", "", "unsupported_local_event_type"));
            return null;
        }

        List<TranscriptModel> geneTx = InputAdapterSupport.transcriptsForGene(transcripts, p.geneId, "");
        String geneSymbol = geneTx.isEmpty() ? "" : nullToEmpty(geneTx.get(0).geneName);
        String chr = InputAdapterSupport.canonicalChr(transcripts, p.geneId, geneSymbol, p.chr);
        char strand = p.strand;
        Map<String,String> fields = new LinkedHashMap<>();

        try {
            switch (sourceType) {
                case "SE" -> {
                    requireParts(p, 2);
                    int[] a = pair(p.coordinateParts.get(0));
                    int[] b = pair(p.coordinateParts.get(1));
                    // SUPPA SE: upstreamEnd-targetStart : targetEnd-downstreamStart
                    fields.put("exonStart_0base", Integer.toString(a[1] - 1));
                    fields.put("exonEnd", Integer.toString(b[0]));
                    fields.put("upstreamEE", Integer.toString(a[0]));
                    fields.put("downstreamES", Integer.toString(b[1] - 1));
                }
                case "A5", "A3" -> {
                    requireParts(p, 2);
                    int[] a = pair(p.coordinateParts.get(0));
                    int[] b = pair(p.coordinateParts.get(1));
                    InputAdapterSupport.Junction j1 = new InputAdapterSupport.Junction(a[0], a[1]);
                    InputAdapterSupport.Junction j2 = new InputAdapterSupport.Junction(b[0], b[1]);
                    Optional<InputAdapterSupport.AltSpliceProjection> alt = InputAdapterSupport.resolveAltSplice(
                            transcripts, p.geneId, geneSymbol, p.chr, strand, j1, j2
                    );
                    if (alt.isEmpty()) {
                        diagnostics.add(new Diagnostic(raw.sourceFile, raw.comparison, raw.eventId, sourceType,
                                "unresolved", targetType, "annotation_did_not_resolve_unique_splice_site_pair"));
                        return null;
                    }
                    InputAdapterSupport.AltSpliceProjection ap = alt.get();
                    if (!targetType.equals(ap.eventType())) {
                        diagnostics.add(new Diagnostic(raw.sourceFile, raw.comparison, raw.eventId, sourceType,
                                "unresolved", targetType, "strand_or_annotation_event_type_mismatch"));
                        return null;
                    }
                    fields.putAll(InputAdapterSupport.altSpliceFields(ap));
                    geneSymbol = nullToEmpty(ap.geneName());
                    chr = ap.chr();
                    strand = ap.strand();
                }
                case "MX" -> {
                    requireParts(p, 4);
                    int[] j1 = pair(p.coordinateParts.get(0));
                    int[] j2 = pair(p.coordinateParts.get(1));
                    int[] j3 = pair(p.coordinateParts.get(2));
                    int[] j4 = pair(p.coordinateParts.get(3));
                    fields.put("1stExonStart_0base", Integer.toString(j1[1] - 1));
                    fields.put("1stExonEnd", Integer.toString(j2[0]));
                    fields.put("2ndExonStart_0base", Integer.toString(j3[1] - 1));
                    fields.put("2ndExonEnd", Integer.toString(j4[0]));
                    fields.put("upstreamEE", Integer.toString(j1[0]));
                    fields.put("downstreamES", Integer.toString(j2[1] - 1));
                }
                case "RI" -> {
                    // SUPPA RI: upstreamStart : upstreamEnd-downstreamStart : downstreamEnd
                    if (p.coordinateParts.size() != 3) throw new IllegalArgumentException("expected_3_coordinate_parts");
                    int upstreamStart = integer(p.coordinateParts.get(0));
                    int[] middle = pair(p.coordinateParts.get(1));
                    int downstreamEnd = integer(p.coordinateParts.get(2));
                    fields.put("upstreamES", Integer.toString(upstreamStart - 1));
                    fields.put("upstreamEE", Integer.toString(middle[0]));
                    fields.put("downstreamES", Integer.toString(middle[1] - 1));
                    fields.put("downstreamEE", Integer.toString(downstreamEnd));
                    fields.put("riExonStart_0base", Integer.toString(upstreamStart - 1));
                    fields.put("riExonEnd", Integer.toString(downstreamEnd));
                }
                default -> throw new IllegalStateException("unexpected type");
            }
        } catch (Exception e) {
            diagnostics.add(new Diagnostic(raw.sourceFile, raw.comparison, raw.eventId, sourceType,
                    "unresolved", targetType, "coordinate_projection_failed:" + cleanReason(e.getMessage())));
            return null;
        }

        fields.put("source_format", "suppa2");
        fields.put("source_event_id", raw.eventId);
        fields.put("source_pvalue", Double.toString(raw.p));
        diagnostics.add(new Diagnostic(raw.sourceFile, raw.comparison, raw.eventId, sourceType,
                "projected", targetType, "ok"));

        return new GenericSpliceEvent(
                raw.comparison,
                targetType,
                raw.eventId,
                p.geneId,
                geneSymbol,
                chr,
                strand,
                q,
                raw.dpsi,
                Collections.unmodifiableMap(fields)
        );
    }

    private static ParsedId parseEventId(String eventId) {
        int semi = eventId.indexOf(';');
        if (semi <= 0) throw new IllegalArgumentException("missing_gene_or_semicolon");
        String gene = eventId.substring(0, semi);
        String descriptor = eventId.substring(semi + 1);
        String[] x = descriptor.split(":", -1);
        if (x.length < 4) throw new IllegalArgumentException("too_few_event_fields");
        String type = x[0].toUpperCase(Locale.ROOT);
        String chr = x[1];
        char strand = x[x.length - 1].isBlank() ? '.' : x[x.length - 1].charAt(0);
        if (strand != '+' && strand != '-') throw new IllegalArgumentException("invalid_strand");
        List<String> coords = Arrays.asList(Arrays.copyOfRange(x, 2, x.length - 1));
        return new ParsedId(gene, type, chr, coords, strand);
    }

    private static void requireParts(ParsedId p, int n) {
        if (p.coordinateParts.size() != n) {
            throw new IllegalArgumentException("expected_" + n + "_coordinate_parts");
        }
    }

    private static int[] pair(String value) {
        String[] x = value.split("-", -1);
        if (x.length != 2) throw new IllegalArgumentException("invalid_coordinate_pair");
        return new int[]{integer(x[0]), integer(x[1])};
    }

    private static int integer(String value) {
        return Integer.parseInt(value);
    }

    private static String comparisonFromHeader(String header) {
        String x = header.trim();
        x = x.replaceFirst("(?i)_dpsi$", "");
        return x.isBlank() ? "suppa2" : x;
    }

    private static List<Path> discover(Path input) throws Exception {
        if (Files.isRegularFile(input)) return List.of(input);
        if (!Files.isDirectory(input)) throw new IllegalArgumentException("input does not exist: " + input);
        try (Stream<Path> s = Files.walk(input)) {
            List<Path> files = s.filter(Files::isRegularFile)
                    .filter(p -> p.getFileName().toString().toLowerCase(Locale.ROOT).endsWith(".dpsi"))
                    .sorted().toList();
            if (files.isEmpty()) throw new IllegalArgumentException("no SUPPA2 .dpsi files found under: " + input);
            return files;
        }
    }

    private static String[] split(String line) {
        return line.trim().split("\\s+", -1);
    }

    private static double parseDouble(String value) {
        try { return Double.parseDouble(value); }
        catch (Exception e) { return Double.NaN; }
    }

    private static String cleanReason(String x) {
        return x == null ? "unknown" : x.replace('\t', '_').replace(' ', '_');
    }

    private static String nullToEmpty(String x) { return x == null ? "" : x; }

    private record Raw(String eventId, String comparison, double dpsi, double p, String sourceFile) {}
    private record ParsedId(String geneId, String type, String chr, List<String> coordinateParts, char strand) {}
    private record Diagnostic(String sourceFile, String comparison, String eventId, String sourceType,
                              String status, String projectedType, String reason) {}
}
