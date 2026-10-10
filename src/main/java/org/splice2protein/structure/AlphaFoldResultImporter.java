package org.splice2protein.structure;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Stream;

/**
 * Imports confidence summaries from AlphaFold 3 output directories generated
 * from Splice2Protein structure-preparation jobs. This intentionally summarizes
 * prediction confidence only; it does not claim structural disruption or perform
 * coordinate alignment.
 */
public final class AlphaFoldResultImporter {
    private AlphaFoldResultImporter() {}

    public static int importResults(Path structureDir, Path alphafoldResults) throws IOException {
        Path candidateFile = structureDir.resolve("structure_candidates.tsv");
        if (!Files.isRegularFile(candidateFile)) {
            throw new IllegalArgumentException(
                    "structure_candidates.tsv was not found in " + structureDir
                            + "; run with --structure-prep first"
            );
        }
        if (!Files.isDirectory(alphafoldResults)) {
            throw new IllegalArgumentException(
                    "--alphafold-results is not a directory: " + alphafoldResults
            );
        }

        Map<String, ManifestRow> manifest = readManifest(candidateFile);
        List<ResultRow> imported = new ArrayList<>();

        try (Stream<Path> paths = Files.walk(alphafoldResults)) {
            paths.filter(Files::isRegularFile)
                    .filter(p -> p.getFileName().toString().endsWith("_summary_confidences.json"))
                    .forEach(p -> {
                        String name = p.getFileName().toString();
                        String job = name.substring(0, name.length() - "_summary_confidences.json".length());
                        ManifestRow meta = manifest.get(job);
                        if (meta == null) return; // ignore seed/sample files and unrelated jobs
                        try {
                            imported.add(parseOne(job, meta, p));
                        } catch (IOException e) {
                            throw new RuntimeException(e);
                        }
                    });
        } catch (RuntimeException e) {
            if (e.getCause() instanceof IOException io) throw io;
            throw e;
        }

        imported.sort(Comparator.comparing(ResultRow::jobName));
        writeSummary(structureDir.resolve("alphafold_summary.tsv"), imported);
        writeComparison(structureDir.resolve("alphafold_form_comparison.tsv"), imported);
        return imported.size();
    }

    private static ResultRow parseOne(String job, ManifestRow meta, Path summaryFile) throws IOException {
        String summary = Files.readString(summaryFile, StandardCharsets.UTF_8);
        Double ptm = scalar(summary, "ptm");
        Double ranking = scalar(summary, "ranking_score");
        Double disorder = scalar(summary, "fraction_disordered");
        Boolean clash = bool(summary, "has_clash");
        Double chainPtm = firstArrayValue(summary, "chain_ptm");

        Path fullFile = summaryFile.resolveSibling(job + "_confidences.json");
        Double meanPlddt = Files.isRegularFile(fullFile) ? meanArray(fullFile, "atom_plddts") : null;
        Path model = summaryFile.resolveSibling(job + "_model.cif");

        return new ResultRow(
                job, meta.comparison(), meta.eventType(), meta.eventId(), meta.geneSymbol(),
                meta.transcriptId(), meta.form(), meta.proteinLength(), ptm, chainPtm,
                ranking, disorder, clash, meanPlddt,
                Files.isRegularFile(model) ? model.toString() : ""
        );
    }

    private static Map<String, ManifestRow> readManifest(Path file) throws IOException {
        Map<String, ManifestRow> out = new HashMap<>();
        try (BufferedReader br = Files.newBufferedReader(file, StandardCharsets.UTF_8)) {
            String headerLine = br.readLine();
            if (headerLine == null) return out;
            String[] header = headerLine.split("\t", -1);
            Map<String,Integer> idx = new HashMap<>();
            for (int i = 0; i < header.length; i++) idx.put(header[i], i);

            String line;
            while ((line = br.readLine()) != null) {
                String[] f = line.split("\t", -1);
                if (!"true".equalsIgnoreCase(get(f, idx, "structure_ready"))) continue;
                for (String formField : List.of("form1", "form2")) {
                    String job = get(f, idx, formField + "_job_name");
                    if (job.isBlank()) continue;
                    int len = parseInt(get(f, idx, formField + "_protein_length"));
                    String formName = get(f, idx, formField + "_name");
                    out.put(job, new ManifestRow(
                            get(f, idx, "comparison"), get(f, idx, "event_type"),
                            get(f, idx, "event_id"), get(f, idx, "gene_symbol"),
                            get(f, idx, "transcript_id"), formName, len
                    ));
                }
            }
        }
        return out;
    }

    private static void writeSummary(Path out, List<ResultRow> rows) throws IOException {
        try (BufferedWriter w = Files.newBufferedWriter(out, StandardCharsets.UTF_8)) {
            w.write(String.join("\t",
                    "job_name", "comparison", "event_type", "event_id", "gene_symbol",
                    "transcript_id", "form", "protein_length", "ptm", "chain_ptm",
                    "ranking_score", "fraction_disordered", "has_clash", "mean_atom_plddt",
                    "model_cif"
            ));
            w.newLine();
            for (ResultRow r : rows) {
                w.write(String.join("\t",
                        r.jobName(), r.comparison(), r.eventType(), r.eventId(), r.geneSymbol(),
                        r.transcriptId(), r.form(), Integer.toString(r.proteinLength()),
                        value(r.ptm()), value(r.chainPtm()), value(r.rankingScore()),
                        value(r.fractionDisordered()), value(r.hasClash()), value(r.meanAtomPlddt()),
                        r.modelCif()
                ));
                w.newLine();
            }
        }
    }

    private static void writeComparison(Path out, List<ResultRow> rows) throws IOException {
        Map<String, List<ResultRow>> grouped = new TreeMap<>();
        for (ResultRow r : rows) {
            String key = String.join("\t", r.comparison(), r.eventType(), r.eventId(), r.geneSymbol(), r.transcriptId());
            grouped.computeIfAbsent(key, k -> new ArrayList<>()).add(r);
        }

        try (BufferedWriter w = Files.newBufferedWriter(out, StandardCharsets.UTF_8)) {
            w.write(String.join("\t",
                    "comparison", "event_type", "event_id", "gene_symbol", "transcript_id",
                    "form1", "form2", "form1_ptm", "form2_ptm", "delta_ptm",
                    "form1_mean_atom_plddt", "form2_mean_atom_plddt", "delta_mean_atom_plddt",
                    "interpretation"
            ));
            w.newLine();

            for (Map.Entry<String,List<ResultRow>> e : grouped.entrySet()) {
                List<ResultRow> x = e.getValue();
                if (x.size() < 2) continue;
                x.sort(Comparator.comparing(ResultRow::form));
                ResultRow a = x.get(0);
                ResultRow b = x.get(1);
                Double dPtm = diff(a.ptm(), b.ptm());
                Double dPlddt = diff(a.meanAtomPlddt(), b.meanAtomPlddt());
                String[] key = e.getKey().split("\t", -1);
                w.write(String.join("\t",
                        key[0], key[1], key[2], key[3], key[4], a.form(), b.form(),
                        value(a.ptm()), value(b.ptm()), value(dPtm),
                        value(a.meanAtomPlddt()), value(b.meanAtomPlddt()), value(dPlddt),
                        "confidence_comparison_only"
                ));
                w.newLine();
            }
        }
    }

    private static Double scalar(String json, String key) {
        Matcher m = Pattern.compile("\\\"" + Pattern.quote(key) + "\\\"\\s*:\\s*(-?[0-9]+(?:\\.[0-9]+)?(?:[eE][+-]?[0-9]+)?)").matcher(json);
        return m.find() ? Double.parseDouble(m.group(1)) : null;
    }

    private static Boolean bool(String json, String key) {
        Matcher m = Pattern.compile("\\\"" + Pattern.quote(key) + "\\\"\\s*:\\s*(true|false)").matcher(json);
        return m.find() ? Boolean.parseBoolean(m.group(1)) : null;
    }

    private static Double firstArrayValue(String json, String key) {
        Matcher m = Pattern.compile("\\\"" + Pattern.quote(key) + "\\\"\\s*:\\s*\\[\\s*(-?[0-9]+(?:\\.[0-9]+)?(?:[eE][+-]?[0-9]+)?)").matcher(json);
        return m.find() ? Double.parseDouble(m.group(1)) : null;
    }

    private static Double meanArray(Path file, String key) throws IOException {
        String json = Files.readString(file, StandardCharsets.UTF_8);
        int k = json.indexOf("\"" + key + "\"");
        if (k < 0) return null;
        int start = json.indexOf('[', k);
        if (start < 0) return null;
        int depth = 0;
        int end = -1;
        for (int i = start; i < json.length(); i++) {
            char c = json.charAt(i);
            if (c == '[') depth++;
            else if (c == ']') {
                depth--;
                if (depth == 0) { end = i; break; }
            }
        }
        if (end < 0) return null;
        String array = json.substring(start + 1, end);
        Matcher m = Pattern.compile("-?[0-9]+(?:\\.[0-9]+)?(?:[eE][+-]?[0-9]+)?").matcher(array);
        double sum = 0.0;
        long n = 0;
        while (m.find()) {
            sum += Double.parseDouble(m.group());
            n++;
        }
        return n == 0 ? null : sum / n;
    }

    private static String get(String[] f, Map<String,Integer> idx, String key) {
        Integer i = idx.get(key);
        return i == null || i >= f.length ? "" : f[i];
    }

    private static int parseInt(String x) {
        if (x == null || x.isBlank()) return 0;
        try { return Integer.parseInt(x); } catch (NumberFormatException e) { return 0; }
    }

    private static Double diff(Double a, Double b) {
        return a == null || b == null ? null : b - a;
    }

    private static String value(Object x) {
        if (x == null) return "";
        if (x instanceof Double d) return String.format(Locale.ROOT, "%.6f", d);
        return x.toString();
    }

    private record ManifestRow(
            String comparison, String eventType, String eventId, String geneSymbol,
            String transcriptId, String form, int proteinLength
    ) {}

    private record ResultRow(
            String jobName, String comparison, String eventType, String eventId, String geneSymbol,
            String transcriptId, String form, int proteinLength, Double ptm, Double chainPtm,
            Double rankingScore, Double fractionDisordered, Boolean hasClash,
            Double meanAtomPlddt, String modelCif
    ) {}
}
