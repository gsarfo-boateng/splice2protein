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
 * Imports confidence summaries from AlphaFold 3 output directories generated from
 * Splice2Protein structure-preparation jobs, and compares the two forms of each event.
 *
 * The comparison separates the residues the two forms share (identical N-terminal
 * prefix and C-terminal suffix, recorded at --structure-prep time) from the residues
 * that are gained, lost or swapped, because whole-protein means mix a confidence
 * change with a length change. For the shared residues it also reports the C-alpha
 * RMSD after optimal superposition, i.e. how much the shared part moves between the
 * two models. All values describe model confidence and model geometry, not measured
 * stability or function.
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
            for (Path p : (Iterable<Path>) paths.filter(Files::isRegularFile)::iterator) {
                String name = p.getFileName().toString();
                if (!name.endsWith("_summary_confidences.json")) continue;
                String job = name.substring(0, name.length() - "_summary_confidences.json".length());
                ManifestRow meta = manifest.get(job);
                if (meta == null) continue; // seed/sample files and unrelated jobs
                imported.add(parseOne(job, meta, p));
            }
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
        Boolean clash = flag(summary, "has_clash");
        Double chainPtm = firstArrayValue(summary, "chain_ptm");

        Path fullFile = summaryFile.resolveSibling(job + "_confidences.json");
        Double meanAtomPlddt = Files.isRegularFile(fullFile) ? meanArray(fullFile, "atom_plddts") : null;

        Path model = summaryFile.resolveSibling(job + "_model.cif");
        Residues residues = Files.isRegularFile(model) ? readModel(model) : Residues.EMPTY;

        return new ResultRow(
                job, meta, ptm, chainPtm, ranking, disorder, clash, meanAtomPlddt,
                residues, Files.isRegularFile(model) ? model.toString() : ""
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
                int prefix = parseInt(get(f, idx, "shared_prefix_aa"));
                int suffix = parseInt(get(f, idx, "shared_suffix_aa"));
                for (int formIndex = 1; formIndex <= 2; formIndex++) {
                    String formField = "form" + formIndex;
                    String job = get(f, idx, formField + "_job_name");
                    if (job.isBlank()) continue;
                    out.put(job, new ManifestRow(
                            get(f, idx, "comparison"), get(f, idx, "event_type"),
                            get(f, idx, "event_id"), get(f, idx, "gene_symbol"),
                            get(f, idx, "transcript_id"), get(f, idx, formField + "_name"), formIndex,
                            parseInt(get(f, idx, formField + "_protein_length")), prefix, suffix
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
                    "mean_residue_plddt", "model_cif"
            ));
            w.newLine();
            for (ResultRow r : rows) {
                ManifestRow m = r.meta();
                w.write(String.join("\t",
                        r.jobName(), m.comparison(), m.eventType(), m.eventId(), m.geneSymbol(),
                        m.transcriptId(), m.form(), Integer.toString(m.proteinLength()),
                        value(r.ptm()), value(r.chainPtm()), value(r.rankingScore()),
                        value(r.fractionDisordered()), value(r.hasClash()), value(r.meanAtomPlddt()),
                        value(mean(r.residues().plddt(), 0, r.residues().plddt().length)),
                        r.modelCif()
                ));
                w.newLine();
            }
        }
    }

    private static void writeComparison(Path out, List<ResultRow> rows) throws IOException {
        Map<String, ResultRow[]> grouped = new TreeMap<>();
        for (ResultRow r : rows) {
            ManifestRow m = r.meta();
            String key = String.join("\t", m.comparison(), m.eventType(), m.eventId(), m.geneSymbol(), m.transcriptId());
            grouped.computeIfAbsent(key, k -> new ResultRow[2])[m.formIndex() - 1] = r;
        }

        try (BufferedWriter w = Files.newBufferedWriter(out, StandardCharsets.UTF_8)) {
            w.write(String.join("\t",
                    "comparison", "event_type", "event_id", "gene_symbol", "transcript_id",
                    "form1", "form2", "form1_ptm", "form2_ptm", "delta_ptm",
                    "form1_mean_atom_plddt", "form2_mean_atom_plddt", "delta_mean_atom_plddt",
                    "shared_residues", "form1_shared_plddt", "form2_shared_plddt", "delta_shared_plddt",
                    "form1_unique_residues", "form1_unique_plddt",
                    "form2_unique_residues", "form2_unique_plddt",
                    "shared_region_ca_rmsd", "interpretation"
            ));
            w.newLine();

            for (Map.Entry<String, ResultRow[]> e : grouped.entrySet()) {
                ResultRow a = e.getValue()[0];
                ResultRow b = e.getValue()[1];
                if (a == null || b == null) continue;

                Regions g = Regions.of(a, b);
                String[] key = e.getKey().split("\t", -1);
                w.write(String.join("\t",
                        key[0], key[1], key[2], key[3], key[4], a.meta().form(), b.meta().form(),
                        value(a.ptm()), value(b.ptm()), value(diff(a.ptm(), b.ptm())),
                        value(a.meanAtomPlddt()), value(b.meanAtomPlddt()),
                        value(diff(a.meanAtomPlddt(), b.meanAtomPlddt())),
                        g.residuesAvailable() ? Integer.toString(g.sharedCount()) : "",
                        value(g.sharedPlddtA()), value(g.sharedPlddtB()), value(diff(g.sharedPlddtA(), g.sharedPlddtB())),
                        g.residuesAvailable() ? Integer.toString(g.uniqueCountA()) : "", value(g.uniquePlddtA()),
                        g.residuesAvailable() ? Integer.toString(g.uniqueCountB()) : "", value(g.uniquePlddtB()),
                        value(g.sharedRmsd()), "model_confidence_and_geometry_only"
                ));
                w.newLine();
            }
        }
    }

    /** Shared (prefix + suffix) and form-specific residue sets of two forms. */
    private record Regions(boolean residuesAvailable, int sharedCount,
                           Double sharedPlddtA, Double sharedPlddtB,
                           int uniqueCountA, Double uniquePlddtA,
                           int uniqueCountB, Double uniquePlddtB,
                           Double sharedRmsd) {

        static Regions of(ResultRow a, ResultRow b) {
            Residues ra = a.residues();
            Residues rb = b.residues();
            int la = a.meta().proteinLength();
            int lb = b.meta().proteinLength();
            boolean ok = ra.plddt().length == la && rb.plddt().length == lb && la > 0 && lb > 0;
            if (!ok) return new Regions(false, 0, null, null, 0, null, 0, null, null);

            int prefix = Math.min(a.meta().sharedPrefix(), Math.min(la, lb));
            int suffix = Math.min(a.meta().sharedSuffix(), Math.min(la, lb) - prefix);

            List<Integer> sa = new ArrayList<>();
            List<Integer> sb = new ArrayList<>();
            for (int i = 0; i < prefix; i++) { sa.add(i); sb.add(i); }
            for (int j = suffix; j >= 1; j--) { sa.add(la - j); sb.add(lb - j); }

            Double sharedA = meanAt(ra.plddt(), sa);
            Double sharedB = meanAt(rb.plddt(), sb);
            List<Integer> ua = complement(la, sa);
            List<Integer> ub = complement(lb, sb);

            Double rmsd = null;
            if (sa.size() >= 3 && ra.ca().length == la && rb.ca().length == lb) {
                double[][] x = new double[sa.size()][];
                double[][] y = new double[sb.size()][];
                boolean complete = true;
                for (int k = 0; k < sa.size(); k++) {
                    x[k] = ra.ca()[sa.get(k)];
                    y[k] = rb.ca()[sb.get(k)];
                    if (x[k] == null || y[k] == null) { complete = false; break; }
                }
                if (complete) rmsd = Superposition.rmsd(x, y);
            }

            return new Regions(true, sa.size(), sharedA, sharedB,
                    ua.size(), meanAt(ra.plddt(), ua), ub.size(), meanAt(rb.plddt(), ub), rmsd);
        }

        private static List<Integer> complement(int n, List<Integer> used) {
            Set<Integer> u = new HashSet<>(used);
            List<Integer> out = new ArrayList<>();
            for (int i = 0; i < n; i++) if (!u.contains(i)) out.add(i);
            return out;
        }
    }

    /** Per-residue pLDDT (mean over the residue's atoms) and C-alpha coordinates, in sequence order. */
    private record Residues(double[] plddt, double[][] ca) {
        static final Residues EMPTY = new Residues(new double[0], new double[0][]);
    }

    /** Reads the _atom_site loop of an AlphaFold 3 mmCIF model (single protein chain). */
    static Residues readModel(Path cif) throws IOException {
        List<String> lines = Files.readAllLines(cif, StandardCharsets.UTF_8);
        List<String> cols = new ArrayList<>();
        int i = 0;
        while (i < lines.size()) {
            String t = lines.get(i).trim();
            if (t.equals("loop_") && i + 1 < lines.size() && lines.get(i + 1).trim().startsWith("_atom_site.")) {
                i++;
                while (i < lines.size() && lines.get(i).trim().startsWith("_atom_site.")) {
                    cols.add(lines.get(i).trim().substring("_atom_site.".length()));
                    i++;
                }
                break;
            }
            i++;
        }
        if (cols.isEmpty()) return Residues.EMPTY;

        int cSeq = cols.indexOf("label_seq_id");
        if (cSeq < 0) cSeq = cols.indexOf("auth_seq_id");
        int cAtom = cols.indexOf("label_atom_id");
        int cB = cols.indexOf("B_iso_or_equiv");
        int cX = cols.indexOf("Cartn_x");
        int cY = cols.indexOf("Cartn_y");
        int cZ = cols.indexOf("Cartn_z");
        int cAsym = cols.indexOf("label_asym_id");
        if (cSeq < 0 || cB < 0) return Residues.EMPTY;

        TreeMap<Integer, double[]> sum = new TreeMap<>();   // seq -> {sum, n}
        Map<Integer, double[]> ca = new HashMap<>();
        String firstChain = null;

        for (; i < lines.size(); i++) {
            String raw = lines.get(i);
            String t = raw.trim();
            if (t.isEmpty()) continue;
            if (t.startsWith("#") || t.startsWith("loop_") || t.startsWith("_")) break;
            List<String> f = tokens(raw);
            if (f.size() < cols.size()) continue;
            if (cAsym >= 0) {
                String chain = f.get(cAsym);
                if (firstChain == null) firstChain = chain;
                if (!chain.equals(firstChain)) continue;
            }
            int seq;
            double b;
            try {
                seq = Integer.parseInt(f.get(cSeq));
                b = Double.parseDouble(f.get(cB));
            } catch (NumberFormatException e) {
                continue;
            }
            double[] acc = sum.computeIfAbsent(seq, k -> new double[2]);
            acc[0] += b;
            acc[1] += 1;
            if (cAtom >= 0 && cX >= 0 && cY >= 0 && cZ >= 0 && "CA".equals(stripQuotes(f.get(cAtom)))) {
                try {
                    ca.put(seq, new double[]{
                            Double.parseDouble(f.get(cX)), Double.parseDouble(f.get(cY)), Double.parseDouble(f.get(cZ))});
                } catch (NumberFormatException ignored) {
                    // leave this residue without a C-alpha
                }
            }
        }

        double[] plddt = new double[sum.size()];
        double[][] coords = new double[sum.size()][];
        int k = 0;
        for (Map.Entry<Integer, double[]> e : sum.entrySet()) {
            plddt[k] = e.getValue()[0] / e.getValue()[1];
            coords[k] = ca.get(e.getKey());
            k++;
        }
        return new Residues(plddt, coords);
    }

    /** Whitespace tokenizer that keeps single- or double-quoted mmCIF values together. */
    static List<String> tokens(String line) {
        List<String> out = new ArrayList<>();
        int i = 0;
        int n = line.length();
        while (i < n) {
            char c = line.charAt(i);
            if (Character.isWhitespace(c)) { i++; continue; }
            if (c == '\'' || c == '"') {
                int j = i + 1;
                while (j < n && !(line.charAt(j) == c && (j + 1 == n || Character.isWhitespace(line.charAt(j + 1))))) j++;
                out.add(line.substring(i + 1, Math.min(j, n)));
                i = j + 1;
            } else {
                int j = i;
                while (j < n && !Character.isWhitespace(line.charAt(j))) j++;
                out.add(line.substring(i, j));
                i = j;
            }
        }
        return out;
    }

    private static String stripQuotes(String x) {
        if (x.length() >= 2 && (x.charAt(0) == '"' || x.charAt(0) == '\'')) return x.substring(1, x.length() - 1);
        return x;
    }

    private static Double scalar(String json, String key) {
        Matcher m = Pattern.compile("\\\"" + Pattern.quote(key) + "\\\"\\s*:\\s*(-?[0-9]+(?:\\.[0-9]+)?(?:[eE][+-]?[0-9]+)?)").matcher(json);
        return m.find() ? Double.parseDouble(m.group(1)) : null;
    }

    /** A JSON flag written either as true/false or as a number (non-zero = true). */
    private static Boolean flag(String json, String key) {
        Matcher m = Pattern.compile("\\\"" + Pattern.quote(key) + "\\\"\\s*:\\s*(true|false)").matcher(json);
        if (m.find()) return Boolean.parseBoolean(m.group(1));
        Double v = scalar(json, key);
        return v == null ? null : v != 0.0;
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

    private static Double mean(double[] x, int from, int to) {
        if (to <= from) return null;
        double s = 0;
        for (int i = from; i < to; i++) s += x[i];
        return s / (to - from);
    }

    private static Double meanAt(double[] x, List<Integer> idx) {
        if (idx.isEmpty()) return null;
        double s = 0;
        for (int i : idx) s += x[i];
        return s / idx.size();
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
            String transcriptId, String form, int formIndex, int proteinLength,
            int sharedPrefix, int sharedSuffix
    ) {}

    private record ResultRow(
            String jobName, ManifestRow meta, Double ptm, Double chainPtm,
            Double rankingScore, Double fractionDisordered, Boolean hasClash,
            Double meanAtomPlddt, Residues residues, String modelCif
    ) {}
}
