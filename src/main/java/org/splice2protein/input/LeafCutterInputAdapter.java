package org.splice2protein.input;

import org.splice2protein.model.GenericSpliceEvent;
import org.splice2protein.model.GenomicInterval;
import org.splice2protein.model.SpliceEvent;
import org.splice2protein.model.TranscriptModel;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.Stream;

/**
 * Conservative annotation-aware projection of LeafCutter intron clusters onto
 * canonical Splice2Protein events. LeafCutter is intron-centric, so only
 * topologies that can be resolved unambiguously against the supplied GTF are
 * emitted. Junction-only data are not used to invent retained-intron events.
 */
public final class LeafCutterInputAdapter implements SpliceEventInputAdapter {
    private final Map<String, TranscriptModel> transcripts;
    private final String comparisonOverride;
    private final Map<String,List<JunctionAnnotation>> junctionIndex;
    private final List<Diagnostic> diagnostics = new ArrayList<>();

    public LeafCutterInputAdapter(
            Map<String, TranscriptModel> transcripts,
            String comparisonOverride
    ) {
        this.transcripts = transcripts;
        this.comparisonOverride = comparisonOverride == null ? "" : comparisonOverride.trim();
        this.junctionIndex = buildJunctionIndex(transcripts);
    }

    @Override
    public String name() {
        return "LeafCutter differential splicing";
    }

    @Override
    public List<SpliceEvent> read(Path input, double fdrCutoff, double dpsiCutoff) throws Exception {
        List<FilePair> pairs = discover(input);
        System.err.println("LeafCutter result pairs discovered: " + pairs.size());
        System.err.println("LeafCutter projection: annotation-resolvable SE/A3SS/A5SS only; RI is not inferred from junction-only data");

        List<SpliceEvent> out = new ArrayList<>();
        for (FilePair pair : pairs) {
            String comparison = comparisonOverride.isBlank() ? pair.prefix : comparisonOverride;
            System.err.println("reading LeafCutter: " + comparison + " | " + pair.clusterFile.getFileName());
            out.addAll(readPair(pair, comparison, fdrCutoff, dpsiCutoff));
        }
        return out;
    }

    @Override
    public void writeDiagnostics(Path outDir) throws Exception {
        if (diagnostics.isEmpty()) return;
        Path file = outDir.resolve("leafcutter_projection.tsv");
        try (BufferedWriter bw = Files.newBufferedWriter(file)) {
            bw.write("comparison\tcluster\tprojection_status\tprojected_event_type\tgene_id\tgene_symbol\tevent_id\treason");
            bw.newLine();
            for (Diagnostic d : diagnostics) {
                bw.write(String.join("\t", d.comparison, d.cluster, d.status, d.eventType,
                        d.geneId, d.geneSymbol, d.eventId, d.reason));
                bw.newLine();
            }
        }
        System.err.println("LeafCutter projection diagnostics: " + file);
    }

    private List<SpliceEvent> readPair(
            FilePair pair,
            String comparison,
            double fdrCutoff,
            double dpsiCutoff
    ) throws Exception {
        Map<String,Double> qByCluster = readClusterQ(pair.clusterFile);
        Map<String,List<EffectRow>> effects = readEffects(pair.effectFile);
        List<SpliceEvent> out = new ArrayList<>();

        for (Map.Entry<String,Double> clusterEntry : qByCluster.entrySet()) {
            String cluster = clusterEntry.getKey();
            double q = clusterEntry.getValue();
            if (Double.isNaN(q) || q > fdrCutoff) continue;

            List<EffectRow> rows = effects.getOrDefault(normalizeCluster(cluster), List.of());
            if (rows.size() < 2) {
                diagnostics.add(new Diagnostic(comparison, cluster, "unresolved", "", "", "", "",
                        "fewer_than_two_effect_size_introns"));
                continue;
            }

            int before = out.size();
            Set<String> emitted = new HashSet<>();

            projectSkippedExons(comparison, cluster, q, rows, dpsiCutoff, emitted, out);
            projectAlternativeSpliceSites(comparison, cluster, q, rows, dpsiCutoff, emitted, out);

            if (out.size() == before) {
                diagnostics.add(new Diagnostic(comparison, cluster, "unresolved", "", "", "", "",
                        "no_unambiguous_canonical_event_projection"));
            }
        }
        return out;
    }

    private void projectSkippedExons(
            String comparison,
            String cluster,
            double q,
            List<EffectRow> rows,
            double dpsiCutoff,
            Set<String> emitted,
            List<SpliceEvent> out
    ) {
        Map<String,EffectRow> rowByJunction = rowsByJunction(rows);
        Set<String> candidateGenes = candidateGeneKeys(rows);

        for (String geneKey : candidateGenes) {
            for (TranscriptModel tx : transcripts.values()) {
                if (!geneKey.equals(InputAdapterSupport.geneKey(tx.geneId))) continue;
                List<GenomicInterval> genomic = new ArrayList<>(tx.exons);
                genomic.sort(Comparator.comparingInt(GenomicInterval::start));
                if (genomic.size() < 3) continue;

                for (int i = 0; i + 2 < genomic.size(); i++) {
                    GenomicInterval up = genomic.get(i);
                    GenomicInterval target = genomic.get(i + 1);
                    GenomicInterval down = genomic.get(i + 2);

                    String j1 = junctionKey(tx.chr, up.end(), target.start());
                    String j2 = junctionKey(tx.chr, target.end(), down.start());
                    String skip = junctionKey(tx.chr, up.end(), down.start());
                    if (!rowByJunction.containsKey(j1)
                            || !rowByJunction.containsKey(j2)
                            || !rowByJunction.containsKey(skip)) continue;

                    double dpsi = -rowByJunction.get(skip).dpsi;
                    if (Math.abs(dpsi) < dpsiCutoff) continue;

                    String dedupe = "SE|" + geneKey + "|" + tx.chr + ":" + target.start() + "-" + target.end();
                    if (!emitted.add(dedupe)) continue;

                    Map<String,String> fields = new LinkedHashMap<>();
                    fields.put("exonStart_0base", Integer.toString(target.start() - 1));
                    fields.put("exonEnd", Integer.toString(target.end()));
                    fields.put("upstreamEE", Integer.toString(up.end()));
                    fields.put("downstreamES", Integer.toString(down.start() - 1));
                    fields.put("source_format", "leafcutter");
                    fields.put("source_cluster", cluster);
                    fields.put("leafcutter_dpsi_definition", "negative_delta_psi_of_skipping_junction");

                    String eventId = "leafcutter:" + cluster + ":SE:"
                            + target.start() + "-" + target.end();
                    out.add(new GenericSpliceEvent(
                            comparison, "SE", eventId, tx.geneId, nullToEmpty(tx.geneName), tx.chr,
                            tx.strand, q, dpsi, Collections.unmodifiableMap(fields)
                    ));
                    diagnostics.add(new Diagnostic(comparison, cluster, "projected", "SE",
                            nullToEmpty(tx.geneId), nullToEmpty(tx.geneName), eventId, "ok"));
                }
            }
        }
    }

    private void projectAlternativeSpliceSites(
            String comparison,
            String cluster,
            double q,
            List<EffectRow> rows,
            double dpsiCutoff,
            Set<String> emitted,
            List<SpliceEvent> out
    ) {
        Set<String> candidateGenes = candidateGeneKeys(rows);
        for (int i = 0; i < rows.size(); i++) {
            for (int j = i + 1; j < rows.size(); j++) {
                EffectRow a = rows.get(i);
                EffectRow b = rows.get(j);
                if (!InputAdapterSupport.sameChr(a.chr, b.chr)) continue;
                boolean sharesOneBoundary = (a.start == b.start) ^ (a.end == b.end);
                if (!sharesOneBoundary) continue;

                InputAdapterSupport.Junction ja = new InputAdapterSupport.Junction(a.start, a.end);
                InputAdapterSupport.Junction jb = new InputAdapterSupport.Junction(b.start, b.end);

                for (String geneKey : candidateGenes) {
                    TranscriptModel exemplar = transcripts.values().stream()
                            .filter(tx -> geneKey.equals(InputAdapterSupport.geneKey(tx.geneId)))
                            .findFirst().orElse(null);
                    if (exemplar == null) continue;

                    Optional<InputAdapterSupport.AltSpliceProjection> projected =
                            InputAdapterSupport.resolveAltSplice(
                                    transcripts,
                                    exemplar.geneId,
                                    exemplar.geneName,
                                    a.chr,
                                    exemplar.strand,
                                    ja,
                                    jb
                            );
                    if (projected.isEmpty()) continue;
                    InputAdapterSupport.AltSpliceProjection p = projected.get();

                    EffectRow longRow = sameJunction(p.longFormJunction(), a) ? a
                            : sameJunction(p.longFormJunction(), b) ? b : null;
                    if (longRow == null) continue;
                    double dpsi = longRow.dpsi;
                    if (Math.abs(dpsi) < dpsiCutoff) continue;

                    String dedupe = p.eventType() + "|" + geneKey + "|"
                            + p.longExon().start() + "-" + p.longExon().end() + "|"
                            + p.shortExon().start() + "-" + p.shortExon().end();
                    if (!emitted.add(dedupe)) continue;

                    Map<String,String> fields = new LinkedHashMap<>(InputAdapterSupport.altSpliceFields(p));
                    fields.put("source_format", "leafcutter");
                    fields.put("source_cluster", cluster);
                    fields.put("leafcutter_dpsi_definition", "delta_psi_of_long_exon_junction");

                    String eventId = "leafcutter:" + cluster + ":" + p.eventType() + ":"
                            + p.longExon().start() + "-" + p.longExon().end() + ":"
                            + p.shortExon().start() + "-" + p.shortExon().end();
                    out.add(new GenericSpliceEvent(
                            comparison, p.eventType(), eventId, p.geneId(), nullToEmpty(p.geneName()),
                            p.chr(), p.strand(), q, dpsi, Collections.unmodifiableMap(fields)
                    ));
                    diagnostics.add(new Diagnostic(comparison, cluster, "projected", p.eventType(),
                            nullToEmpty(p.geneId()), nullToEmpty(p.geneName()), eventId, "ok"));
                }
            }
        }
    }

    private Set<String> candidateGeneKeys(List<EffectRow> rows) {
        Set<String> out = new TreeSet<>();
        for (EffectRow row : rows) {
            List<JunctionAnnotation> annotations = junctionIndex.get(junctionKey(row.chr, row.start, row.end));
            if (annotations == null) continue;
            for (JunctionAnnotation a : annotations) {
                String key = InputAdapterSupport.geneKey(a.geneId);
                if (key != null && !key.isBlank()) out.add(key);
            }
        }
        return out;
    }

    private static Map<String,EffectRow> rowsByJunction(List<EffectRow> rows) {
        Map<String,EffectRow> out = new HashMap<>();
        for (EffectRow r : rows) out.put(junctionKey(r.chr, r.start, r.end), r);
        return out;
    }

    private static Map<String,List<JunctionAnnotation>> buildJunctionIndex(Map<String, TranscriptModel> transcripts) {
        Map<String,List<JunctionAnnotation>> out = new HashMap<>();
        for (TranscriptModel tx : transcripts.values()) {
            List<GenomicInterval> genomic = new ArrayList<>(tx.exons);
            genomic.sort(Comparator.comparingInt(GenomicInterval::start));
            for (int i = 0; i + 1 < genomic.size(); i++) {
                GenomicInterval left = genomic.get(i);
                GenomicInterval right = genomic.get(i + 1);
                String key = junctionKey(tx.chr, left.end(), right.start());
                out.computeIfAbsent(key, k -> new ArrayList<>()).add(
                        new JunctionAnnotation(tx.geneId, tx.geneName, tx.chr, tx.strand)
                );
            }
        }
        return out;
    }

    private static boolean sameJunction(InputAdapterSupport.Junction j, EffectRow r) {
        return j.leftExonEnd() == r.start && j.rightExonStart() == r.end;
    }

    private static String junctionKey(String chr, int start, int end) {
        return InputAdapterSupport.chrKey(chr) + ":" + start + ":" + end;
    }

    private static Map<String,Double> readClusterQ(Path file) throws Exception {
        try (BufferedReader br = Files.newBufferedReader(file)) {
            String line = br.readLine();
            if (line == null) return Map.of();
            String[] header = line.split("\\t", -1);
            Map<String,Integer> h = headerMap(header);
            int clusterCol = column(h, "cluster");
            Integer qCol = optionalColumn(h, "p.adjust", "p_adjust", "padj", "fdr", "qvalue", "q_value");
            Integer pCol = optionalColumn(h, "p", "pvalue", "p_value");
            if (qCol == null && pCol == null) {
                throw new IllegalArgumentException("LeafCutter cluster significance file lacks p.adjust/p-value column: " + file);
            }

            List<String> clusters = new ArrayList<>();
            List<Double> values = new ArrayList<>();
            String row;
            while ((row = br.readLine()) != null) {
                if (row.isBlank()) continue;
                String[] f = row.split("\\t", -1);
                if (clusterCol >= f.length) continue;
                int c = qCol != null ? qCol : pCol;
                if (c >= f.length) continue;
                double v = parseDouble(f[c]);
                if (Double.isNaN(v)) continue;
                clusters.add(normalizeCluster(f[clusterCol]));
                values.add(v);
            }

            double[] q;
            if (qCol != null) {
                q = values.stream().mapToDouble(Double::doubleValue).toArray();
            } else {
                q = InputAdapterSupport.bhAdjust(values.stream().mapToDouble(Double::doubleValue).toArray());
            }
            Map<String,Double> out = new LinkedHashMap<>();
            for (int i = 0; i < clusters.size(); i++) out.put(clusters.get(i), q[i]);
            return out;
        }
    }

    private static Map<String,List<EffectRow>> readEffects(Path file) throws Exception {
        try (BufferedReader br = Files.newBufferedReader(file)) {
            String line = br.readLine();
            if (line == null) return Map.of();
            String[] header = line.split("\\t", -1);
            Map<String,Integer> h = headerMap(header);
            int intronCol = column(h, "intron");
            int dpsiCol = column(h, "deltapsi", "delta_psi", "dpsi");

            Map<String,List<EffectRow>> out = new LinkedHashMap<>();
            String row;
            while ((row = br.readLine()) != null) {
                if (row.isBlank()) continue;
                String[] f = row.split("\\t", -1);
                if (Math.max(intronCol, dpsiCol) >= f.length) continue;
                String intron = f[intronCol].trim();
                String[] x = intron.split(":", -1);
                if (x.length < 4) continue;
                int start;
                int end;
                try {
                    start = Integer.parseInt(x[x.length - 3]);
                    end = Integer.parseInt(x[x.length - 2]);
                } catch (NumberFormatException e) {
                    continue;
                }
                String chr = String.join(":", Arrays.copyOfRange(x, 0, x.length - 3));
                String clu = x[x.length - 1];
                double dpsi = parseDouble(f[dpsiCol]);
                if (Double.isNaN(dpsi)) continue;
                String cluster = normalizeCluster(chr + ":" + clu);
                out.computeIfAbsent(cluster, k -> new ArrayList<>())
                        .add(new EffectRow(intron, chr, start, end, cluster, dpsi));
            }
            return out;
        }
    }

    private static List<FilePair> discover(Path input) throws Exception {
        if (Files.isRegularFile(input)) {
            if (isFilesystemMetadata(input)) {
                throw new IllegalArgumentException(
                        "LeafCutter input is a filesystem metadata file and will be ignored: " + input
                );
            }

            Path dir = input.getParent() == null ? Path.of(".") : input.getParent();
            String n = input.getFileName().toString();
            if (n.endsWith("_cluster_significance.txt")) {
                String prefix = n.substring(0, n.length() - "_cluster_significance.txt".length());
                Path effect = dir.resolve(prefix + "_effect_sizes.txt");
                if (!Files.exists(effect)) throw new IllegalArgumentException("missing LeafCutter effect-size file: " + effect);
                return List.of(new FilePair(prefix, input, effect));
            }
            if (n.endsWith("_effect_sizes.txt")) {
                String prefix = n.substring(0, n.length() - "_effect_sizes.txt".length());
                Path cluster = dir.resolve(prefix + "_cluster_significance.txt");
                if (!Files.exists(cluster)) throw new IllegalArgumentException("missing LeafCutter cluster-significance file: " + cluster);
                return List.of(new FilePair(prefix, cluster, input));
            }
            throw new IllegalArgumentException("LeafCutter input must be *_cluster_significance.txt or *_effect_sizes.txt: " + input);
        }
        if (!Files.isDirectory(input)) throw new IllegalArgumentException("input does not exist: " + input);

        List<FilePair> out = new ArrayList<>();
        try (Stream<Path> s = Files.walk(input)) {
            List<Path> clusters = s.filter(Files::isRegularFile)
                    .filter(p -> !isFilesystemMetadata(p))
                    .filter(p -> p.getFileName().toString().endsWith("_cluster_significance.txt"))
                    .sorted().toList();
            for (Path cluster : clusters) {
                String n = cluster.getFileName().toString();
                String prefix = n.substring(0, n.length() - "_cluster_significance.txt".length());
                Path effect = cluster.getParent().resolve(prefix + "_effect_sizes.txt");
                if (Files.exists(effect)) out.add(new FilePair(prefix, cluster, effect));
            }
        }
        if (out.isEmpty()) throw new IllegalArgumentException("no paired LeafCutter result files found under: " + input);
        return out;
    }

    private static boolean isFilesystemMetadata(Path path) {
        if (path == null || path.getFileName() == null) return false;
        String name = path.getFileName().toString();

        return name.startsWith("._")
                || name.equals(".DS_Store")
                || name.equals("Thumbs.db");
    }

    private static Map<String,Integer> headerMap(String[] header) {
        Map<String,Integer> out = new HashMap<>();
        for (int i = 0; i < header.length; i++) {
            out.put(header[i].trim().toLowerCase(Locale.ROOT), i);
        }
        return out;
    }

    private static int column(Map<String,Integer> h, String... names) {
        Integer x = optionalColumn(h, names);
        if (x == null) throw new IllegalArgumentException("missing required column: " + String.join("/", names));
        return x;
    }

    private static Integer optionalColumn(Map<String,Integer> h, String... names) {
        for (String name : names) {
            Integer x = h.get(name.toLowerCase(Locale.ROOT));
            if (x != null) return x;
        }
        return null;
    }

    private static double parseDouble(String value) {
        try { return Double.parseDouble(value.trim()); }
        catch (Exception e) { return Double.NaN; }
    }

    private static String normalizeCluster(String cluster) {
        return cluster == null ? "" : cluster.trim().replaceFirst("^chr", "chr");
    }

    private static String nullToEmpty(String x) { return x == null ? "" : x; }

    private record FilePair(String prefix, Path clusterFile, Path effectFile) {}
    private record EffectRow(String intron, String chr, int start, int end, String cluster, double dpsi) {}
    private record JunctionAnnotation(String geneId, String geneName, String chr, char strand) {}
    private record Diagnostic(String comparison, String cluster, String status, String eventType,
                              String geneId, String geneSymbol, String eventId, String reason) {}
}
