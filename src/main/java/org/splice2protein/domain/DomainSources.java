package org.splice2protein.domain;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.zip.GZIPInputStream;

/**
 * Readers for domain matches.
 *
 * <ul>
 *   <li>an annotation table of domains on annotated proteins, keyed by transcript or protein ID
 *       (for example an Ensembl BioMart export, or a plain long-format table);</li>
 *   <li>an InterProScan TSV of Splice2Protein's own predicted_proteins.fasta;</li>
 *   <li>an HMMER --domtblout file (hmmscan or hmmsearch) of the same FASTA.</li>
 * </ul>
 *
 * The last two are keyed by the FASTA header (the first word), the first by transcript and
 * protein IDs.
 */
public final class DomainSources {

    private DomainSources() {
    }

    /** Database filter: null or empty accepts everything. */
    public record DatabaseFilter(Set<String> keys) {
        public static DatabaseFilter parse(String value) {
            if (value == null || value.isBlank() || value.trim().equalsIgnoreCase("all")) {
                return new DatabaseFilter(Set.of());
            }
            Set<String> keys = new LinkedHashSet<>();
            for (String part : value.split(",")) {
                String k = Domain.databaseKey(part);
                if (!k.isEmpty()) keys.add(k);
            }
            return new DatabaseFilter(Collections.unmodifiableSet(keys));
        }

        public boolean accepts(String database) {
            return keys.isEmpty() || keys.contains(Domain.databaseKey(database));
        }

        public String describe() {
            return keys.isEmpty() ? "all" : String.join(",", keys);
        }
    }

    // ---- annotation table -------------------------------------------------------------------

    /**
     * Domains on annotated proteins, by transcript or protein ID as written and by the ID without
     * its version; {@code versions} lists the versions each unversioned ID was written with.
     */
    public record AnnotationTable(Map<String, List<Domain>> byId, Map<String, Set<String>> versions) {
        public long proteins() {
            return byId.entrySet().stream()
                    .filter(e -> e.getKey().indexOf('.') < 0 && !e.getKey().startsWith("ENSP") && !e.getValue().isEmpty())
                    .count();
        }
    }

    private static final List<String> ID_HEADERS = List.of(
            "transcript_id", "transcript stable id version", "transcript stable id",
            "protein_id", "protein stable id version", "protein stable id"
    );

    /**
     * Domains on annotated proteins. Two layouts are read:
     * <ul>
     *   <li>long: an ID column plus database, accession, start, end (description optional);</li>
     *   <li>BioMart: an ID column plus, per database, "X ID", "X start", "X end" columns
     *       (and optionally "X Short Description" or "X Description").</li>
     * </ul>
     * Every transcript and protein ID column in the row is used as a key, as written and without
     * its version.
     */
    public static AnnotationTable readAnnotationTable(Path file, DatabaseFilter filter) throws IOException {
        Map<String, Set<Domain>> out = new HashMap<>();
        Map<String, Set<String>> versions = new HashMap<>();
        try (BufferedReader r = open(file)) {
            String headerLine = r.readLine();
            if (headerLine == null) return new AnnotationTable(Map.of(), Map.of());
            String[] header = headerLine.split("\t", -1);
            Map<String, Integer> col = new HashMap<>();
            for (int i = 0; i < header.length; i++) col.put(header[i].trim().toLowerCase(Locale.ROOT), i);

            List<Integer> idCols = new ArrayList<>();
            for (String h : ID_HEADERS) if (col.containsKey(h)) idCols.add(col.get(h));
            if (idCols.isEmpty()) {
                throw new IllegalArgumentException("domain table " + file + " needs a transcript or protein ID column"
                        + " (transcript_id, protein_id, or a BioMart 'Transcript stable ID' / 'Protein stable ID' column)");
            }

            List<Group> groups = new ArrayList<>();
            if (col.containsKey("accession") && col.containsKey("start") && col.containsKey("end")) {
                groups.add(new Group(null, col.get("database"), col.get("accession"), col.get("description"),
                        col.get("interpro_accession"), col.get("start"), col.get("end")));
            } else {
                for (int i = 0; i < header.length; i++) {
                    String h = header[i].trim();
                    if (!h.toLowerCase(Locale.ROOT).endsWith(" start")) continue;
                    String name = h.substring(0, h.length() - " start".length());
                    String n = name.toLowerCase(Locale.ROOT);
                    Integer end = col.get(n + " end");
                    Integer acc = col.containsKey(n + " id") ? col.get(n + " id") : col.get(n);
                    if (end == null || acc == null) continue;
                    Integer desc = col.containsKey(n + " short description")
                            ? col.get(n + " short description") : col.get(n + " description");
                    groups.add(new Group(name, null, acc, desc, null, i, end));
                }
            }
            if (groups.isEmpty()) {
                throw new IllegalArgumentException("domain table " + file + " has no domain columns: expected"
                        + " accession/start/end (long layout) or BioMart '<database> ID', '<database> start', '<database> end'");
            }

            String line;
            while ((line = r.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] f = line.split("\t", -1);
                for (Group g : groups) {
                    Domain d = g.domain(f);
                    if (d == null || !filter.accepts(d.database())) continue;
                    for (int c : idCols) {
                        String id = get(f, c).trim();
                        if (id.isEmpty()) continue;
                        out.computeIfAbsent(id, k -> new LinkedHashSet<>()).add(d);
                        String base = stripVersion(id);
                        if (!base.equals(id)) {
                            out.computeIfAbsent(base, k -> new LinkedHashSet<>()).add(d);
                            versions.computeIfAbsent(base, k -> new TreeSet<>()).add(id);
                        }
                    }
                }
            }
        }
        return new AnnotationTable(sortAll(out), versions);
    }

    private record Group(String name, Integer database, int accession, Integer description,
                         Integer interpro, int start, int end) {
        Domain domain(String[] f) {
            String acc = get(f, accession).trim();
            Integer s = parseInt(get(f, start));
            Integer e = parseInt(get(f, end));
            if (acc.isEmpty() || s == null || e == null || s < 1 || e < s) return null;
            String db = name != null ? name : (database == null ? "" : get(f, database).trim());
            if (db.isEmpty()) db = inferDatabase(acc);
            return new Domain("annotation", db, Domain.normalizeAccession(acc),
                    description == null ? "" : get(f, description).trim(),
                    interpro == null ? "" : get(f, interpro).trim(), s, e);
        }
    }

    // ---- InterProScan TSV ---------------------------------------------------------------------

    /** InterProScan TSV (15 columns): protein, md5, length, analysis, accession, description, start, end, ... */
    public static Map<String, List<Domain>> readInterProScan(Path file, DatabaseFilter filter) throws IOException {
        Map<String, Set<Domain>> out = new HashMap<>();
        try (BufferedReader r = open(file)) {
            String line;
            while ((line = r.readLine()) != null) {
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] f = line.split("\t", -1);
                if (f.length < 8) continue;
                String analysis = f[3].trim();
                if (!filter.accepts(analysis)) continue;
                Integer s = parseInt(f[6]);
                Integer e = parseInt(f[7]);
                if (s == null || e == null || e < s) continue;
                Domain d = new Domain("interproscan", analysis, Domain.normalizeAccession(f[4]), f[5].trim(),
                        get(f, 11).trim().equals("-") ? "" : get(f, 11).trim(), s, e);
                out.computeIfAbsent(firstWord(f[0]), k -> new LinkedHashSet<>()).add(d);
            }
        }
        return sortAll(out);
    }

    // ---- HMMER --domtblout ---------------------------------------------------------------------

    /**
     * HMMER per-domain table. hmmscan writes the HMM as the target and the protein as the query;
     * hmmsearch the reverse. The protein is recognised as the name containing '|', which every
     * Splice2Protein FASTA header does. Envelope coordinates are used.
     */
    public static Map<String, List<Domain>> readHmmerDomtbl(Path file, DatabaseFilter filter) throws IOException {
        Map<String, Set<Domain>> out = new HashMap<>();
        try (BufferedReader r = open(file)) {
            String line;
            while ((line = r.readLine()) != null) {
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] f = line.trim().split("\\s+", 23);
                if (f.length < 22) continue;
                boolean scan = !f[0].contains("|") && f[3].contains("|");
                String protein = scan ? f[3] : f[0];
                String hmmName = scan ? f[0] : f[3];
                String hmmAcc = scan ? f[1] : f[4];
                String acc = hmmAcc.equals("-") ? hmmName : hmmAcc;
                String db = inferDatabase(acc);
                if (!filter.accepts(db)) continue;
                Integer s = parseInt(f[19]);
                Integer e = parseInt(f[20]);
                if (s == null || e == null || e < s) continue;
                String desc = scan && f.length > 22 ? f[22].trim() : "";
                String name = desc.isEmpty() ? hmmName : hmmName + ": " + desc;
                out.computeIfAbsent(protein, k -> new LinkedHashSet<>())
                        .add(new Domain("hmmer", db, Domain.normalizeAccession(acc), name, "", s, e));
            }
        }
        return sortAll(out);
    }

    // ---- helpers ----------------------------------------------------------------------------------

    static String inferDatabase(String accession) {
        String a = accession == null ? "" : accession.trim().toUpperCase(Locale.ROOT);
        if (a.startsWith("PF")) return "Pfam";
        if (a.startsWith("SM")) return "SMART";
        if (a.startsWith("IPR")) return "InterPro";
        if (a.startsWith("PS")) return "PROSITE";
        if (a.startsWith("CD")) return "CDD";
        return "HMMER";
    }

    public static String stripVersion(String id) {
        if (id == null) return "";
        String x = id.trim();
        int dot = x.indexOf('.');
        return dot > 0 ? x.substring(0, dot) : x;
    }

    private static String firstWord(String s) {
        String x = s.trim();
        int sp = x.indexOf(' ');
        return sp > 0 ? x.substring(0, sp) : x;
    }

    private static Map<String, List<Domain>> sortAll(Map<String, Set<Domain>> in) {
        Map<String, List<Domain>> out = new HashMap<>();
        for (Map.Entry<String, Set<Domain>> e : in.entrySet()) {
            List<Domain> list = new ArrayList<>(e.getValue());
            list.sort(Comparator.comparingInt(Domain::start).thenComparingInt(Domain::end)
                    .thenComparing(Domain::accession));
            out.put(e.getKey(), List.copyOf(list));
        }
        return out;
    }

    private static String get(String[] f, int i) {
        return i >= 0 && i < f.length ? f[i] : "";
    }

    private static Integer parseInt(String s) {
        try {
            return Integer.parseInt(s.trim());
        } catch (Exception e) {
            return null;
        }
    }

    private static BufferedReader open(Path file) throws IOException {
        if (file.getFileName().toString().endsWith(".gz")) {
            return new BufferedReader(new InputStreamReader(
                    new GZIPInputStream(Files.newInputStream(file)), StandardCharsets.UTF_8));
        }
        return Files.newBufferedReader(file, StandardCharsets.UTF_8);
    }
}
