package org.splice2protein.io;

import org.splice2protein.expression.SampleSheetEntry;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

public class SampleSheetParser {

    public static List<SampleSheetEntry> read(Path sampleSheet, Path salmonDir) throws IOException {
        List<SampleSheetEntry> out = new ArrayList<>();
        Path baseDir = sampleSheet.toAbsolutePath().getParent();

        try (BufferedReader br = Files.newBufferedReader(sampleSheet)) {
            String headerLine = br.readLine();
            if (headerLine == null) {
                throw new IllegalArgumentException("Sample sheet is empty: " + sampleSheet);
            }

            String[] header = headerLine.split("\t", -1);
            Map<String,Integer> index = new HashMap<>();
            for (int i = 0; i < header.length; i++) {
                index.put(IdentifierNormalizer.clean(header[i]).toLowerCase(Locale.ROOT), i);
            }

            int comparisonCol = requireColumn(index, "comparison");
            int groupCol = requireColumn(index, "group");
            int sampleCol = requireColumn(index, "sample");
            Integer quantCol = optionalColumn(index, "quant_sf", "quant_file", "quant_path");

            if (quantCol == null && salmonDir == null) {
                throw new IllegalArgumentException(
                        "Sample sheet must contain quant_sf/quant_file/quant_path, " +
                        "or --salmon-dir must be supplied."
                );
            }

            String line;
            int lineNo = 1;
            while ((line = br.readLine()) != null) {
                lineNo++;
                if (line.isBlank() || line.startsWith("#")) continue;

                String[] f = line.split("\t", -1);
                String comparison = field(f, comparisonCol);
                String group = normalizeGroup(field(f, groupCol));
                String sample = field(f, sampleCol);

                if (comparison.isBlank() || sample.isBlank()) {
                    throw new IllegalArgumentException(
                            "Missing comparison or sample at sample-sheet line " + lineNo
                    );
                }

                Path quantSf;
                String q = quantCol == null ? "" : field(f, quantCol);

                if (!q.isBlank()) {
                    Path p = Path.of(q);
                    quantSf = p.isAbsolute() ? p : baseDir.resolve(p).normalize();
                } else {
                    if (salmonDir == null) {
                        throw new IllegalArgumentException(
                                "Missing quant_sf for sample " + sample
                                + " and --salmon-dir was not supplied."
                        );
                    }
                    quantSf = salmonDir.resolve(sample).resolve("quant.sf").normalize();
                }

                if (!Files.isRegularFile(quantSf)) {
                    throw new IllegalArgumentException(
                            "Salmon quant.sf not found for sample " + sample + ": " + quantSf
                    );
                }

                out.add(new SampleSheetEntry(comparison, group, sample, quantSf));
            }
        }

        if (out.isEmpty()) {
            throw new IllegalArgumentException("No sample rows found in sample sheet: " + sampleSheet);
        }

        Set<String> unique = new HashSet<>();
        for (SampleSheetEntry e : out) {
            String key = e.comparison() + "\t" + e.group() + "\t" + e.sample();
            if (!unique.add(key)) {
                throw new IllegalArgumentException(
                        "Duplicate sample-sheet row for comparison/group/sample: " + key
                );
            }
        }

        return out;
    }

    private static int requireColumn(Map<String,Integer> index, String name) {
        Integer x = index.get(name);
        if (x == null) throw new IllegalArgumentException("Missing sample-sheet column: " + name);
        return x;
    }

    private static Integer optionalColumn(Map<String,Integer> index, String... names) {
        for (String name : names) {
            Integer x = index.get(name);
            if (x != null) return x;
        }
        return null;
    }

    private static String field(String[] f, int i) {
        return i < f.length ? Objects.toString(IdentifierNormalizer.clean(f[i]), "") : "";
    }

    private static String normalizeGroup(String group) {
        String x = group.trim().toLowerCase(Locale.ROOT);
        return switch (x) {
            case "group1", "1", "a", "condition1" -> "group1";
            case "group2", "2", "b", "condition2" -> "group2";
            default -> throw new IllegalArgumentException(
                    "Invalid sample-sheet group '" + group + "'. Use group1 or group2."
            );
        };
    }
}
