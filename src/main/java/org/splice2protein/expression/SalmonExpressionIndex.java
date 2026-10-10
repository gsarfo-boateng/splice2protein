package org.splice2protein.expression;

import org.splice2protein.io.IdentifierNormalizer;
import org.splice2protein.model.ExpressionMetrics;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.util.*;

public class SalmonExpressionIndex {
    private final Map<String,List<SampleSheetEntry>> byComparison = new HashMap<>();
    private final double minimumTpm;
    private final int minimumReplicates;

    private String loadedComparison;
    private Map<String,ExpressionMetrics> loadedMetrics = Map.of();

    public SalmonExpressionIndex(
            List<SampleSheetEntry> entries,
            double minimumTpm,
            int minimumReplicates
    ) {
        this.minimumTpm = minimumTpm;
        this.minimumReplicates = minimumReplicates;

        for (SampleSheetEntry e : entries) {
            byComparison.computeIfAbsent(e.comparison(), k -> new ArrayList<>()).add(e);
        }
    }

    public boolean hasComparison(String comparison) {
        return byComparison.containsKey(comparison);
    }

    public Set<String> comparisons() {
        return Collections.unmodifiableSet(byComparison.keySet());
    }

    public ExpressionMetrics metrics(String comparison, String transcriptId) throws IOException {
        if (!Objects.equals(loadedComparison, comparison)) {
            loadComparison(comparison);
        }

        String key = IdentifierNormalizer.transcriptKey(transcriptId);
        return loadedMetrics.getOrDefault(
                key,
                ExpressionMetrics.unavailable(minimumTpm, minimumReplicates)
        );
    }

    private void loadComparison(String comparison) throws IOException {
        List<SampleSheetEntry> entries = byComparison.get(comparison);

        if (entries == null || entries.isEmpty()) {
            loadedComparison = comparison;
            loadedMetrics = Map.of();
            return;
        }

        int nGroup1 = (int) entries.stream().filter(e -> e.group().equals("group1")).count();
        int nGroup2 = (int) entries.stream().filter(e -> e.group().equals("group2")).count();

        if (nGroup1 == 0 || nGroup2 == 0) {
            throw new IllegalArgumentException(
                    "Comparison " + comparison + " must contain at least one group1 and one group2 sample."
            );
        }

        Map<String,Accumulator> accumulators = new HashMap<>();

        for (SampleSheetEntry entry : entries) {
            readQuant(entry, accumulators);
        }

        Map<String,ExpressionMetrics> metrics = new HashMap<>(accumulators.size());

        for (Map.Entry<String,Accumulator> x : accumulators.entrySet()) {
            Accumulator a = x.getValue();
            metrics.put(
                    x.getKey(),
                    new ExpressionMetrics(
                            true,
                            a.group1Sum / nGroup1,
                            a.group2Sum / nGroup2,
                            a.group1AtThreshold,
                            a.group2AtThreshold,
                            nGroup1,
                            nGroup2,
                            minimumTpm,
                            minimumReplicates
                    )
            );
        }

        loadedComparison = comparison;
        loadedMetrics = metrics;

        System.err.println(
                "Loaded Salmon expression: " + comparison
                + " | group1_samples=" + nGroup1
                + " | group2_samples=" + nGroup2
                + " | transcripts=" + metrics.size()
        );
    }

    private void readQuant(
            SampleSheetEntry entry,
            Map<String,Accumulator> accumulators
    ) throws IOException {
        try (BufferedReader br = Files.newBufferedReader(entry.quantSf())) {
            String headerLine = br.readLine();
            if (headerLine == null) {
                throw new IllegalArgumentException("Empty Salmon quant file: " + entry.quantSf());
            }

            String[] header = headerLine.split("\t", -1);
            int nameCol = indexOf(header, "Name");
            int tpmCol = indexOf(header, "TPM");

            if (nameCol < 0 || tpmCol < 0) {
                throw new IllegalArgumentException(
                        "Salmon quant file lacks Name/TPM columns: " + entry.quantSf()
                );
            }

            String line;
            while ((line = br.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] f = line.split("\t", -1);
                if (nameCol >= f.length || tpmCol >= f.length) continue;

                String tx = IdentifierNormalizer.transcriptKey(f[nameCol]);
                if (tx == null || tx.isBlank()) continue;

                double tpm;
                try {
                    tpm = Double.parseDouble(f[tpmCol]);
                } catch (NumberFormatException e) {
                    continue;
                }

                Accumulator a = accumulators.computeIfAbsent(tx, k -> new Accumulator());

                if (entry.group().equals("group1")) {
                    a.group1Sum += tpm;
                    if (tpm >= minimumTpm) a.group1AtThreshold++;
                } else {
                    a.group2Sum += tpm;
                    if (tpm >= minimumTpm) a.group2AtThreshold++;
                }
            }
        }
    }

    private static int indexOf(String[] header, String wanted) {
        for (int i = 0; i < header.length; i++) {
            if (wanted.equalsIgnoreCase(IdentifierNormalizer.clean(header[i]))) return i;
        }
        return -1;
    }

    private static class Accumulator {
        double group1Sum;
        double group2Sum;
        int group1AtThreshold;
        int group2AtThreshold;
    }
}
