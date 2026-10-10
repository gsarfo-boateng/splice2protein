package org.splice2protein.io;

import org.splice2protein.model.GenomicInterval;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.RandomAccessFile;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

public final class FastaReference implements AutoCloseable {

    private final RandomAccessFile fasta;
    private final Map<String, FaiEntry> index;

    public FastaReference(Path fastaPath) throws IOException {
        Path faiPath = Path.of(fastaPath.toString() + ".fai");

        if (!Files.isRegularFile(fastaPath)) {
            throw new IllegalArgumentException("Reference FASTA does not exist: " + fastaPath);
        }

        if (!Files.isRegularFile(faiPath)) {
            throw new IllegalArgumentException(
                    "FASTA index not found: " + faiPath + System.lineSeparator()
                            + "Create it with 'samtools faidx <reference.fa>' or provide a matching .fai file."
            );
        }

        this.index = readIndex(faiPath);
        this.fasta = new RandomAccessFile(fastaPath.toFile(), "r");
    }

    public String splicedSequence(List<GenomicInterval> exons, char strand) {
        StringBuilder sequence = new StringBuilder();

        for (GenomicInterval exon : exons) {
            String exonSequence = subsequence(
                    exon.chr(),
                    exon.start(),
                    exon.end()
            );

            if (strand == '-') {
                exonSequence = reverseComplement(exonSequence);
            }

            sequence.append(exonSequence);
        }

        return sequence.toString();
    }

    public String subsequence(String contig, int start, int end) {
        if (start < 1 || end < start) {
            throw new IllegalArgumentException(
                    "Invalid genomic interval: " + contig + ":" + start + "-" + end
            );
        }

        FaiEntry entry = index.get(contig);
        if (entry == null) {
            throw new IllegalArgumentException(
                    "Contig '" + contig + "' is not present in the FASTA index"
            );
        }

        if (end > entry.length) {
            throw new IllegalArgumentException(
                    "Interval extends past contig length: "
                            + contig + ":" + start + "-" + end
                            + " (length=" + entry.length + ")"
            );
        }

        int basesToRead = end - start + 1;
        StringBuilder out = new StringBuilder(basesToRead);

        try {
            long zeroBased = start - 1L;
            int remaining = basesToRead;

            while (remaining > 0) {
                long lineNumber = zeroBased / entry.basesPerLine;
                int withinLine = (int) (zeroBased % entry.basesPerLine);
                int available = entry.basesPerLine - withinLine;
                int take = Math.min(available, remaining);

                long filePosition = entry.offset
                        + lineNumber * entry.bytesPerLine
                        + withinLine;

                fasta.seek(filePosition);

                byte[] buffer = new byte[take];
                fasta.readFully(buffer);
                out.append(new String(buffer, StandardCharsets.US_ASCII));

                zeroBased += take;
                remaining -= take;
            }
        } catch (IOException e) {
            throw new IllegalStateException(
                    "Failed to read " + contig + ":" + start + "-" + end,
                    e
            );
        }

        return out.toString().toUpperCase();
    }

    public static String reverseComplement(String sequence) {
        StringBuilder out = new StringBuilder(sequence.length());

        for (int i = sequence.length() - 1; i >= 0; i--) {
            out.append(complement(sequence.charAt(i)));
        }

        return out.toString();
    }

    private static char complement(char base) {
        return switch (Character.toUpperCase(base)) {
            case 'A' -> 'T';
            case 'T', 'U' -> 'A';
            case 'G' -> 'C';
            case 'C' -> 'G';
            case 'R' -> 'Y';
            case 'Y' -> 'R';
            case 'S' -> 'S';
            case 'W' -> 'W';
            case 'K' -> 'M';
            case 'M' -> 'K';
            case 'B' -> 'V';
            case 'D' -> 'H';
            case 'H' -> 'D';
            case 'V' -> 'B';
            default -> 'N';
        };
    }

    private static Map<String, FaiEntry> readIndex(Path faiPath) throws IOException {
        Map<String, FaiEntry> entries = new HashMap<>();

        try (BufferedReader reader = Files.newBufferedReader(faiPath)) {
            String line;

            while ((line = reader.readLine()) != null) {
                if (line.isBlank()) continue;

                String[] fields = line.split("\t");
                if (fields.length < 5) {
                    throw new IllegalArgumentException(
                            "Malformed FASTA index line: " + line
                    );
                }

                String name = fields[0];
                long length = Long.parseLong(fields[1]);
                long offset = Long.parseLong(fields[2]);
                int basesPerLine = Integer.parseInt(fields[3]);
                int bytesPerLine = Integer.parseInt(fields[4]);

                entries.put(
                        name,
                        new FaiEntry(
                                length,
                                offset,
                                basesPerLine,
                                bytesPerLine
                        )
                );
            }
        }

        if (entries.isEmpty()) {
            throw new IllegalArgumentException("FASTA index is empty: " + faiPath);
        }

        return entries;
    }

    @Override
    public void close() throws IOException {
        fasta.close();
    }

    private record FaiEntry(
            long length,
            long offset,
            int basesPerLine,
            int bytesPerLine
    ) {
    }
}
