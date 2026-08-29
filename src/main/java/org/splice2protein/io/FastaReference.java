package org.splice2protein.io;

import htsjdk.samtools.reference.ReferenceSequence;
import htsjdk.samtools.reference.ReferenceSequenceFile;
import htsjdk.samtools.reference.ReferenceSequenceFileFactory;
import org.splice2protein.model.GenomicInterval;

import java.nio.file.Path;
import java.util.List;

public class FastaReference implements AutoCloseable {
    private final ReferenceSequenceFile fasta;

    public FastaReference(Path fastaPath) {
        this.fasta = ReferenceSequenceFileFactory.getReferenceSequenceFile(fastaPath);
    }

    public String splicedSequence(List<GenomicInterval> exons, char strand) {
        StringBuilder sb = new StringBuilder();

        for (GenomicInterval exon : exons) {
            ReferenceSequence seq = fasta.getSubsequenceAt(
                    exon.chr(),
                    exon.start(),
                    exon.end()
            );
            String s = new String(seq.getBases()).toUpperCase();

            if (strand == '-') s = reverseComplement(s);
            sb.append(s);
        }

        return sb.toString();
    }

    public static String reverseComplement(String s) {
        StringBuilder out = new StringBuilder(s.length());
        for (int i = s.length() - 1; i >= 0; i--) {
            out.append(complement(s.charAt(i)));
        }
        return out.toString();
    }

    private static char complement(char b) {
        return switch (Character.toUpperCase(b)) {
            case 'A' -> 'T';
            case 'T' -> 'A';
            case 'G' -> 'C';
            case 'C' -> 'G';
            case 'N' -> 'N';
            default -> 'N';
        };
    }

    @Override
    public void close() throws Exception {
        fasta.close();
    }
}
