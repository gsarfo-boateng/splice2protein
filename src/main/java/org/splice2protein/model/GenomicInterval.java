package org.splice2protein.model;

public record GenomicInterval(
        String chr,
        int start,
        int end,
        char strand
) {
    public GenomicInterval {
        if (start < 1) throw new IllegalArgumentException("start must be >= 1");
        if (end < start) throw new IllegalArgumentException("end < start");
        if (strand != '+' && strand != '-' && strand != '.') {
            throw new IllegalArgumentException("Invalid strand: " + strand);
        }
    }

    public int width() {
        return end - start + 1;
    }

    public boolean overlaps(GenomicInterval other, boolean strandAware) {
        if (!chr.equals(other.chr)) return false;
        if (strandAware && strand != '.' && other.strand != '.' && strand != other.strand) return false;
        return start <= other.end && other.start <= end;
    }

    public boolean sameCoordinates(GenomicInterval other) {
        return chr.equals(other.chr)
                && start == other.start
                && end == other.end
                && strand == other.strand;
    }
}
