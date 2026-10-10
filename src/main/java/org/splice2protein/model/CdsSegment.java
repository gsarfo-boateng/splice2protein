package org.splice2protein.model;

public record CdsSegment(
        GenomicInterval interval,
        Integer phase
) {
    public CdsSegment {
        if (interval == null) {
            throw new IllegalArgumentException("CDS interval cannot be null");
        }
        if (phase != null && (phase < 0 || phase > 2)) {
            throw new IllegalArgumentException("CDS phase must be 0, 1, 2, or null");
        }
    }

    public int width() {
        return interval.width();
    }
}
