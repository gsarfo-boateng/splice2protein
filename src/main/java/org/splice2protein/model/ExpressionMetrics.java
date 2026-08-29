package org.splice2protein.model;

public record ExpressionMetrics(
        boolean available,
        double group1MeanTpm,
        double group2MeanTpm,
        int group1ReplicatesAtThreshold,
        int group2ReplicatesAtThreshold,
        int group1Replicates,
        int group2Replicates,
        double minimumTpm,
        int minimumReplicates
) {
    public static ExpressionMetrics unavailable(double minimumTpm, int minimumReplicates) {
        return new ExpressionMetrics(
                false, 0.0, 0.0, 0, 0, 0, 0,
                minimumTpm, minimumReplicates
        );
    }

    public double maxGroupMeanTpm() {
        return Math.max(group1MeanTpm, group2MeanTpm);
    }

    public int maxReplicatesAtThreshold() {
        return Math.max(group1ReplicatesAtThreshold, group2ReplicatesAtThreshold);
    }

    public boolean supported() {
        return available
                && maxGroupMeanTpm() >= minimumTpm
                && maxReplicatesAtThreshold() >= minimumReplicates;
    }

    public String tier() {
        if (!available) return "NOT_AVAILABLE";
        double x = maxGroupMeanTpm();
        if (x >= 10.0) return "HIGH";
        if (x >= 1.0) return "MODERATE";
        if (x >= 0.1) return "LOW";
        if (x > 0.0) return "VERY_LOW";
        return "NOT_DETECTED";
    }

    public int tierRank() {
        return switch (tier()) {
            case "HIGH" -> 4;
            case "MODERATE" -> 3;
            case "LOW" -> 2;
            case "VERY_LOW" -> 1;
            default -> 0;
        };
    }
}
