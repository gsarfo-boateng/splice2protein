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

    /**
     * Expression-supported means that one and the same group meets both criteria:
     * mean TPM >= minimumTpm and at least minimumReplicates replicates at >= minimumTpm.
     */
    public boolean supported() {
        if (!available) return false;
        boolean g1 = group1MeanTpm >= minimumTpm && group1ReplicatesAtThreshold >= minimumReplicates;
        boolean g2 = group2MeanTpm >= minimumTpm && group2ReplicatesAtThreshold >= minimumReplicates;
        return g1 || g2;
    }

    /**
     * Expression tier relative to --min-tpm (t): high >= 10t, moderate >= t, low >= 0.1t,
     * very_low > 0. With the default t = 1 TPM this is 10 / 1 / 0.1 TPM.
     */
    public String tier() {
        if (!available) return "not_available";
        double x = maxGroupMeanTpm();
        double t = minimumTpm > 0 ? minimumTpm : 1.0;
        if (x >= 10.0 * t) return "high";
        if (x >= t) return "moderate";
        if (x >= 0.1 * t) return "low";
        if (x > 0.0) return "very_low";
        return "not_detected";
    }

    public int tierRank() {
        return switch (tier()) {
            case "high" -> 4;
            case "moderate" -> 3;
            case "low" -> 2;
            case "very_low" -> 1;
            default -> 0;
        };
    }
}
