package org.splice2protein.model;

public record TranscriptPriority(
        String comparison,
        String eventType,
        String eventId,
        String geneId,
        String geneSymbol,
        String transcriptId,
        String transcriptType,
        int rank,
        boolean selected,
        String priorityMode,
        ExpressionMetrics expression,
        boolean proteinCoding,
        boolean maneSelect,
        boolean manePlusClinical,
        boolean apprisPrincipal,
        boolean ensemblCanonical,
        boolean gencodeBasic
) {
    public String priorityReason() {
        StringBuilder sb = new StringBuilder();

        if (expression.available()) {
            sb.append("expression_tier=").append(expression.tier())
              .append(";max_group_mean_TPM=")
              .append(String.format(java.util.Locale.ROOT, "%.4f", expression.maxGroupMeanTpm()))
              .append(";replicate_support=")
              .append(expression.maxReplicatesAtThreshold())
              .append("/")
              .append(Math.max(expression.group1Replicates(), expression.group2Replicates()));
        } else {
            sb.append("expression=not_available");
        }

        if (proteinCoding) sb.append(";protein_coding");
        if (maneSelect) sb.append(";MANE_Select");
        if (manePlusClinical) sb.append(";MANE_Plus_Clinical");
        if (apprisPrincipal) sb.append(";APPRIS_principal");
        if (ensemblCanonical) sb.append(";Ensembl_canonical");
        if (gencodeBasic) sb.append(";GENCODE_basic");

        return sb.toString();
    }
}
