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
        boolean gencodeBasic,
        boolean cdsStartComplete,
        boolean cdsEndComplete,
        String cdsCompleteness,
        String translationConfidence,
        boolean nmdAssessable,
        Integer transcriptSupportLevel,
        String proteinId,
        Integer firstCdsPhase,
        boolean cdsPhaseChainConsistent,
        Boolean flanksMatch
) {
    public String priorityReason() {
        StringBuilder sb = new StringBuilder();

        if (expression.available()) {
            sb.append("expression_tier=").append(expression.tier())
              .append(";max_group_mean_tpm=")
              .append(String.format(java.util.Locale.ROOT, "%.4f", expression.maxGroupMeanTpm()))
              .append(";replicate_support=")
              .append(expression.maxReplicatesAtThreshold())
              .append("/")
              .append(Math.max(expression.group1Replicates(), expression.group2Replicates()));
        } else {
            sb.append("expression=not_available");
        }

        if (proteinCoding) sb.append(";protein_coding");
        sb.append(";cds_completeness=").append(cdsCompleteness);
        sb.append(";translation_confidence=").append(translationConfidence);
        if (transcriptSupportLevel != null) {
            sb.append(";tsl=").append(transcriptSupportLevel);
        }
        if (firstCdsPhase != null) {
            sb.append(";first_cds_phase=").append(firstCdsPhase);
        }
        if (!cdsPhaseChainConsistent) {
            sb.append(";cds_phase_chain_inconsistent");
        }
        if (proteinId != null && !proteinId.isBlank()) {
            sb.append(";protein_id=").append(proteinId);
        }
        if (Boolean.TRUE.equals(flanksMatch)) sb.append(";flanks_match");
        if (Boolean.FALSE.equals(flanksMatch)) sb.append(";flanks_differ");
        if (maneSelect) sb.append(";mane_select");
        if (manePlusClinical) sb.append(";mane_plus_clinical");
        if (apprisPrincipal) sb.append(";appris_principal");
        if (ensemblCanonical) sb.append(";ensembl_canonical");
        if (gencodeBasic) sb.append(";gencode_basic");

        return sb.toString();
    }
}
