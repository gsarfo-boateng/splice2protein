package org.splice2protein.model;

import java.util.Map;

/**
 * Splice2Protein canonical event populated from the generic TSV adapter.
 */
public record GenericSpliceEvent(
        String comparison,
        String eventType,
        String id,
        String geneId,
        String geneSymbol,
        String chr,
        char strand,
        double fdr,
        double dpsi,
        Map<String,String> fields
) implements SpliceEvent {}
