package org.splice2protein.model;

import java.util.Map;

public record RmatsEvent(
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
) implements SpliceEvent {
    public String get(String key) {
        return fields.get(key);
    }

    public int getInt(String key) {
        String v = fields.get(key);
        if (v == null || v.isBlank()) {
            throw new IllegalArgumentException("Missing integer field " + key + " for event " + id);
        }
        return Integer.parseInt(v);
    }
}
