package org.splice2protein.model;

import java.util.Map;

/**
 * Canonical alternative-splicing event used internally by Splice2Protein.
 *
 * Input adapters translate caller-specific event tables into this interface.
 * Event-specific coordinates are exposed through the fields() map so the
 * reconstruction layer can remain independent of the upstream caller.
 */
public interface SpliceEvent {

    String comparison();

    String eventType();

    String id();

    String geneId();

    String geneSymbol();

    String chr();

    char strand();

    double fdr();

    double dpsi();

    Map<String,String> fields();

    default String get(String key) {
        return fields().get(key);
    }

    default int getInt(String key) {
        String v = fields().get(key);
        if (v == null || v.isBlank()) {
            throw new IllegalArgumentException(
                    "Missing integer field " + key + " for event " + id()
            );
        }
        return Integer.parseInt(v);
    }
}
