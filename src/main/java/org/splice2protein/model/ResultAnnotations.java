package org.splice2protein.model;

/**
 * Per-row additions to the consequence table that need more than the event and its transcript:
 * annotated isoforms that encode the reconstructed protein, and the domain-impact summary.
 * Null fields are written as empty cells.
 */
public record ResultAnnotations(
        String alternativeFormAnnotatedTranscripts,
        String domainSources,
        Integer form1Domains,
        Integer form2Domains,
        Integer domainsChanged,
        String domainChanges
) {
    public static final ResultAnnotations EMPTY = new ResultAnnotations(null, null, null, null, null, null);
}
