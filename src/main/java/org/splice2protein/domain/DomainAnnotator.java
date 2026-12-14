package org.splice2protein.domain;

import org.splice2protein.model.ConsequenceResult;
import org.splice2protein.model.TranscriptModel;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

/**
 * Chooses the domain matches for each protein form of a consequence row and assesses the event's
 * effect on them.
 *
 * <p>For each form, matches computed on that exact sequence (InterProScan or HMMER run on
 * predicted_proteins.fasta) are used when supplied. Otherwise the annotation table is used: for
 * the reference form, the annotated transcript's own protein; for the other form, the protein of
 * an annotated transcript of the same gene with the identical sequence, if there is one. A form
 * with neither is left unannotated, so its gains cannot be assessed.</p>
 */
public final class DomainAnnotator {

    public record Assessment(
            List<DomainImpact.Row> rows,
            String sources,
            Integer form1Domains,
            Integer form2Domains,
            int changed,
            String summary
    ) {
    }

    private final DomainSources.AnnotationTable annotation;
    private final Map<String, List<Domain>> predicted;
    private final String predictedSource;
    private long predictedLookups;
    private long predictedHits;
    private long versionMismatches;

    private DomainAnnotator(DomainSources.AnnotationTable annotation, Map<String, List<Domain>> predicted,
                            String predictedSource) {
        this.annotation = annotation;
        this.predicted = predicted;
        this.predictedSource = predictedSource;
    }

    /** @return null when no domain source was given */
    public static DomainAnnotator load(Path annotationTable, Path interproTsv, Path hmmerDomtbl,
                                       DomainSources.DatabaseFilter filter) throws IOException {
        if (annotationTable == null && interproTsv == null && hmmerDomtbl == null) return null;
        DomainSources.AnnotationTable ann = annotationTable == null ? null
                : DomainSources.readAnnotationTable(annotationTable, filter);
        Map<String, List<Domain>> pred = null;
        List<String> names = new ArrayList<>();
        if (interproTsv != null) {
            pred = new HashMap<>(DomainSources.readInterProScan(interproTsv, filter));
            names.add("interproscan");
        }
        if (hmmerDomtbl != null) {
            Map<String, List<Domain>> h = DomainSources.readHmmerDomtbl(hmmerDomtbl, filter);
            if (pred == null) {
                pred = new HashMap<>(h);
            } else {
                for (Map.Entry<String, List<Domain>> e : h.entrySet()) {
                    List<Domain> merged = new ArrayList<>(pred.getOrDefault(e.getKey(), List.of()));
                    merged.addAll(e.getValue());
                    merged.sort(Comparator.comparingInt(Domain::start).thenComparingInt(Domain::end));
                    pred.put(e.getKey(), List.copyOf(merged));
                }
            }
            names.add("hmmer");
        }
        System.err.println("domain database filter: " + filter.describe());
        if (ann != null) System.err.println("annotated proteins with domains: " + ann.proteins());
        if (pred != null) System.err.println("predicted proteins with domain matches: " + pred.size());
        return new DomainAnnotator(ann, pred, String.join("+", names));
    }

    /**
     * @param altMatches annotated transcripts whose protein equals the non-reference form
     * @param fastaId1   FASTA header of form 1 in predicted_proteins.fasta
     */
    public Assessment assess(ConsequenceResult r, TranscriptModel tx, List<String> altMatches,
                             String fastaId1, String fastaId2) {
        String p1 = r.form1Protein();
        String p2 = r.form2Protein();
        if (p1 == null || p1.isEmpty() || p2 == null || p2.isEmpty()) {
            return new Assessment(List.of(), "not_assessable", null, null, 0, "");
        }
        String ref = r.referenceForm();
        Pick d1 = pick(r.form1Name(), fastaId1, ref, tx, altMatches);
        Pick d2 = pick(r.form2Name(), fastaId2, ref, tx, altMatches);
        List<DomainImpact.Row> rows = DomainImpact.assess(p1, p2, d1.domains, d2.domains, r.form1Name(), r.form2Name());
        int changed = (int) rows.stream().filter(DomainImpact::changed).count();
        String sources = r.form1Name() + "=" + d1.source + ";" + r.form2Name() + "=" + d2.source;
        return new Assessment(rows, sources,
                d1.domains == null ? null : d1.domains.size(),
                d2.domains == null ? null : d2.domains.size(),
                changed, DomainImpact.summary(rows));
    }

    private record Pick(List<Domain> domains, String source) {
    }

    private Pick pick(String form, String fastaId, String referenceForm, TranscriptModel tx, List<String> altMatches) {
        if (predicted != null) {
            predictedLookups++;
            List<Domain> hits = predicted.get(fastaId);
            if (hits != null) predictedHits++;
            return new Pick(hits == null ? List.of() : hits, predictedSource);
        }
        if (annotation == null) return new Pick(null, "none");
        if (form.equals(referenceForm)) {
            if (!tx.cdsStartComplete()) return new Pick(null, "none:partial_cds");
            List<Domain> d = annotated(tx.transcriptId, tx.proteinId);
            return d == null ? new Pick(null, "none:version_mismatch") : new Pick(d, "annotation");
        }
        if (referenceForm != null && altMatches != null && !altMatches.isEmpty()) {
            for (String id : altMatches) {
                List<Domain> d = annotated(id, null);
                if (d != null) return new Pick(d, "annotated_isoform:" + id);
            }
            return new Pick(null, "none:version_mismatch");
        }
        return new Pick(null, "none");
    }

    /** Marker list: the table has this transcript or protein, but at another version. */
    private static final List<Domain> VERSION_MISMATCH = List.of();

    /**
     * Domains of an annotated transcript: by the ID as written, else by the ID without its
     * version. When both the GTF and the table give a version and they differ, the protein may
     * differ too, so its coordinates are not used.
     */
    private List<Domain> lookup(String id) {
        if (id == null || id.isBlank()) return null;
        List<Domain> d = annotation.byId().get(id);
        if (d != null) return d;
        String base = DomainSources.stripVersion(id);
        if (!base.equals(id) && annotation.versions().containsKey(base)) return VERSION_MISMATCH;
        return annotation.byId().get(base);
    }

    private List<Domain> annotated(String transcriptId, String proteinId) {
        List<Domain> d = lookup(transcriptId);
        if (d == null) d = lookup(proteinId);
        if (d == VERSION_MISMATCH) {
            versionMismatches++;
            return null;
        }
        return d == null ? List.of() : d;
    }

    /** Warns when predicted matches were given but none belong to this run's proteins. */
    public void report() {
        if (versionMismatches > 0) {
            System.err.println("warning: " + versionMismatches + " protein form(s) not annotated because the domain table"
                    + " lists their transcript at another version; use the Ensembl release that matches the GTF");
        }
        if (predicted == null) return;
        System.err.println("predicted proteins with domain matches in this run: " + predictedHits
                + " of " + predictedLookups + " protein forms");
        if (predictedLookups > 0 && predictedHits == 0 && !predicted.isEmpty()) {
            System.err.println("warning: no domain match belongs to a protein of this run; run InterProScan or HMMER on"
                    + " this run's predicted_proteins.fasta and keep its FASTA headers unchanged");
        }
    }
}
