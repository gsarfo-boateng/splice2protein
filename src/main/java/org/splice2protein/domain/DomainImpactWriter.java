package org.splice2protein.domain;

import org.splice2protein.model.ConsequenceResult;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Locale;

/** domain_impact.tsv: one row per domain on either protein form of each consequence row. */
public final class DomainImpactWriter implements AutoCloseable {

    private final BufferedWriter w;
    private long rows;

    public DomainImpactWriter(Path outDir) throws IOException {
        w = Files.newBufferedWriter(outDir.resolve("domain_impact.tsv"));
        w.write(String.join("\t",
                "comparison", "event_type", "event_id", "gene_symbol", "transcript_id",
                "form1_name", "form2_name", "reference_form",
                "domain_form", "other_form", "other_form_predicted_nmd",
                "source", "database", "accession", "description", "interpro_accession",
                "start_aa", "end_aa", "length_aa", "residues_retained", "fraction_retained",
                "status_in_other_form", "mapped_start_aa", "mapped_end_aa", "detected_in_other_form"));
        w.newLine();
    }

    public void write(ConsequenceResult r, List<DomainImpact.Row> impact) throws IOException {
        for (DomainImpact.Row x : impact) {
            Domain d = x.domain();
            Boolean otherNmd = x.otherForm().equals(r.form1Name()) ? r.form1PredictedNmd() : r.form2PredictedNmd();
            w.write(String.join("\t",
                    s(r.comparison()), s(r.eventType()), s(r.eventId()), s(r.geneSymbol()), s(r.transcriptId()),
                    lower(r.form1Name()), lower(r.form2Name()), lower(r.referenceForm()),
                    lower(x.domainForm()), lower(x.otherForm()), s(otherNmd),
                    s(d.source()), s(d.database()), s(d.accession()), s(d.description()), s(d.interproAccession()),
                    Integer.toString(d.start()), Integer.toString(d.end()), Integer.toString(d.length()),
                    Integer.toString(x.residuesRetained()),
                    String.format(Locale.ROOT, "%.4f", x.fractionRetained()),
                    x.status(), s(x.mappedStart()), s(x.mappedEnd()), s(x.detectedInOtherForm())));
            w.newLine();
            rows++;
        }
    }

    public long rows() {
        return rows;
    }

    private static String s(Object x) {
        return x == null ? "" : x.toString().replace('\t', ' ');
    }

    private static String lower(String x) {
        return x == null ? "" : x.toLowerCase(Locale.ROOT);
    }

    @Override
    public void close() throws IOException {
        w.close();
    }
}
