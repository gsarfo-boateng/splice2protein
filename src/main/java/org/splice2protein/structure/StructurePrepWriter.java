package org.splice2protein.structure;

import org.splice2protein.Main;
import org.splice2protein.model.ConsequenceResult;
import org.splice2protein.model.TranscriptPriority;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;

/**
 * Writes structure-prediction candidates without invoking AlphaFold itself.
 * The generated FASTA can be consumed by ColabFold and the JSON files follow
 * the current AlphaFold 3 local input dialect for monomer proteins.
 */
public final class StructurePrepWriter implements AutoCloseable {
    private final Path structureDir;
    private final Path af3Dir;
    private final BufferedWriter candidates;
    private final BufferedWriter fasta;
    private final int minimumAa;
    private final int seeds;
    private final boolean includeNmd;
    private final Main.StructureFormat format;
    private long candidateCount;
    private long readyCount;

    public StructurePrepWriter(
            Path outDir,
            int minimumAa,
            int seeds,
            boolean includeNmd,
            Main.StructureFormat format
    ) throws IOException {
        this.structureDir = outDir.resolve("structure");
        this.af3Dir = structureDir.resolve("alphafold3_inputs");
        this.minimumAa = minimumAa;
        this.seeds = seeds;
        this.includeNmd = includeNmd;
        this.format = format;

        Files.createDirectories(structureDir);
        if (format == Main.StructureFormat.alphafold3 || format == Main.StructureFormat.both) {
            Files.createDirectories(af3Dir);
        }

        this.candidates = Files.newBufferedWriter(
                structureDir.resolve("structure_candidates.tsv"),
                StandardCharsets.UTF_8
        );
        this.fasta = (format == Main.StructureFormat.fasta || format == Main.StructureFormat.both)
                ? Files.newBufferedWriter(
                        structureDir.resolve("alphafold_sequences.fasta"),
                        StandardCharsets.UTF_8
                  )
                : null;

        candidates.write(String.join("\t",
                "comparison", "event_type", "event_id", "gene_id", "gene_symbol",
                "transcript_id", "form1_name", "form2_name", "form1_protein_length",
                "form2_protein_length", "protein_length_difference", "first_aa_difference",
                "predicted_consequence", "severity", "cds_completeness",
                "translation_confidence", "structure_ready", "structure_priority",
                "structure_exclusion_reason", "form1_job_name", "form2_job_name",
                "shared_prefix_aa", "shared_suffix_aa"
        ));
        candidates.newLine();
    }

    public void write(ConsequenceResult r, TranscriptPriority p) throws IOException {
        candidateCount++;

        String consequence = lower(r.predictedConsequence());
        String severity = lower(r.severity());
        String completeness = lower(p.cdsCompleteness());
        String confidence = lower(p.translationConfidence());

        String reason = exclusionReason(r, p, consequence);
        boolean ready = reason.isEmpty();
        String priority = structurePriority(consequence, ready);

        String base = jobBase(r);
        String form1Job = base + "_" + safeLower(r.form1Name());
        String form2Job = base + "_" + safeLower(r.form2Name());

        candidates.write(String.join("\t",
                clean(r.comparison()), canonicalEventType(r.eventType()), clean(r.eventId()), clean(r.geneId()),
                clean(r.geneSymbol()), clean(r.transcriptId()), lower(r.form1Name()), lower(r.form2Name()),
                value(r.form1ProteinLength()), value(r.form2ProteinLength()),
                value(r.proteinLengthDifference()), value(r.firstAaDifference()), consequence,
                severity, completeness, confidence, Boolean.toString(ready), priority,
                reason, ready ? form1Job : "", ready ? form2Job : "",
                value(sharedPrefix(r.form1Protein(), r.form2Protein())),
                value(sharedSuffix(r.form1Protein(), r.form2Protein()))
        ));
        candidates.newLine();

        if (!ready) return;
        readyCount++;

        if (format == Main.StructureFormat.fasta || format == Main.StructureFormat.both) {
            writeFasta(form1Job, r.form1Protein());
            writeFasta(form2Job, r.form2Protein());
        }

        if (format == Main.StructureFormat.alphafold3 || format == Main.StructureFormat.both) {
            writeAlphaFold3(form1Job, r.form1Protein(), description(r, r.form1Name()));
            writeAlphaFold3(form2Job, r.form2Protein(), description(r, r.form2Name()));
        }
    }

    public long candidateCount() {
        return candidateCount;
    }

    public long readyCount() {
        return readyCount;
    }

    private String exclusionReason(ConsequenceResult r, TranscriptPriority p, String consequence) {
        if (!p.cdsStartComplete() || !p.cdsEndComplete()) return "partial_cds";
        if (r.form1Protein() == null || r.form1Protein().isBlank()
                || r.form2Protein() == null || r.form2Protein().isBlank()) {
            return "protein_sequence_unavailable";
        }
        if (!Boolean.TRUE.equals(r.proteinSequenceChanged())) return "protein_sequence_unchanged";
        if ("noncoding_transcript".equals(consequence)) return "noncoding_transcript";
        if ("utr_only".equals(consequence)) return "utr_only";
        if ("no_predicted_protein_change".equals(consequence)) return "no_predicted_protein_change";
        if ("predicted_nmd".equals(consequence) && !includeNmd) return "predicted_nmd_excluded";
        if (Math.min(r.form1Protein().length(), r.form2Protein().length()) < minimumAa) {
            return "protein_shorter_than_" + minimumAa + "_aa";
        }
        return "";
    }

    /**
     * Priority for structure prediction, by how much a model of the two forms can show.
     * In-frame changes keep the protein's register, so a structure model can show what
     * part of a fold is gained, lost or swapped (high). Truncations, frameshifts and
     * extensions mostly add or remove sequence that will be predicted as disordered
     * (moderate). NMD-targeted forms (when included) and start-codon changes are low.
     */
    private static String structurePriority(String consequence, boolean ready) {
        if (!ready) return "not_ready";
        return switch (consequence) {
            case "in_frame_deletion", "in_frame_insertion", "in_frame_substitution",
                 "in_frame_sequence_change" -> "high";
            case "in_frame_premature_stop", "frameshift", "possible_stop_loss_or_extended_orf",
                 "altered_protein_sequence" -> "moderate";
            default -> "low";
        };
    }

    /** Number of identical N-terminal residues shared by the two forms. */
    static Integer sharedPrefix(String a, String b) {
        if (a == null || b == null) return null;
        int n = Math.min(a.length(), b.length());
        int i = 0;
        while (i < n && a.charAt(i) == b.charAt(i)) i++;
        return i;
    }

    /** Number of identical C-terminal residues shared by the two forms, not overlapping the prefix. */
    static Integer sharedSuffix(String a, String b) {
        if (a == null || b == null) return null;
        int prefix = sharedPrefix(a, b);
        int limit = Math.min(a.length(), b.length()) - prefix;
        int j = 0;
        while (j < limit && a.charAt(a.length() - 1 - j) == b.charAt(b.length() - 1 - j)) j++;
        return j;
    }

    private void writeFasta(String jobName, String protein) throws IOException {
        if (fasta == null) return;
        fasta.write(">" + jobName);
        fasta.newLine();
        fasta.write(protein);
        fasta.newLine();
    }

    private void writeAlphaFold3(String jobName, String protein, String description) throws IOException {
        Path json = af3Dir.resolve(jobName + ".json");
        String content = "{\n"
                + "  \"name\": \"" + jsonEscape(jobName) + "\",\n"
                + "  \"modelSeeds\": " + seedList() + ",\n"
                + "  \"sequences\": [\n"
                + "    {\"protein\": {\"id\": \"A\", \"sequence\": \""
                + jsonEscape(protein) + "\", \"description\": \""
                + jsonEscape(description) + "\"}}\n"
                + "  ],\n"
                + "  \"dialect\": \"alphafold3\",\n"
                + "  \"version\": 4\n"
                + "}\n";
        Files.writeString(json, content, StandardCharsets.UTF_8);
    }

    private String seedList() {
        StringBuilder sb = new StringBuilder("[");
        for (int i = 1; i <= seeds; i++) {
            if (i > 1) sb.append(", ");
            sb.append(i);
        }
        return sb.append(']').toString();
    }

    private static String description(ConsequenceResult r, String form) {
        return "splice2protein " + lower(r.eventType()) + " event " + r.eventId()
                + "; gene=" + clean(r.geneSymbol())
                + "; transcript=" + clean(r.transcriptId())
                + "; form=" + lower(form)
                + "; consequence=" + lower(r.predictedConsequence());
    }

    private static String jobBase(ConsequenceResult r) {
        return safeLower(String.join("_",
                "s2p", r.comparison(), r.eventType(), r.eventId(), r.geneSymbol(), r.transcriptId()
        ));
    }

    private static String safeLower(String value) {
        if (value == null) return "";
        String x = value.toLowerCase(Locale.ROOT).replaceAll("[^a-z0-9_.-]+", "_");
        x = x.replaceAll("_+", "_").replaceAll("^_+|_+$", "");
        return x.isBlank() ? "s2p" : x;
    }

    private static String clean(String value) {
        if (value == null) return "";
        return value.replace('\t', ' ').replace('\n', ' ').replace('\r', ' ');
    }

    private static String lower(String value) {
        return value == null ? "" : value.toLowerCase(Locale.ROOT);
    }

    private static String canonicalEventType(String value) {
        if (value == null) return "";
        String eventType = value.trim().toUpperCase(Locale.ROOT);
        return switch (eventType) {
            case "SE", "MXE", "RI", "A3SS", "A5SS" -> eventType;
            case "MX" -> "MXE";
            case "A3" -> "A3SS";
            case "A5" -> "A5SS";
            default -> eventType;
        };
    }

    private static String value(Object x) {
        return x == null ? "" : x.toString();
    }

    private static String jsonEscape(String s) {
        if (s == null) return "";
        return s.replace("\\", "\\\\")
                .replace("\"", "\\\"")
                .replace("\n", "\\n")
                .replace("\r", "\\r")
                .replace("\t", "\\t");
    }

    @Override
    public void close() throws IOException {
        candidates.close();
        if (fasta != null) fasta.close();
    }
}
