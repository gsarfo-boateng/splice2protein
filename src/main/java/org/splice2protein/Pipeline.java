package org.splice2protein;

import org.splice2protein.domain.AnnotatedIsoforms;
import org.splice2protein.domain.DomainAnnotator;
import org.splice2protein.domain.DomainImpactWriter;
import org.splice2protein.domain.DomainSources;
import org.splice2protein.expression.SalmonExpressionIndex;
import org.splice2protein.expression.SampleSheetEntry;
import org.splice2protein.io.*;
import org.splice2protein.input.*;
import org.splice2protein.model.*;
import org.splice2protein.pipeline.*;
import org.splice2protein.priority.TranscriptPrioritizer;
import org.splice2protein.priority.TranscriptPrioritizer.RankedTranscript;
import org.splice2protein.structure.StructurePrepWriter;

import java.nio.file.*;
import java.util.*;

public class Pipeline {

    private final Path gtf;
    private final Path fastaPath;
    private final Path inputPath;
    private final Path outDir;
    private final double fdrCutoff;
    private final double dpsiCutoff;
    private final Path interpro;
    private final Main.InputFormat format;
    private final Main.CountMode countMode;
    private final Main.TranscriptPriorityMode transcriptPriorityMode;
    private final Path sampleSheet;
    private final Path salmonDir;
    private final double minimumTpm;
    private final int minimumReplicates;
    private final boolean structurePrep;
    private final Main.StructureFormat structureFormat;
    private final int structureMinAa;
    private final int structureSeeds;
    private final boolean structureIncludeNmd;
    private final String comparisonName;
    private final Main.SuppaPvalueMode suppaPvalueMode;
    private final Path domainTable;
    private final Path hmmerDomtbl;
    private final String domainDatabases;

    public Pipeline(
            Path gtf,
            Path fastaPath,
            Path inputPath,
            Path outDir,
            double fdrCutoff,
            double dpsiCutoff,
            Path interpro,
            Main.InputFormat format,
            Main.CountMode countMode,
            Main.TranscriptPriorityMode transcriptPriorityMode,
            Path sampleSheet,
            Path salmonDir,
            double minimumTpm,
            int minimumReplicates,
            boolean structurePrep,
            Main.StructureFormat structureFormat,
            int structureMinAa,
            int structureSeeds,
            boolean structureIncludeNmd,
            String comparisonName,
            Main.SuppaPvalueMode suppaPvalueMode,
            Path domainTable,
            Path hmmerDomtbl,
            String domainDatabases
    ) {
        this.gtf = gtf;
        this.fastaPath = fastaPath;
        this.inputPath = inputPath;
        this.outDir = outDir;
        this.fdrCutoff = fdrCutoff;
        this.dpsiCutoff = dpsiCutoff;
        this.interpro = interpro;
        this.format = format;
        this.countMode = countMode;
        this.transcriptPriorityMode = transcriptPriorityMode;
        this.sampleSheet = sampleSheet;
        this.salmonDir = salmonDir;
        this.minimumTpm = minimumTpm;
        this.minimumReplicates = minimumReplicates;
        this.structurePrep = structurePrep;
        this.structureFormat = structureFormat;
        this.structureMinAa = structureMinAa;
        this.structureSeeds = structureSeeds;
        this.structureIncludeNmd = structureIncludeNmd;
        this.comparisonName = comparisonName == null ? "" : comparisonName.trim();
        this.suppaPvalueMode = suppaPvalueMode;
        this.domainTable = domainTable;
        this.hmmerDomtbl = hmmerDomtbl;
        this.domainDatabases = domainDatabases;
    }

    public void run() throws Exception {
        Files.createDirectories(outDir);

        System.err.println("splice2protein " + Main.VERSION);
        System.err.println("loading gtf: " + gtf);

        Map<String,TranscriptModel> transcripts = GtfParser.parse(gtf);
        Map<String,List<String>> geneIndex = GtfParser.indexGeneToTranscripts(transcripts);

        System.err.println("transcripts loaded: " + transcripts.size());
        System.err.println("gene/transcript lookup keys: " + geneIndex.size());

        SpliceEventInputAdapter inputAdapter = switch (format) {
            case rmats -> new RmatsInputAdapter(countMode);
            case leafcutter -> new LeafCutterInputAdapter(transcripts, comparisonName);
            case suppa2 -> new Suppa2InputAdapter(transcripts, suppaPvalueMode);
            case generic -> new GenericTsvInputAdapter();
        };

        System.err.println("input format: " + format.name().toLowerCase(Locale.ROOT) + " (" + inputAdapter.name().toLowerCase(Locale.ROOT) + ")");

        List<SpliceEvent> events = inputAdapter.read(
                inputPath,
                fdrCutoff,
                dpsiCutoff
        );

        System.err.println("significance filter: fdr <= " + fdrCutoff + ", |dpsi| >= " + dpsiCutoff);
        System.err.println("significant splicing events loaded: " + events.size());
        inputAdapter.writeDiagnostics(outDir);
        System.err.println("transcript priority mode: " + transcriptPriorityMode.name().toLowerCase(Locale.ROOT));

        SalmonExpressionIndex expressionIndex = null;

        if (sampleSheet != null) {
            System.err.println("loading expression sample sheet: " + sampleSheet);

            List<SampleSheetEntry> entries = SampleSheetParser.read(sampleSheet, salmonDir);
            expressionIndex = new SalmonExpressionIndex(
                    entries,
                    minimumTpm,
                    minimumReplicates
            );

            validateExpressionComparisons(events, expressionIndex);
            warnIfReplicateThresholdUnreachable(entries, minimumReplicates);

            System.err.println("expression comparisons configured: " + expressionIndex.comparisons().size());
            System.err.println("expression support: mean tpm >= " + minimumTpm
                    + " and >= " + minimumReplicates
                    + " replicate(s) at that TPM, both within the same group");
        } else {
            System.err.println("expression-aware ranking: disabled (no --sample-sheet)");
        }

        Map<String,String> metadata = new LinkedHashMap<>();
        metadata.put("splice2protein_version", Main.VERSION);
        metadata.put("transcript_priority_mode", transcriptPriorityMode.name().toLowerCase(Locale.ROOT));
        metadata.put("input_format", format.name().toLowerCase(Locale.ROOT));
        metadata.put("fdr_cutoff", Double.toString(fdrCutoff));
        metadata.put("dpsi_cutoff", Double.toString(dpsiCutoff));
        metadata.put("count_mode", format == Main.InputFormat.rmats ? countMode.name().toLowerCase(Locale.ROOT) : "na");
        metadata.put("minimum_tpm", Double.toString(minimumTpm));
        metadata.put("minimum_replicates", Integer.toString(minimumReplicates));
        metadata.put("sample_sheet", sampleSheet == null ? "" : sampleSheet.toString());
        metadata.put("gtf", gtf.toString());
        metadata.put("fasta", fastaPath.toString());
        metadata.put("input", inputPath.toString());
        metadata.put("comparison_name", comparisonName);
        metadata.put("suppa_pvalue_mode", suppaPvalueMode.name().toLowerCase(Locale.ROOT));
        metadata.put("structure_prep", Boolean.toString(structurePrep));
        metadata.put("structure_format", structureFormat.name().toLowerCase(Locale.ROOT));
        metadata.put("structure_min_aa", Integer.toString(structureMinAa));
        metadata.put("structure_seeds", Integer.toString(structureSeeds));
        metadata.put("structure_include_nmd", Boolean.toString(structureIncludeNmd));
        DomainSources.DatabaseFilter domainFilter = DomainSources.DatabaseFilter.parse(domainDatabases);
        metadata.put("domain_table", domainTable == null ? "" : domainTable.toString());
        metadata.put("interpro", interpro == null ? "" : interpro.toString());
        metadata.put("hmmer_domtbl", hmmerDomtbl == null ? "" : hmmerDomtbl.toString());
        metadata.put("domain_databases", domainFilter.describe());
        RunMetadataWriter.write(outDir, metadata);

        DomainAnnotator domains = DomainAnnotator.load(
                domainTable,
                interpro != null && Files.exists(interpro) ? interpro : null,
                hmmerDomtbl,
                domainFilter
        );

        try (FastaReference fasta = new FastaReference(fastaPath);
             OutputWriter writer = new OutputWriter(outDir);
             StructurePrepWriter structureWriter = structurePrep
                     ? new StructurePrepWriter(outDir, structureMinAa, structureSeeds, structureIncludeNmd, structureFormat)
                     : null;
             DomainImpactWriter domainWriter = domains != null ? new DomainImpactWriter(outDir) : null) {

            AnnotatedIsoforms annotatedIsoforms = new AnnotatedIsoforms(fasta);

            long eventCount = 0;
            long resultCount = 0;
            long failedCount = 0;

            long eventsWithGeneCandidates = 0;
            long eventsWithoutGeneCandidates = 0;
            long eventsWithCompatibleTranscripts = 0;
            long eventsWithoutCompatibleTranscripts = 0;
            long compatibleTranscriptCount = 0;
            long priorityRows = 0;
            long eventsWithSelectedTranscripts = 0;
            long eventsWithoutSelectedTranscripts = 0;
            long expressionSupportedSelections = 0;

            int geneWarningCount = 0;
            int compatibilityWarningCount = 0;
            int selectionWarningCount = 0;

            for (SpliceEvent event : events) {
                    eventCount++;

                    try {
                        List<String> candidateIds = candidateTranscripts(event, geneIndex);

                        if (candidateIds.isEmpty()) {
                            eventsWithoutGeneCandidates++;

                            if (geneWarningCount < 10) {
                                System.err.println(
                                        "no_gene_match"
                                        + " | comparison=" + event.comparison()
                                        + " | event=" + event.eventType() + ":" + event.id()
                                        + " | gene_id=<" + event.geneId() + ">"
                                        + " | gene_symbol=<" + event.geneSymbol() + ">"
                                );
                                geneWarningCount++;
                            }

                            continue;
                        }

                        eventsWithGeneCandidates++;

                        List<TranscriptModel> compatible = new ArrayList<>();
                        for (String txId : candidateIds) {
                            TranscriptModel tx = transcripts.get(txId);
                            if (tx != null && IsoformBuilder.compatible(event, tx)) {
                                compatible.add(tx);
                            }
                        }

                        if (compatible.isEmpty()) {
                            eventsWithoutCompatibleTranscripts++;

                            if (compatibilityWarningCount < 10) {
                                System.err.println(
                                        "no_compatible_transcript"
                                        + " | comparison=" + event.comparison()
                                        + " | event=" + event.eventType() + ":" + event.id()
                                        + " | gene=" + event.geneSymbol()
                                        + " | gene_id=" + event.geneId()
                                        + " | candidate_transcripts=" + candidateIds.size()
                                );
                                compatibilityWarningCount++;
                            }

                            continue;
                        }

                        eventsWithCompatibleTranscripts++;
                        compatibleTranscriptCount += compatible.size();

                        List<RankedTranscript> ranked = TranscriptPrioritizer.rank(
                                event,
                                compatible,
                                expressionIndex,
                                transcriptPriorityMode,
                                minimumTpm,
                                minimumReplicates
                        );

                        List<TranscriptPriority> selected = new ArrayList<>();

                        for (RankedTranscript rankedTx : ranked) {
                            TranscriptPriority priority = TranscriptPrioritizer.toPriority(
                                    event,
                                    rankedTx,
                                    transcriptPriorityMode
                            );

                            writer.writePriority(priority);
                            priorityRows++;

                            if (priority.selected()) {
                                selected.add(priority);
                            }
                        }

                        if (selected.isEmpty()) {
                            eventsWithoutSelectedTranscripts++;

                            if (selectionWarningCount < 10) {
                                System.err.println(
                                        "no_selected_transcript"
                                        + " | comparison=" + event.comparison()
                                        + " | event=" + event.eventType() + ":" + event.id()
                                        + " | gene=" + event.geneSymbol()
                                        + " | compatible_transcripts=" + compatible.size()
                                        + " | priority_mode=" + transcriptPriorityMode.name().toLowerCase(Locale.ROOT)
                                        + (transcriptPriorityMode == Main.TranscriptPriorityMode.EXPRESSION
                                            ? " | reason=no compatible transcript passed expression support"
                                            : "")
                                );
                                selectionWarningCount++;
                            }

                            continue;
                        }

                        eventsWithSelectedTranscripts++;

                        Map<String,TranscriptModel> compatibleById = new HashMap<>();
                        for (TranscriptModel tx : compatible) {
                            compatibleById.put(tx.transcriptId, tx);
                        }

                        for (TranscriptPriority priority : selected) {
                            TranscriptModel tx = compatibleById.get(priority.transcriptId());
                            if (tx == null) continue;

                            ConsequenceResult result = analyze(event, tx, fasta);
                            ResultAnnotations annotations = annotate(
                                    result, tx, candidateIds, transcripts, annotatedIsoforms, domains, domainWriter);
                            writer.write(result, priority, annotations);
                            if (structureWriter != null) {
                                structureWriter.write(result, priority);
                            }
                            resultCount++;

                            if (priority.expression().supported()) {
                                expressionSupportedSelections++;
                            }
                        }

                    } catch (Exception e) {
                        failedCount++;

                        System.err.println(
                                "failed"
                                + " | " + event.comparison()
                                + " | " + event.eventType()
                                + " | " + event.id()
                                + " | " + event.geneSymbol()
                                + " | " + e.getClass().getSimpleName()
                                + ": " + e.getMessage()
                        );
                    }

                    if (eventCount % 100 == 0) {
                        System.err.println(
                                "processed events=" + eventCount
                                + " results=" + resultCount
                                + " selected_events=" + eventsWithSelectedTranscripts
                                + " no_selection=" + eventsWithoutSelectedTranscripts
                                + " no_gene_match=" + eventsWithoutGeneCandidates
                                + " no_compatible_tx=" + eventsWithoutCompatibleTranscripts
                                + " failed=" + failedCount
                        );
                    }
                }

            if (domains != null) {
                domains.report();
                System.err.println("domain impact rows: " + domainWriter.rows()
                        + " (" + outDir.resolve("domain_impact.tsv") + ")");
            }

            if (interpro != null && Files.exists(interpro)) {
                Path domainHits = outDir.resolve("domain_hits.tsv");
                System.err.println("normalizing interproscan tsv: " + interpro);
                long domainRows = InterProTsvNormalizer.normalize(interpro, domainHits);
                System.err.println("interproscan domain rows written: " + domainRows);
            }

            System.err.println();
            System.err.println("done.");
            System.err.println("events processed: " + eventCount);
            System.err.println("events with gene candidates: " + eventsWithGeneCandidates);
            System.err.println("events without gene candidates: " + eventsWithoutGeneCandidates);
            System.err.println("events with compatible transcripts: " + eventsWithCompatibleTranscripts);
            System.err.println("events without compatible transcripts: " + eventsWithoutCompatibleTranscripts);
            System.err.println("compatible transcript candidates: " + compatibleTranscriptCount);
            System.err.println("transcript-prioritization rows: " + priorityRows);
            System.err.println("events with selected transcript(s): " + eventsWithSelectedTranscripts);
            System.err.println("events without selected transcript(s): " + eventsWithoutSelectedTranscripts);
            System.err.println("selected transcript(s) with expression support: " + expressionSupportedSelections);
            System.err.println("event-transcript consequence results: " + resultCount);
            System.err.println("failed events: " + failedCount);
            if (structureWriter != null) {
                System.err.println("structure candidate rows: " + structureWriter.candidateCount());
                System.err.println("structure-ready rows: " + structureWriter.readyCount());
                System.err.println("structure directory: " + outDir.resolve("structure"));
            }
            System.err.println("run metadata: " + outDir.resolve("run_metadata.tsv"));

            if (eventCount > 0 && resultCount == 0) {
                System.err.println();
                System.err.println("warning: events were read but no transcript consequences were produced.");
                System.err.println("check no_gene_match, no_compatible_transcript, and no_selected_transcript diagnostics.");
            }
        }
    }

    private static void warnIfReplicateThresholdUnreachable(List<SampleSheetEntry> entries, int minimumReplicates) {
        Map<String,Integer> groupSizes = new TreeMap<>();
        for (SampleSheetEntry e : entries) {
            groupSizes.merge(e.comparison() + " / " + e.group(), 1, Integer::sum);
        }
        int largest = groupSizes.values().stream().mapToInt(Integer::intValue).max().orElse(0);
        if (largest < minimumReplicates) {
            System.err.println("warning: --min-replicates " + minimumReplicates
                    + " exceeds the largest group (" + largest + " sample(s)); no transcript can be expression-supported."
                    + " Group sizes: " + groupSizes);
        }
    }

    private void validateExpressionComparisons(
            List<SpliceEvent> events,
            SalmonExpressionIndex expressionIndex
    ) {
        Set<String> inputComparisons = new TreeSet<>();
        for (SpliceEvent event : events) {
            inputComparisons.add(event.comparison());
        }

        List<String> missing = inputComparisons.stream()
                .filter(c -> !expressionIndex.hasComparison(c))
                .toList();

        if (!missing.isEmpty()) {
            throw new IllegalArgumentException(
                    "the expression sample sheet is missing comparison(s): " + String.join(", ", missing)
            );
        }
    }

    private ConsequenceResult analyze(
            SpliceEvent event,
            TranscriptModel tx,
            FastaReference fasta
    ) {
        IsoformPair pair = IsoformBuilder.build(event, tx);
        Integer startGenomic = tx.translationStartGenomic();

        String unresolvedStartStatus = tx.cdsStartNotFound
                ? "translation_start_unresolved_partial_cds"
                : "translation_start_unresolved";

        TranslationResult tr1 = Translator.translateIsoform(
                pair.form1(), startGenomic, tx.strand, fasta, unresolvedStartStatus
        );

        TranslationResult tr2 = Translator.translateIsoform(
                pair.form2(), startGenomic, tx.strand, fasta, unresolvedStartStatus
        );

        int nt1 = IsoformBuilder.ntLength(pair.form1());
        int nt2 = IsoformBuilder.ntLength(pair.form2());
        int ntDelta = nt2 - nt1;

        Integer cdsNtDelta = ConsequenceClassifier.codingNtDifference(pair, tx);

        Boolean nmd1 = predictNmdIfAssessable(tx, pair.form1(), tr1);
        Boolean nmd2 = predictNmdIfAssessable(tx, pair.form2(), tr2);

        String cdsLocation = ConsequenceClassifier.cdsLocation(event, tx);

        ConsequenceClassifier.Comparison cmp =
                ConsequenceClassifier.compare(tr1, tr2, cdsNtDelta);

        String referenceForm = IsoformBuilder.referenceFormName(pair, tx);

        String consequence = ConsequenceClassifier.classify(
                cdsLocation,
                tr1,
                tr2,
                cmp,
                nmd1,
                nmd2,
                tx.cdsStartComplete(),
                tx.cdsEndComplete(),
                event.eventType(),
                pair.form1Name(),
                referenceForm
        );

        String nmdStatus = ConsequenceClassifier.nmdStatus(nmd1, nmd2);
        DpsiConvention.Orientation dpsiOrientation = DpsiConvention.orient(format, event, pair);

        // Change in usage of the NMD-sensitive form (group2 - group1): positive means the
        // NMD-sensitive form rises in group 2. Only defined when exactly one form is sensitive.
        Double f1 = dpsiOrientation.form1DpsiGroup2MinusGroup1();
        Double nmdFormDpsi = f1 == null ? null : switch (nmdStatus) {
            case "form1_only" -> f1;
            case "form2_only" -> -f1 + 0.0;
            default -> null;
        };

        String escape1 = Boolean.TRUE.equals(nmd1)
                ? NmdPredictor.escapeFlags(pair.form1(), tr1.startCdna(), tr1.stopAa()) : null;
        String escape2 = Boolean.TRUE.equals(nmd2)
                ? NmdPredictor.escapeFlags(pair.form2(), tr2.startCdna(), tr2.stopAa()) : null;

        return new ConsequenceResult(
                event.comparison(),
                event.eventType(),
                event.id(),
                event.geneId() == null || event.geneId().isBlank() ? tx.geneId : event.geneId(),
                event.geneSymbol() == null || event.geneSymbol().isBlank() ? tx.geneName : event.geneSymbol(),
                tx.transcriptId,
                tx.transcriptType,
                tx.strand,
                event.fdr(),
                event.dpsi(),
                cdsLocation,
                pair.form1Name(),
                pair.form2Name(),
                nt1,
                nt2,
                ntDelta,
                cdsNtDelta,
                tr1.status(),
                tr2.status(),
                tr1.proteinLength(),
                tr2.proteinLength(),
                tr1.stopAa(),
                tr2.stopAa(),
                nmd1,
                nmd2,
                cmp.proteinSequenceChanged(),
                cmp.firstAaDifference(),
                cmp.proteinLengthDifference(),
                cmp.framePreservedByLength(),
                consequence,
                ConsequenceClassifier.severity(consequence),
                tr1.protein(),
                tr2.protein(),
                referenceForm,
                nmdStatus,
                ConsequenceClassifier.nmdSensitiveForm(nmdStatus, pair.form1Name(), pair.form2Name()),
                dpsiOrientation.dpsiForm(),
                dpsiOrientation.direction(),
                dpsiOrientation.form1DpsiGroup2MinusGroup1(),
                nmdFormDpsi,
                escape1,
                escape2
        );
    }

    /**
     * Annotated transcripts of the gene that encode the non-reference form's protein, and, when a
     * domain source was given, the domain impact of the event.
     */
    private static ResultAnnotations annotate(
            ConsequenceResult r,
            TranscriptModel tx,
            List<String> geneTranscriptIds,
            Map<String,TranscriptModel> transcripts,
            AnnotatedIsoforms annotatedIsoforms,
            DomainAnnotator domains,
            DomainImpactWriter domainWriter
    ) throws java.io.IOException {
        List<String> altMatches = List.of();
        String ref = r.referenceForm();
        if (ref != null) {
            String alt = ref.equals(r.form1Name()) ? r.form2Protein() : r.form1Protein();
            List<TranscriptModel> geneTx = new ArrayList<>();
            for (String id : geneTranscriptIds) {
                TranscriptModel t = transcripts.get(id);
                if (t != null) geneTx.add(t);
            }
            altMatches = annotatedIsoforms.matching(alt, geneTx);
        }
        String matches = String.join(";", altMatches);
        if (domains == null) {
            return new ResultAnnotations(matches, null, null, null, null, null);
        }
        DomainAnnotator.Assessment a = domains.assess(
                r, tx, altMatches,
                OutputWriter.fastaId(r, r.form1Name()),
                OutputWriter.fastaId(r, r.form2Name())
        );
        domainWriter.write(r, a.rows());
        return new ResultAnnotations(matches, a.sources(), a.form1Domains(), a.form2Domains(), a.changed(), a.summary());
    }

    private static Boolean predictNmdIfAssessable(
            TranscriptModel tx,
            List<GenomicInterval> exons,
            TranslationResult translation
    ) {
        if (!tx.nmdAssessable()) return null;
        if (translation.startCdna() == null || translation.stopAa() == null) return null;

        return NmdPredictor.predict(
                exons,
                translation.startCdna(),
                translation.stopAa(),
                50
        );
    }

    private static List<String> candidateTranscripts(
            SpliceEvent e,
            Map<String,List<String>> geneIndex
    ) {
        String gid = GtfParser.stripVersion(e.geneId());

        List<String> ids =
                gid == null || gid.isBlank()
                        ? null
                        : geneIndex.get(gid);

        if ((ids == null || ids.isEmpty())
                && e.geneSymbol() != null
                && !e.geneSymbol().isBlank()) {

            ids = geneIndex.get("SYMBOL:" + e.geneSymbol().trim());
        }

        return ids == null ? List.of() : ids;
    }

}
