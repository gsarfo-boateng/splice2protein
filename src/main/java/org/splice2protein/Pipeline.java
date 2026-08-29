package org.splice2protein;

import org.splice2protein.db.Database;
import org.splice2protein.expression.SalmonExpressionIndex;
import org.splice2protein.expression.SampleSheetEntry;
import org.splice2protein.io.*;
import org.splice2protein.model.*;
import org.splice2protein.pipeline.*;
import org.splice2protein.priority.TranscriptPrioritizer;
import org.splice2protein.priority.TranscriptPrioritizer.RankedTranscript;

import java.nio.file.*;
import java.util.*;
import java.util.stream.Stream;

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
            int minimumReplicates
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
    }

    public void run() throws Exception {
        Files.createDirectories(outDir);

        System.err.println("Splice2Protein 1.1.0");
        System.err.println("Loading GTF: " + gtf);

        Map<String,TranscriptModel> transcripts = GtfParser.parse(gtf);
        Map<String,List<String>> geneIndex = GtfParser.indexGeneToTranscripts(transcripts);

        System.err.println("Transcripts loaded: " + transcripts.size());
        System.err.println("Gene/transcript lookup keys: " + geneIndex.size());

        if (format != Main.InputFormat.rmats) {
            throw new IllegalArgumentException("Unsupported input format: " + format);
        }

        List<Path> inputFiles = discoverInputFiles(inputPath, countMode);

        System.err.println("Count mode: " + countMode);
        System.err.println("Splicing result files discovered: " + inputFiles.size());
        System.err.println("Transcript priority mode: " + transcriptPriorityMode);

        SalmonExpressionIndex expressionIndex = null;

        if (sampleSheet != null) {
            System.err.println("Loading expression sample sheet: " + sampleSheet);

            List<SampleSheetEntry> entries = SampleSheetParser.read(sampleSheet, salmonDir);
            expressionIndex = new SalmonExpressionIndex(
                    entries,
                    minimumTpm,
                    minimumReplicates
            );

            validateExpressionComparisons(inputFiles, expressionIndex);

            System.err.println("Expression comparisons configured: " + expressionIndex.comparisons().size());
            System.err.println("Expression support: mean TPM >= " + minimumTpm
                    + " and >= " + minimumReplicates
                    + " replicate(s) at that TPM in at least one group");
        } else {
            System.err.println("Expression-aware ranking: disabled (no --sample-sheet)");
        }

        Path dbPath = outDir.resolve("splice2protein.sqlite");

        try (FastaReference fasta = new FastaReference(fastaPath);
             Database db = new Database(dbPath);
             OutputWriter writer = new OutputWriter(outDir)) {

            // A normal Splice2Protein invocation represents one analysis run.
            // Clear run-specific database tables so rerunning into the same output
            // directory cannot leave stale consequences from a previous selection mode.
            db.resetForNewRun();

            db.putRunMetadata("splice2protein_version", "1.1.0");
            db.putRunMetadata("transcript_priority_mode", transcriptPriorityMode.name());
            db.putRunMetadata("minimum_tpm", Double.toString(minimumTpm));
            db.putRunMetadata("minimum_replicates", Integer.toString(minimumReplicates));
            db.putRunMetadata("sample_sheet", sampleSheet == null ? "" : sampleSheet.toString());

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

            for (Path file : inputFiles) {
                String eventType = eventTypeFromFilename(file.getFileName().toString());
                String comparison = file.getParent().getFileName().toString();

                System.err.println(
                        "Reading: " + comparison
                        + " | " + eventType
                        + " | " + countTypeFromFilename(file.getFileName().toString())
                );

                List<RmatsEvent> events = RmatsParser.read(
                        file,
                        eventType,
                        comparison,
                        fdrCutoff,
                        dpsiCutoff
                );

                for (RmatsEvent event : events) {
                    eventCount++;

                    try {
                        List<String> candidateIds = candidateTranscripts(event, geneIndex);

                        if (candidateIds.isEmpty()) {
                            eventsWithoutGeneCandidates++;

                            if (geneWarningCount < 10) {
                                System.err.println(
                                        "NO_GENE_MATCH"
                                        + " | comparison=" + event.comparison()
                                        + " | event=" + event.eventType() + ":" + event.id()
                                        + " | GeneID=<" + event.geneId() + ">"
                                        + " | geneSymbol=<" + event.geneSymbol() + ">"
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
                                        "NO_COMPATIBLE_TRANSCRIPT"
                                        + " | comparison=" + event.comparison()
                                        + " | event=" + event.eventType() + ":" + event.id()
                                        + " | gene=" + event.geneSymbol()
                                        + " | GeneID=" + event.geneId()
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
                            db.insertPriority(priority);
                            priorityRows++;

                            if (priority.selected()) {
                                selected.add(priority);
                            }
                        }

                        if (selected.isEmpty()) {
                            eventsWithoutSelectedTranscripts++;

                            if (selectionWarningCount < 10) {
                                System.err.println(
                                        "NO_SELECTED_TRANSCRIPT"
                                        + " | comparison=" + event.comparison()
                                        + " | event=" + event.eventType() + ":" + event.id()
                                        + " | gene=" + event.geneSymbol()
                                        + " | compatible_transcripts=" + compatible.size()
                                        + " | priority_mode=" + transcriptPriorityMode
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
                            writer.write(result, priority);
                            db.insert(result, priority);
                            resultCount++;

                            if (priority.expression().supported()) {
                                expressionSupportedSelections++;
                            }
                        }

                    } catch (Exception e) {
                        failedCount++;

                        System.err.println(
                                "FAILED"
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
                                "Processed events=" + eventCount
                                + " results=" + resultCount
                                + " selected_events=" + eventsWithSelectedTranscripts
                                + " no_selection=" + eventsWithoutSelectedTranscripts
                                + " no_gene_match=" + eventsWithoutGeneCandidates
                                + " no_compatible_tx=" + eventsWithoutCompatibleTranscripts
                                + " failed=" + failedCount
                        );
                    }
                }
            }

            if (interpro != null && Files.exists(interpro)) {
                System.err.println("Importing InterProScan TSV: " + interpro);
                db.importInterPro(interpro);
            }

            System.err.println();
            System.err.println("Done.");
            System.err.println("Events processed: " + eventCount);
            System.err.println("Events with gene candidates: " + eventsWithGeneCandidates);
            System.err.println("Events without gene candidates: " + eventsWithoutGeneCandidates);
            System.err.println("Events with compatible transcripts: " + eventsWithCompatibleTranscripts);
            System.err.println("Events without compatible transcripts: " + eventsWithoutCompatibleTranscripts);
            System.err.println("Compatible transcript candidates: " + compatibleTranscriptCount);
            System.err.println("Transcript-prioritization rows: " + priorityRows);
            System.err.println("Events with selected transcript(s): " + eventsWithSelectedTranscripts);
            System.err.println("Events without selected transcript(s): " + eventsWithoutSelectedTranscripts);
            System.err.println("Selected transcript(s) with expression support: " + expressionSupportedSelections);
            System.err.println("Event-transcript consequence results: " + resultCount);
            System.err.println("Failed events: " + failedCount);
            System.err.println("SQLite DB: " + dbPath);

            if (eventCount > 0 && resultCount == 0) {
                System.err.println();
                System.err.println("WARNING: events were read but no transcript consequences were produced.");
                System.err.println("Check NO_GENE_MATCH, NO_COMPATIBLE_TRANSCRIPT, and NO_SELECTED_TRANSCRIPT diagnostics.");
            }
        }
    }

    private void validateExpressionComparisons(
            List<Path> inputFiles,
            SalmonExpressionIndex expressionIndex
    ) {
        Set<String> inputComparisons = new TreeSet<>();
        for (Path file : inputFiles) {
            inputComparisons.add(file.getParent().getFileName().toString());
        }

        List<String> missing = inputComparisons.stream()
                .filter(c -> !expressionIndex.hasComparison(c))
                .toList();

        if (!missing.isEmpty()) {
            throw new IllegalArgumentException(
                    "The expression sample sheet is missing comparison(s): " + String.join(", ", missing)
            );
        }
    }

    private ConsequenceResult analyze(
            RmatsEvent event,
            TranscriptModel tx,
            FastaReference fasta
    ) {
        IsoformPair pair = IsoformBuilder.build(event, tx);
        Integer startGenomic = tx.translationStartGenomic();

        TranslationResult tr1 = Translator.translateIsoform(
                pair.form1(), startGenomic, tx.strand, fasta
        );

        TranslationResult tr2 = Translator.translateIsoform(
                pair.form2(), startGenomic, tx.strand, fasta
        );

        int nt1 = IsoformBuilder.ntLength(pair.form1());
        int nt2 = IsoformBuilder.ntLength(pair.form2());
        int ntDelta = nt2 - nt1;

        boolean nmd1 = NmdPredictor.predict(
                pair.form1(),
                tr1.startCdna(),
                tr1.stopAa(),
                50
        );

        boolean nmd2 = NmdPredictor.predict(
                pair.form2(),
                tr2.startCdna(),
                tr2.stopAa(),
                50
        );

        String cdsLocation = ConsequenceClassifier.cdsLocation(event, tx);

        ConsequenceClassifier.Comparison cmp =
                ConsequenceClassifier.compare(tr1, tr2, ntDelta);

        String consequence = ConsequenceClassifier.classify(
                cdsLocation,
                tr1,
                tr2,
                cmp,
                nmd1,
                nmd2
        );

        return new ConsequenceResult(
                event.comparison(),
                event.eventType(),
                event.id(),
                event.geneId(),
                event.geneSymbol(),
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
                tr2.protein()
        );
    }

    private static List<String> candidateTranscripts(
            RmatsEvent e,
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

    private static List<Path> discoverInputFiles(
            Path root,
            Main.CountMode mode
    ) throws Exception {

        if (Files.isRegularFile(root)) {
            String type = eventTypeFromFilename(root.getFileName().toString());

            if (type == null) {
                throw new IllegalArgumentException(
                        "Input file is not a recognized rMATS JC/JCEC event file: " + root
                );
            }

            return List.of(root);
        }

        if (!Files.isDirectory(root)) {
            throw new IllegalArgumentException("Input does not exist: " + root);
        }

        List<Path> all = new ArrayList<>();

        try (Stream<Path> s = Files.walk(root)) {
            s.filter(Files::isRegularFile)
             .filter(p -> eventTypeFromFilename(p.getFileName().toString()) != null)
             .sorted()
             .forEach(all::add);
        }

        if (all.isEmpty()) {
            throw new IllegalArgumentException(
                    "No recognized rMATS JC/JCEC event files were found under: " + root
            );
        }

        if (mode == Main.CountMode.BOTH) {
            return all;
        }

        if (mode == Main.CountMode.JCEC) {
            return all.stream()
                    .filter(Pipeline::isJcec)
                    .toList();
        }

        if (mode == Main.CountMode.JC) {
            return all.stream()
                    .filter(Pipeline::isJc)
                    .toList();
        }

        // AUTO: group equivalent JC/JCEC files by comparison directory + event type.
        // If both are present, prefer JCEC. If only one is present, use it.
        Map<String,List<Path>> groups = new TreeMap<>();

        for (Path p : all) {
            String eventType = eventTypeFromFilename(p.getFileName().toString());
            String key = p.getParent().toAbsolutePath().normalize()
                    + "\t" + eventType;

            groups.computeIfAbsent(key, k -> new ArrayList<>()).add(p);
        }

        List<Path> selected = new ArrayList<>();

        for (List<Path> group : groups.values()) {
            Path jcec = group.stream().filter(Pipeline::isJcec).findFirst().orElse(null);
            Path jc = group.stream().filter(Pipeline::isJc).findFirst().orElse(null);

            if (jcec != null) selected.add(jcec);
            else if (jc != null) selected.add(jc);
        }

        selected.sort(Comparator.naturalOrder());
        return selected;
    }

    private static boolean isJcec(Path p) {
        return p.getFileName().toString().contains(".MATS.JCEC.txt");
    }

    private static boolean isJc(Path p) {
        String n = p.getFileName().toString();
        return n.contains(".MATS.JC.txt")
                && !n.contains(".MATS.JCEC.txt");
    }

    private static String countTypeFromFilename(String name) {
        if (name.contains(".MATS.JCEC.txt")) return "JCEC";
        if (name.contains(".MATS.JC.txt")) return "JC";
        return "UNKNOWN";
    }

    private static String eventTypeFromFilename(String name) {
        if (name.equals("SE.MATS.JCEC.txt") || name.equals("SE.MATS.JC.txt")) return "SE";
        if (name.equals("A5SS.MATS.JCEC.txt") || name.equals("A5SS.MATS.JC.txt")) return "A5SS";
        if (name.equals("A3SS.MATS.JCEC.txt") || name.equals("A3SS.MATS.JC.txt")) return "A3SS";
        if (name.equals("MXE.MATS.JCEC.txt") || name.equals("MXE.MATS.JC.txt")) return "MXE";
        if (name.equals("RI.MATS.JCEC.txt") || name.equals("RI.MATS.JC.txt")) return "RI";
        return null;
    }
}
