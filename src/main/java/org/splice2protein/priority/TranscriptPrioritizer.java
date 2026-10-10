package org.splice2protein.priority;

import org.splice2protein.Main;
import org.splice2protein.expression.SalmonExpressionIndex;
import org.splice2protein.model.*;

import java.io.IOException;
import java.util.*;

public class TranscriptPrioritizer {

    public static List<RankedTranscript> rank(
            SpliceEvent event,
            List<TranscriptModel> compatible,
            SalmonExpressionIndex expressionIndex,
            Main.TranscriptPriorityMode mode,
            double minimumTpm,
            int minimumReplicates
    ) throws IOException {

        List<RankedTranscript> ranked = new ArrayList<>();
        boolean expressionAvailable = expressionIndex != null;
        boolean rankByExpression = expressionAvailable
                && mode != Main.TranscriptPriorityMode.ANNOTATION;

        for (TranscriptModel tx : compatible) {
            ExpressionMetrics expression = expressionAvailable
                    ? expressionIndex.metrics(event.comparison(), tx.transcriptId)
                    : ExpressionMetrics.unavailable(minimumTpm, minimumReplicates);

            ranked.add(new RankedTranscript(tx, expression, 0, false));
        }

        Comparator<RankedTranscript> comparator = rankByExpression
                ? expressionComparator()
                : annotationComparator();

        ranked.sort(comparator);

        List<RankedTranscript> numbered = new ArrayList<>(ranked.size());
        for (int i = 0; i < ranked.size(); i++) {
            RankedTranscript x = ranked.get(i);
            numbered.add(new RankedTranscript(x.transcript(), x.expression(), i + 1, false));
        }

        Set<String> selectedIds = select(numbered, mode);
        List<RankedTranscript> out = new ArrayList<>(numbered.size());

        for (RankedTranscript x : numbered) {
            out.add(new RankedTranscript(
                    x.transcript(),
                    x.expression(),
                    x.rank(),
                    selectedIds.contains(x.transcript().transcriptId)
            ));
        }

        return out;
    }

    public static TranscriptPriority toPriority(
            SpliceEvent event,
            RankedTranscript ranked,
            Main.TranscriptPriorityMode mode
    ) {
        TranscriptModel tx = ranked.transcript();
        return new TranscriptPriority(
                event.comparison(),
                event.eventType(),
                event.id(),
                event.geneId(),
                event.geneSymbol(),
                tx.transcriptId,
                tx.transcriptType,
                ranked.rank(),
                ranked.selected(),
                mode.name().toLowerCase(java.util.Locale.ROOT),
                ranked.expression(),
                tx.isProteinCoding(),
                tx.maneSelect,
                tx.manePlusClinical,
                tx.apprisPrincipal,
                tx.ensemblCanonical,
                tx.gencodeBasic,
                tx.cdsStartComplete(),
                tx.cdsEndComplete(),
                tx.cdsCompleteness(),
                tx.translationConfidence(),
                tx.nmdAssessable(),
                tx.transcriptSupportLevel,
                tx.proteinId,
                tx.firstCdsPhase(),
                tx.cdsPhaseChainConsistent()
        );
    }

    private static Set<String> select(
            List<RankedTranscript> ranked,
            Main.TranscriptPriorityMode mode
    ) {
        LinkedHashSet<String> selected = new LinkedHashSet<>();

        switch (mode) {
            case ALL -> ranked.forEach(x -> selected.add(x.transcript().transcriptId));

            case PRIMARY, ANNOTATION -> {
                if (!ranked.isEmpty()) selected.add(ranked.get(0).transcript().transcriptId);
            }

            case TOP3 -> ranked.stream()
                    .limit(3)
                    .forEach(x -> selected.add(x.transcript().transcriptId));

            case EXPRESSION -> ranked.stream()
                    .filter(x -> x.expression().supported())
                    .findFirst()
                    .ifPresent(x -> selected.add(x.transcript().transcriptId));
        }

        return selected;
    }

    private static Comparator<RankedTranscript> expressionComparator() {
        return Comparator
                .comparing((RankedTranscript x) -> x.expression().supported()).reversed()
                .thenComparing(
                        Comparator.comparingInt(
                                (RankedTranscript x) -> x.expression().tierRank()
                        ).reversed()
                )
                .thenComparing(
                        Comparator.comparingInt(
                                (RankedTranscript x) -> x.expression().maxReplicatesAtThreshold()
                        ).reversed()
                )
                .thenComparing(
                        Comparator.comparingDouble(
                                (RankedTranscript x) -> x.expression().maxGroupMeanTpm()
                        ).reversed()
                )
                .thenComparing(
                        Comparator.comparingInt(
                                (RankedTranscript x) -> x.transcript().codingCompletenessRank()
                        ).reversed()
                )
                .thenComparing(
                        Comparator.comparing(
                                (RankedTranscript x) -> x.transcript().isProteinCoding()
                        ).reversed()
                )
                .thenComparing(
                        Comparator.comparing(
                                (RankedTranscript x) -> x.transcript().maneSelect
                        ).reversed()
                )
                .thenComparing(
                        Comparator.comparing(
                                (RankedTranscript x) -> x.transcript().manePlusClinical
                        ).reversed()
                )
                .thenComparing(
                        Comparator.comparing(
                                (RankedTranscript x) -> x.transcript().apprisPrincipal
                        ).reversed()
                )
                .thenComparing(
                        Comparator.comparing(
                                (RankedTranscript x) -> x.transcript().ensemblCanonical
                        ).reversed()
                )
                .thenComparing(
                        Comparator.comparing(
                                (RankedTranscript x) -> x.transcript().gencodeBasic
                        ).reversed()
                )
                .thenComparingInt(x -> x.transcript().transcriptSupportRank())
                .thenComparing(x -> x.transcript().transcriptId);
    }

    private static Comparator<RankedTranscript> annotationComparator() {
        return Comparator
                .comparingInt(
                        (RankedTranscript x) -> x.transcript().codingCompletenessRank()
                ).reversed()
                .thenComparing(
                        Comparator.comparing(
                                (RankedTranscript x) -> x.transcript().isProteinCoding()
                        ).reversed()
                )
                .thenComparing(
                        Comparator.comparing(
                                (RankedTranscript x) -> x.transcript().maneSelect
                        ).reversed()
                )
                .thenComparing(
                        Comparator.comparing(
                                (RankedTranscript x) -> x.transcript().manePlusClinical
                        ).reversed()
                )
                .thenComparing(
                        Comparator.comparing(
                                (RankedTranscript x) -> x.transcript().apprisPrincipal
                        ).reversed()
                )
                .thenComparing(
                        Comparator.comparing(
                                (RankedTranscript x) -> x.transcript().ensemblCanonical
                        ).reversed()
                )
                .thenComparing(
                        Comparator.comparing(
                                (RankedTranscript x) -> x.transcript().gencodeBasic
                        ).reversed()
                )
                .thenComparingInt(x -> x.transcript().transcriptSupportRank())
                .thenComparing(x -> x.transcript().transcriptId);
    }

    public record RankedTranscript(
            TranscriptModel transcript,
            ExpressionMetrics expression,
            int rank,
            boolean selected
    ) {}
}
