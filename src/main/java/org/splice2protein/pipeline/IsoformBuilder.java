package org.splice2protein.pipeline;

import org.splice2protein.model.*;

import java.util.*;

public class IsoformBuilder {

    public static boolean compatible(SpliceEvent event, TranscriptModel tx) {
        if (tx == null || tx.exons.isEmpty()) return false;
        Map<String,GenomicInterval> r = EventRanges.get(event);

        return switch (event.eventType()) {
            case "SE" -> containsExact(tx.exons, r.get("target"));

            case "A5SS", "A3SS" ->
                    containsExact(tx.exons, r.get("long"))
                            || containsExact(tx.exons, r.get("short"))
                            || overlapsAny(tx.exons, r.get("long"));

            case "MXE" ->
                    containsExact(tx.exons, r.get("exon1"))
                            || containsExact(tx.exons, r.get("exon2"));

            case "RI" ->
                    containsExact(tx.exons, r.get("upstream"))
                            && containsExact(tx.exons, r.get("downstream"));

            default -> false;
        };
    }

    public static IsoformPair build(SpliceEvent event, TranscriptModel tx) {
        Map<String,GenomicInterval> r = EventRanges.get(event);

        return switch (event.eventType()) {
            case "SE" -> {
                List<GenomicInterval> inclusion = copy(tx.exons);
                List<GenomicInterval> skipping = removeExact(tx.exons, r.get("target"));
                yield new IsoformPair("inclusion", "skipping", inclusion, skipping);
            }

            case "A5SS", "A3SS" -> {
                GenomicInterval longer = r.get("long");
                GenomicInterval shorter = r.get("short");

                boolean hasLong = containsExact(tx.exons, longer);
                boolean hasShort = containsExact(tx.exons, shorter);

                List<GenomicInterval> longForm;
                List<GenomicInterval> shortForm;

                if (hasLong) {
                    longForm = copy(tx.exons);
                    shortForm = replaceExact(tx.exons, longer, shorter, tx.strand);
                } else if (hasShort) {
                    shortForm = copy(tx.exons);
                    longForm = replaceExact(tx.exons, shorter, longer, tx.strand);
                } else {
                    longForm = copy(tx.exons);
                    shortForm = copy(tx.exons);
                }

                yield new IsoformPair("long", "short", longForm, shortForm);
            }

            case "MXE" -> {
                List<GenomicInterval> backbone = removeExact(tx.exons, r.get("exon1"));
                backbone = removeExact(backbone, r.get("exon2"));

                List<GenomicInterval> form1 = copy(backbone);
                form1.add(r.get("exon1"));
                sortTranscript(form1, tx.strand);

                List<GenomicInterval> form2 = copy(backbone);
                form2.add(r.get("exon2"));
                sortTranscript(form2, tx.strand);

                yield new IsoformPair("exon1", "exon2", form1, form2);
            }

            case "RI" -> {
                List<GenomicInterval> spliced = copy(tx.exons);
                List<GenomicInterval> backbone = removeExact(tx.exons, r.get("upstream"));
                backbone = removeExact(backbone, r.get("downstream"));
                backbone.add(r.get("retained"));
                sortTranscript(backbone, tx.strand);
                yield new IsoformPair("spliced", "retained", spliced, backbone);
            }

            default -> throw new IllegalArgumentException("Unsupported event type " + event.eventType());
        };
    }

    public static List<GenomicInterval> copy(List<GenomicInterval> x) {
        return new ArrayList<>(x);
    }

    public static boolean containsExact(List<GenomicInterval> xs, GenomicInterval target) {
        return xs.stream().anyMatch(x -> x.sameCoordinates(target));
    }

    public static boolean overlapsAny(List<GenomicInterval> xs, GenomicInterval target) {
        return xs.stream().anyMatch(x -> x.overlaps(target, true));
    }

    public static List<GenomicInterval> removeExact(List<GenomicInterval> xs, GenomicInterval target) {
        List<GenomicInterval> out = new ArrayList<>();
        for (GenomicInterval x : xs) {
            if (!x.sameCoordinates(target)) out.add(x);
        }
        return out;
    }

    public static List<GenomicInterval> replaceExact(
            List<GenomicInterval> xs,
            GenomicInterval oldRange,
            GenomicInterval newRange,
            char strand
    ) {
        List<GenomicInterval> out = removeExact(xs, oldRange);
        out.add(newRange);
        sortTranscript(out, strand);
        return out;
    }

    public static void sortTranscript(List<GenomicInterval> xs, char strand) {
        xs.sort(Comparator.comparingInt(GenomicInterval::start));
        if (strand == '-') {
            xs.sort(Comparator.comparingInt(GenomicInterval::start).reversed());
        }
    }

    public static int ntLength(List<GenomicInterval> xs) {
        return xs.stream().mapToInt(GenomicInterval::width).sum();
    }
}
