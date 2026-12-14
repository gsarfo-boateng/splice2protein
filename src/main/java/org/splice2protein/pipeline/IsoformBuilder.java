package org.splice2protein.pipeline;

import org.splice2protein.model.*;

import java.util.*;

public class IsoformBuilder {

    public static boolean compatible(SpliceEvent event, TranscriptModel tx) {
        if (tx == null || tx.exons.isEmpty()) return false;
        Map<String,GenomicInterval> r = EventRanges.get(event);

        return switch (event.eventType()) {
            case "SE" -> containsExact(tx.exons, r.get("target"));

            // A transcript represents an alternative-splice-site event only when it carries
            // one of the two exon forms exactly. A transcript whose exon merely overlaps the
            // event has neither form, and both reconstructed "forms" would be identical.
            case "A5SS", "A3SS" ->
                    containsExact(tx.exons, r.get("long"))
                            || containsExact(tx.exons, r.get("short"));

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
                    throw new IllegalArgumentException(
                            "transcript " + tx.transcriptId + " carries neither the long nor the short exon of event "
                                    + event.id() + "; it should not have been treated as compatible");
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

    /**
     * Whether the transcript joins the event's exon(s) to the flanking exons the caller
     * reported: the exon just upstream (genomic order) must end at the caller's upstream
     * exon end, and the exon just downstream must start at the caller's downstream exon
     * start, i.e. the transcript uses the caller's skipping junction. Applies to SE and MXE.
     *
     * @return null when the event type has no flanks or the caller gave none
     */
    public static Boolean flanksMatch(SpliceEvent event, TranscriptModel tx) {
        String type = event.eventType();
        if (!"SE".equals(type) && !"MXE".equals(type)) return null;
        String upEnd = event.get("upstreamEE");
        String downStart0 = event.get("downstreamES");
        if (upEnd == null || upEnd.isBlank() || downStart0 == null || downStart0.isBlank()) return null;
        int upstreamEnd = Integer.parseInt(upEnd.trim());
        int downstreamStart = Integer.parseInt(downStart0.trim()) + 1;

        Map<String,GenomicInterval> r = EventRanges.get(event);
        List<GenomicInterval> genomic = new ArrayList<>(tx.exons);
        genomic.sort(Comparator.comparingInt(GenomicInterval::start));

        List<GenomicInterval> eventExons = "SE".equals(type)
                ? List.of(r.get("target"))
                : List.of(r.get("exon1"), r.get("exon2"));
        for (GenomicInterval x : eventExons) {
            for (int i = 0; i < genomic.size(); i++) {
                if (!genomic.get(i).sameCoordinates(x)) continue;
                boolean up = i > 0 && genomic.get(i - 1).end() == upstreamEnd;
                boolean down = i + 1 < genomic.size() && genomic.get(i + 1).start() == downstreamStart;
                return up && down;
            }
        }
        return false;
    }

    /**
     * Name of the form whose exon structure is the annotated transcript itself
     * (the other form is the one reconstructed for the event), or null if neither matches.
     */
    public static String referenceFormName(IsoformPair pair, TranscriptModel tx) {
        if (sameStructure(pair.form1(), tx.exons)) return pair.form1Name();
        if (sameStructure(pair.form2(), tx.exons)) return pair.form2Name();
        return null;
    }

    private static boolean sameStructure(List<GenomicInterval> a, List<GenomicInterval> b) {
        if (a.size() != b.size()) return false;
        for (GenomicInterval x : a) {
            if (!containsExact(b, x)) return false;
        }
        return true;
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
