package org.splice2protein.input;

import org.splice2protein.io.GtfParser;
import org.splice2protein.model.GenomicInterval;
import org.splice2protein.model.TranscriptModel;

import java.util.*;

final class InputAdapterSupport {
    private InputAdapterSupport() {}

    record Junction(int leftExonEnd, int rightExonStart) {
        int intronSpan() { return rightExonStart - leftExonEnd; }
        String key() { return leftExonEnd + ":" + rightExonStart; }
    }

    record JunctionContext(
            String transcriptId,
            String geneId,
            String geneName,
            String chr,
            char strand,
            GenomicInterval leftExon,
            GenomicInterval rightExon
    ) {}

    record AltSpliceProjection(
            String geneId,
            String geneName,
            String chr,
            char strand,
            String eventType,
            GenomicInterval longExon,
            GenomicInterval shortExon,
            Junction longFormJunction,
            Junction shortFormJunction
    ) {}

    static String geneKey(String geneId) {
        return GtfParser.stripVersion(geneId);
    }

    static boolean sameChr(String a, String b) {
        if (a == null || b == null) return false;
        return stripChr(a).equalsIgnoreCase(stripChr(b));
    }

    static String chrKey(String x) {
        if (x == null) return "";
        String s = x.trim();
        return (s.regionMatches(true, 0, "chr", 0, 3) ? s.substring(3) : s).toLowerCase(Locale.ROOT);
    }

    private static String stripChr(String x) {
        return chrKey(x);
    }

    static List<TranscriptModel> transcriptsForGene(
            Map<String, TranscriptModel> transcripts,
            String geneId,
            String geneName
    ) {
        String gid = geneKey(geneId);
        List<TranscriptModel> out = new ArrayList<>();
        for (TranscriptModel tx : transcripts.values()) {
            boolean matchId = gid != null && !gid.isBlank()
                    && geneKey(tx.geneId) != null
                    && gid.equals(geneKey(tx.geneId));
            boolean matchName = (gid == null || gid.isBlank())
                    && geneName != null && !geneName.isBlank()
                    && geneName.equals(tx.geneName);
            if (matchId || matchName) out.add(tx);
        }
        out.sort(Comparator.comparing(tx -> tx.transcriptId));
        return out;
    }

    static String canonicalChr(
            Map<String, TranscriptModel> transcripts,
            String geneId,
            String geneName,
            String requestedChr
    ) {
        for (TranscriptModel tx : transcriptsForGene(transcripts, geneId, geneName)) {
            if (requestedChr == null || requestedChr.isBlank() || sameChr(tx.chr, requestedChr)) {
                return tx.chr;
            }
        }
        return requestedChr;
    }

    static List<JunctionContext> junctionContexts(
            Map<String, TranscriptModel> transcripts,
            String geneId,
            String geneName,
            String requestedChr,
            Character requestedStrand,
            Junction junction
    ) {
        List<JunctionContext> out = new ArrayList<>();
        for (TranscriptModel tx : transcriptsForGene(transcripts, geneId, geneName)) {
            if (requestedChr != null && !requestedChr.isBlank() && !sameChr(tx.chr, requestedChr)) continue;
            if (requestedStrand != null && requestedStrand != '.' && tx.strand != requestedStrand) continue;

            List<GenomicInterval> genomic = new ArrayList<>(tx.exons);
            genomic.sort(Comparator.comparingInt(GenomicInterval::start));
            for (int i = 0; i + 1 < genomic.size(); i++) {
                GenomicInterval left = genomic.get(i);
                GenomicInterval right = genomic.get(i + 1);
                if (left.end() == junction.leftExonEnd()
                        && right.start() == junction.rightExonStart()) {
                    out.add(new JunctionContext(
                            tx.transcriptId, tx.geneId, tx.geneName, tx.chr, tx.strand, left, right
                    ));
                }
            }
        }
        return out;
    }

    static Optional<AltSpliceProjection> resolveAltSplice(
            Map<String, TranscriptModel> transcripts,
            String geneId,
            String geneName,
            String chr,
            char strand,
            Junction j1,
            Junction j2
    ) {
        if (!(j1.leftExonEnd() == j2.leftExonEnd()
                || j1.rightExonStart() == j2.rightExonStart())) {
            return Optional.empty();
        }
        if (j1.equals(j2)) return Optional.empty();

        List<JunctionContext> c1 = junctionContexts(transcripts, geneId, geneName, chr, strand, j1);
        List<JunctionContext> c2 = junctionContexts(transcripts, geneId, geneName, chr, strand, j2);
        if (c1.isEmpty() || c2.isEmpty()) return Optional.empty();

        Map<String,AltSpliceProjection> unique = new TreeMap<>();
        for (JunctionContext a : c1) {
            for (JunctionContext b : c2) {
                if (!Objects.equals(geneKey(a.geneId()), geneKey(b.geneId()))) continue;
                if (!sameChr(a.chr(), b.chr()) || a.strand() != b.strand()) continue;

                GenomicInterval exonA;
                GenomicInterval exonB;
                if (j1.rightExonStart() == j2.rightExonStart()) {
                    if (!a.rightExon().sameCoordinates(b.rightExon())) continue;
                    if (a.leftExon().start() != b.leftExon().start()) continue;
                    exonA = a.leftExon();
                    exonB = b.leftExon();
                } else {
                    if (!a.leftExon().sameCoordinates(b.leftExon())) continue;
                    if (a.rightExon().end() != b.rightExon().end()) continue;
                    exonA = a.rightExon();
                    exonB = b.rightExon();
                }
                if (exonA.width() == exonB.width()) continue;

                GenomicInterval longer = exonA.width() > exonB.width() ? exonA : exonB;
                GenomicInterval shorter = exonA.width() > exonB.width() ? exonB : exonA;
                Junction longJ = exonA.width() > exonB.width() ? j1 : j2;
                Junction shortJ = exonA.width() > exonB.width() ? j2 : j1;

                String type;
                boolean sharedRight = j1.rightExonStart() == j2.rightExonStart();
                if (a.strand() == '+') type = sharedRight ? "A5SS" : "A3SS";
                else type = sharedRight ? "A3SS" : "A5SS";

                AltSpliceProjection projection = new AltSpliceProjection(
                        a.geneId(), a.geneName(), a.chr(), a.strand(), type,
                        longer, shorter, longJ, shortJ
                );
                String key = type + "|" + longer.start() + "-" + longer.end()
                        + "|" + shorter.start() + "-" + shorter.end();
                unique.putIfAbsent(key, projection);
            }
        }

        return unique.size() == 1
                ? Optional.of(unique.values().iterator().next())
                : Optional.empty();
    }

    static double[] bhAdjust(double[] p) {
        int n = p.length;
        Integer[] idx = new Integer[n];
        for (int i = 0; i < n; i++) idx[i] = i;
        Arrays.sort(idx, Comparator.comparingDouble(i -> Double.isNaN(p[i]) ? Double.POSITIVE_INFINITY : p[i]));

        double[] q = new double[n];
        Arrays.fill(q, Double.NaN);
        double running = 1.0;
        int valid = 0;
        for (double v : p) if (!Double.isNaN(v)) valid++;
        int rank = valid;
        for (int k = n - 1; k >= 0; k--) {
            int i = idx[k];
            if (Double.isNaN(p[i])) continue;
            double candidate = Math.min(1.0, p[i] * valid / Math.max(1, rank));
            running = Math.min(running, candidate);
            q[i] = running;
            rank--;
        }
        return q;
    }

    static Map<String,String> altSpliceFields(AltSpliceProjection p) {
        Map<String,String> fields = new LinkedHashMap<>();
        fields.put("longExonStart_0base", Integer.toString(p.longExon().start() - 1));
        fields.put("longExonEnd", Integer.toString(p.longExon().end()));
        fields.put("shortES", Integer.toString(p.shortExon().start() - 1));
        fields.put("shortEE", Integer.toString(p.shortExon().end()));
        return fields;
    }
}
