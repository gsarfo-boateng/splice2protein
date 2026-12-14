package org.splice2protein.pipeline;

import org.splice2protein.model.GenomicInterval;

import java.util.ArrayList;
import java.util.List;

public class NmdPredictor {

    public static boolean predict(
            List<GenomicInterval> exons,
            Integer startCdna,
            Integer stopAa,
            int boundaryNt
    ) {
        if (exons.size() <= 1 || startCdna == null || stopAa == null) return false;

        int finalJunction = 0;
        for (int i = 0; i < exons.size() - 1; i++) {
            finalJunction += exons.get(i).width();
        }

        int stopCdna = startCdna + ((stopAa - 1) * 3);
        int distanceUpstream = finalJunction - stopCdna;

        return distanceUpstream > boundaryNt;
    }

    /** Coding nucleotides from the start codon within which a PTC often escapes NMD. */
    public static final int START_PROXIMAL_NT = 200;
    /** Exon length above which a PTC in that exon often escapes NMD. */
    public static final int LONG_EXON_NT = 400;

    /**
     * Known exceptions to the 50-nt rule, for a form whose stop codon the rule calls
     * NMD-triggering (Lindeboom, Supek and Lehner 2016, Nat Genet 48:1112):
     * start_proximal_ptc when the stop codon begins fewer than 200 coding nucleotides
     * after the start codon (re-initiation downstream), and long_exon_ptc when it lies
     * in an exon longer than 400 nt. These are flags, not calls: the rule is not changed.
     *
     * @return ";"-separated flags, "" when none apply, or null when not assessable
     */
    public static String escapeFlags(List<GenomicInterval> exons, Integer startCdna, Integer stopAa) {
        if (startCdna == null || stopAa == null) return null;
        int codingNt = (stopAa - 1) * 3;
        int stopCdna = startCdna + codingNt;

        List<String> flags = new ArrayList<>();
        if (codingNt < START_PROXIMAL_NT) flags.add("start_proximal_ptc");

        int pos = 0;
        for (GenomicInterval exon : exons) {
            int w = exon.width();
            if (stopCdna <= pos + w) {
                if (w > LONG_EXON_NT) flags.add("long_exon_ptc");
                break;
            }
            pos += w;
        }
        return String.join(";", flags);
    }
}
