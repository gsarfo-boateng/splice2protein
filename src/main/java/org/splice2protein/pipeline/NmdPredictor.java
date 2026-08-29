package org.splice2protein.pipeline;

import org.splice2protein.model.GenomicInterval;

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
}
