package org.splice2protein.pipeline;

import org.splice2protein.model.GenomicInterval;
import org.splice2protein.model.SpliceEvent;

import java.util.LinkedHashMap;
import java.util.Map;

public class EventRanges {

    public static Map<String, GenomicInterval> get(SpliceEvent e) {
        Map<String,GenomicInterval> out = new LinkedHashMap<>();

        switch (e.eventType()) {
            case "SE" -> out.put("target",
                    r(e, "exonStart_0base", "exonEnd"));

            case "A5SS", "A3SS" -> {
                out.put("long", r(e, "longExonStart_0base", "longExonEnd"));
                out.put("short", r(e, "shortES", "shortEE"));
            }

            case "MXE" -> {
                out.put("exon1", r(e, "1stExonStart_0base", "1stExonEnd"));
                out.put("exon2", r(e, "2ndExonStart_0base", "2ndExonEnd"));
            }

            case "RI" -> {
                out.put("upstream", r(e, "upstreamES", "upstreamEE"));
                out.put("downstream", r(e, "downstreamES", "downstreamEE"));
                out.put("retained", r(e, "riExonStart_0base", "riExonEnd"));
            }

            default -> throw new IllegalArgumentException("Unsupported event type " + e.eventType());
        }

        return out;
    }

    private static GenomicInterval r(SpliceEvent e, String start0, String end1) {
        return new GenomicInterval(
                e.chr(),
                e.getInt(start0) + 1,
                e.getInt(end1),
                e.strand()
        );
    }
}
