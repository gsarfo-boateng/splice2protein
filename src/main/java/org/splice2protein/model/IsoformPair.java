package org.splice2protein.model;

import java.util.List;

public record IsoformPair(
        String form1Name,
        String form2Name,
        List<GenomicInterval> form1,
        List<GenomicInterval> form2
) {}
