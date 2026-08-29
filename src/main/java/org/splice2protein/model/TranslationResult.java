package org.splice2protein.model;

public record TranslationResult(
        String status,
        String cdna,
        String codingSequence,
        String protein,
        Integer proteinLength,
        Integer stopAa,
        Integer startCdna
) {}
