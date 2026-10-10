package org.splice2protein.pipeline;

import org.splice2protein.io.FastaReference;
import org.splice2protein.model.*;

import java.util.*;

public class Translator {

    private static final Map<String,Character> CODON = buildCode();

    public static TranslationResult translateIsoform(
            List<GenomicInterval> exons,
            Integer startGenomic,
            char strand,
            FastaReference fasta,
            String unresolvedStartStatus
    ) {
        String cdna = fasta.splicedSequence(exons, strand);

        if (cdna.isEmpty()) {
            return new TranslationResult(
                    "empty_transcript", null, null, null, null, null, null
            );
        }

        if (startGenomic == null) {
            return new TranslationResult(
                    unresolvedStartStatus, cdna, null, null, null, null, null
            );
        }

        Integer startCdna = genomicToCdna(startGenomic, exons, strand);

        if (startCdna == null) {
            return new TranslationResult(
                    "start_codon_lost", cdna, null, null, null, null, null
            );
        }

        int zero = startCdna - 1;
        if (zero < 0 || zero >= cdna.length()) {
            return new TranslationResult(
                    "start_codon_lost", cdna, null, null, null, null, null
            );
        }

        String coding = cdna.substring(zero);
        int usable = (coding.length() / 3) * 3;

        if (usable < 3) {
            return new TranslationResult(
                    "coding_sequence_too_short", cdna, coding, null, null, null, startCdna
            );
        }

        coding = coding.substring(0, usable);

        StringBuilder aa = new StringBuilder();
        Integer stopAa = null;

        for (int i = 0, pos = 1; i + 2 < coding.length(); i += 3, pos++) {
            String codon = coding.substring(i, i + 3).toUpperCase();
            char x = CODON.getOrDefault(codon, 'X');
            if (x == '*') {
                stopAa = pos;
                break;
            }
            aa.append(x);
        }

        String status = stopAa == null ? "no_stop_found" : "stop_found";
        String protein = aa.toString();

        return new TranslationResult(
                status,
                cdna,
                coding,
                protein,
                protein.length(),
                stopAa,
                startCdna
        );
    }

    public static Integer genomicToCdna(Integer gpos, List<GenomicInterval> exons, char strand) {
        if (gpos == null) return null;

        int offset = 0;
        for (GenomicInterval ex : exons) {
            if (gpos >= ex.start() && gpos <= ex.end()) {
                if (strand == '+') {
                    return offset + (gpos - ex.start()) + 1;
                }
                return offset + (ex.end() - gpos) + 1;
            }
            offset += ex.width();
        }
        return null;
    }

    private static Map<String,Character> buildCode() {
        Map<String,Character> m = new HashMap<>();
        String[] rows = {
                "TTT F","TTC F","TTA L","TTG L",
                "TCT S","TCC S","TCA S","TCG S",
                "TAT Y","TAC Y","TAA *","TAG *",
                "TGT C","TGC C","TGA *","TGG W",
                "CTT L","CTC L","CTA L","CTG L",
                "CCT P","CCC P","CCA P","CCG P",
                "CAT H","CAC H","CAA Q","CAG Q",
                "CGT R","CGC R","CGA R","CGG R",
                "ATT I","ATC I","ATA I","ATG M",
                "ACT T","ACC T","ACA T","ACG T",
                "AAT N","AAC N","AAA K","AAG K",
                "AGT S","AGC S","AGA R","AGG R",
                "GTT V","GTC V","GTA V","GTG V",
                "GCT A","GCC A","GCA A","GCG A",
                "GAT D","GAC D","GAA E","GAG E",
                "GGT G","GGC G","GGA G","GGG G"
        };
        for (String row : rows) {
            String[] p = row.split(" ");
            m.put(p[0], p[1].charAt(0));
        }
        return m;
    }
}
