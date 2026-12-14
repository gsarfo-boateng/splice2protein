package org.splice2protein.domain;

import java.util.Locale;

/**
 * One domain or feature match on a protein, 1-based inclusive residue coordinates.
 *
 * @param source            where the match came from: annotation, interproscan or hmmer
 * @param database          member database (Pfam, SMART, ...)
 * @param accession         database accession without a version suffix (PF00069, not PF00069.28)
 * @param description       free-text name, may be empty
 * @param interproAccession InterPro entry, may be empty
 */
public record Domain(
        String source,
        String database,
        String accession,
        String description,
        String interproAccession,
        int start,
        int end
) {
    public int length() {
        return end - start + 1;
    }

    /** Accession without a trailing ".N" version, upper case. */
    public static String normalizeAccession(String accession) {
        if (accession == null) return "";
        String a = accession.trim();
        int dot = a.lastIndexOf('.');
        if (dot > 0 && a.substring(dot + 1).matches("\\d+")) a = a.substring(0, dot);
        return a.toUpperCase(Locale.ROOT);
    }

    /** Database name reduced to letters and digits, lower case, for filtering ("PROSITE profiles" -> "prositeprofiles"). */
    public static String databaseKey(String database) {
        return database == null ? "" : database.toLowerCase(Locale.ROOT).replaceAll("[^a-z0-9]", "");
    }
}
