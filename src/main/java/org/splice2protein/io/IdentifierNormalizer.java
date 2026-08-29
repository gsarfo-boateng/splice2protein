package org.splice2protein.io;

public final class IdentifierNormalizer {
    private IdentifierNormalizer() {}

    public static String clean(String value) {
        if (value == null) return null;

        String x = value.replace("\uFEFF", "").trim();

        boolean changed = true;
        while (changed && x.length() >= 2) {
            changed = false;
            if ((x.startsWith("\"") && x.endsWith("\""))
                    || (x.startsWith("'") && x.endsWith("'"))) {
                x = x.substring(1, x.length() - 1).trim();
                changed = true;
            }
        }

        return x;
    }

    public static String transcriptKey(String id) {
        String x = clean(id);
        if (x == null || x.isBlank()) return x;

        int pipe = x.indexOf('|');
        if (pipe >= 0) x = x.substring(0, pipe);

        int whitespace = firstWhitespace(x);
        if (whitespace >= 0) x = x.substring(0, whitespace);

        return stripNumericVersion(x);
    }

    public static String geneKey(String id) {
        String x = clean(id);
        if (x == null || x.isBlank()) return x;
        return stripNumericVersion(x);
    }

    public static String stripNumericVersion(String id) {
        if (id == null) return null;
        return id.replaceFirst("\\.\\d+$", "");
    }

    private static int firstWhitespace(String s) {
        for (int i = 0; i < s.length(); i++) {
            if (Character.isWhitespace(s.charAt(i))) return i;
        }
        return -1;
    }
}
