package org.splice2protein.domain;

import java.util.*;

/**
 * Maps each domain of one protein form onto the other form through the residues the two forms
 * share, and says what the splicing event does to it.
 *
 * <p>Two forms of one event share an N-terminal prefix and, when they reconverge, a C-terminal
 * suffix; the residues in between are form-specific. A domain on form X is</p>
 * <ul>
 *   <li><b>retained</b> when every residue lies in a shared region and the change does not fall
 *       inside it;</li>
 *   <li><b>altered</b> when it has shared residues on both sides of the change, i.e. residues are
 *       deleted, inserted or substituted inside the domain;</li>
 *   <li><b>truncated</b> when only an N-terminal or only a C-terminal part is shared;</li>
 *   <li><b>lost</b> when no residue is shared.</li>
 * </ul>
 * The status describes the domain in the <i>other</i> form, so a form2 domain "lost in form1" is a
 * domain the event adds to form2.
 */
public final class DomainImpact {

    /** A shared C-terminus shorter than this is treated as chance identity, not reconvergence. */
    public static final int MIN_SHARED_SUFFIX = 3;

    private DomainImpact() {
    }

    public record Row(
            String domainForm,
            String otherForm,
            Domain domain,
            int residuesRetained,
            double fractionRetained,
            String status,
            Integer mappedStart,
            Integer mappedEnd,
            Boolean detectedInOtherForm
    ) {
    }

    public record Shared(int prefix, int suffix) {
    }

    public static Shared shared(String p1, String p2) {
        int n = Math.min(p1.length(), p2.length());
        int pre = 0;
        while (pre < n && p1.charAt(pre) == p2.charAt(pre)) pre++;
        int suf = 0;
        while (suf < n - pre && p1.charAt(p1.length() - 1 - suf) == p2.charAt(p2.length() - 1 - suf)) suf++;
        if (suf < MIN_SHARED_SUFFIX && pre < n) suf = 0;
        return new Shared(pre, suf);
    }

    /**
     * @param domains1 domains on form 1, or null when form 1 was not annotated
     * @param domains2 domains on form 2, or null when form 2 was not annotated
     */
    public static List<Row> assess(
            String p1, String p2,
            List<Domain> domains1, List<Domain> domains2,
            String form1Name, String form2Name
    ) {
        Shared sh = shared(p1, p2);
        List<Row> rows = new ArrayList<>();
        List<Row> fromForm1 = new ArrayList<>();
        if (domains1 != null) {
            for (Domain d : domains1) {
                Row row = classify(d, p1.length(), p2.length(), sh, form1Name, form2Name, domains2);
                fromForm1.add(row);
                rows.add(row);
            }
        }
        if (domains2 != null) {
            for (Domain d : domains2) {
                Row row = classify(d, p2.length(), p1.length(), sh, form2Name, form1Name, domains1);
                if ("retained".equals(row.status()) && mirrored(row, fromForm1)) continue;
                rows.add(row);
            }
        }
        return rows;
    }

    /** A form-2 domain retained in form 1 that form 1 already reports at the same place. */
    private static boolean mirrored(Row row, List<Row> fromForm1) {
        for (Row r : fromForm1) {
            if (!"retained".equals(r.status())) continue;
            Domain d = r.domain();
            if (d.accession().equals(row.domain().accession())
                    && Objects.equals(row.mappedStart(), d.start())
                    && Objects.equals(row.mappedEnd(), d.end())) {
                return true;
            }
        }
        return false;
    }

    static Row classify(Domain d, int lx, int ly, Shared sh, String formX, String formY, List<Domain> otherDomains) {
        int s = Math.max(1, d.start());
        int e = Math.min(lx, d.end());
        if (s > e) {
            return new Row(formX, formY, d, 0, 0.0, "outside_protein", null, null, null);
        }
        int len = e - s + 1;
        int pre = sh.prefix();
        int suf = sh.suffix();
        int suffixStartX = lx - suf + 1;
        int prefixPart = overlap(s, e, 1, pre);
        int suffixPart = suf > 0 ? overlap(s, e, suffixStartX, lx) : 0;
        int retained = prefixPart + suffixPart;
        int specificY = ly - suf - pre;

        String status;
        if (retained == len) {
            boolean spansChange = prefixPart > 0 && suffixPart > 0;
            status = spansChange && specificY > 0 ? "altered" : "retained";
        } else if (retained == 0) {
            status = "lost";
        } else if (prefixPart > 0 && suffixPart > 0) {
            status = "altered";
        } else {
            status = "truncated";
        }

        Integer mappedStart = null;
        Integer mappedEnd = null;
        if (retained > 0) {
            mappedStart = prefixPart > 0 ? s : Math.max(s, suffixStartX) - lx + ly;
            mappedEnd = suffixPart > 0 ? e - lx + ly : Math.min(e, pre);
        }

        Boolean detected = null;
        if (otherDomains != null) {
            detected = false;
            if (mappedStart != null) {
                for (Domain o : otherDomains) {
                    if (o.accession().equals(d.accession()) && overlap(o.start(), o.end(), mappedStart, mappedEnd) > 0) {
                        detected = true;
                        break;
                    }
                }
            }
        }

        return new Row(formX, formY, d, retained, retained / (double) len, status,
                mappedStart, mappedEnd, detected);
    }

    private static int overlap(int a1, int a2, int b1, int b2) {
        int lo = Math.max(a1, b1);
        int hi = Math.min(a2, b2);
        return hi >= lo ? hi - lo + 1 : 0;
    }

    /** "PF00069:truncated_in_skipping;PF07714:lost_in_inclusion", changed domains only. */
    public static String summary(List<Row> rows) {
        StringJoiner j = new StringJoiner(";");
        for (Row r : rows) {
            if (!changed(r)) continue;
            j.add(r.domain().accession() + ":" + r.status() + "_in_" + r.otherForm());
        }
        return j.toString();
    }

    public static boolean changed(Row r) {
        return switch (r.status()) {
            case "altered", "truncated", "lost" -> true;
            default -> false;
        };
    }
}
