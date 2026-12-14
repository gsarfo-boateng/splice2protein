package org.splice2protein.pipeline;

import org.splice2protein.Main;
import org.splice2protein.model.IsoformPair;
import org.splice2protein.model.SpliceEvent;

import java.util.Locale;

/**
 * Records what the caller's dPSI measures and puts it on one common scale.
 *
 * Callers differ in two ways: which isoform their PSI refers to, and which group is
 * subtracted from which. The oriented value reported by Splice2Protein is always the
 * change in usage of form1 from group 1 to group 2 (group2 - group1), where group 1 and
 * group 2 are the first and second condition as given to the caller.
 *
 * Conventions, from each caller's documentation:
 * <ul>
 *   <li>rMATS: IncLevelDifference = mean(IncLevel1) - mean(IncLevel2). The inclusion form
 *       is the target exon (SE), the long exon (A5SS/A3SS), the retained intron (RI), and
 *       for MXE the 1st exon on the + strand but the 2nd exon on the - strand.</li>
 *   <li>SUPPA2: dPSI = PSI(condition 2) - PSI(condition 1). Inclusion is the middle exon (SE),
 *       the form minimising intron length, i.e. the long exon (A5/A3), the exon with the
 *       smallest start coordinate (MX), and the retained intron (RI).</li>
 *   <li>LeafCutter: deltapsi = condition 2 - condition 1 (first group in the groups file is the
 *       baseline). Splice2Protein's projections report inclusion of the skipped exon
 *       (negated skip-junction usage) and usage of the long-exon junction.</li>
 *   <li>Generic TSV: taken from optional dpsi_form and dpsi_direction columns; unknown otherwise.</li>
 * </ul>
 */
public final class DpsiConvention {

    public static final String GROUP2_MINUS_GROUP1 = "group2_minus_group1";
    public static final String GROUP1_MINUS_GROUP2 = "group1_minus_group2";

    private DpsiConvention() {}

    public record Orientation(String dpsiForm, String direction, Double form1DpsiGroup2MinusGroup1) {
        static Orientation unknown() {
            return new Orientation(null, null, null);
        }
    }

    public static Orientation orient(Main.InputFormat format, SpliceEvent event, IsoformPair pair) {
        String type = canonicalType(event.eventType());
        String form;
        String direction;

        switch (format) {
            case rmats -> {
                direction = GROUP1_MINUS_GROUP2;
                form = switch (type) {
                    case "SE" -> "inclusion";
                    case "A5SS", "A3SS" -> "long";
                    case "RI" -> "retained";
                    case "MXE" -> event.strand() == '-' ? "exon2" : "exon1";
                    default -> null;
                };
            }
            case suppa2 -> {
                direction = GROUP2_MINUS_GROUP1;
                form = switch (type) {
                    case "SE" -> "inclusion";
                    case "A5SS", "A3SS" -> "long";
                    case "RI" -> "retained";
                    case "MXE" -> "exon1";
                    default -> null;
                };
            }
            case leafcutter -> {
                direction = GROUP2_MINUS_GROUP1;
                form = switch (type) {
                    case "SE" -> "inclusion";
                    case "A5SS", "A3SS" -> "long";
                    default -> null;
                };
            }
            case generic -> {
                direction = normalizeDirection(event.get("dpsi_direction"));
                form = resolveDeclaredForm(event.get("dpsi_form"), pair);
            }
            default -> {
                return Orientation.unknown();
            }
        }

        if (form == null || direction == null) {
            return new Orientation(form, direction, null);
        }
        if (!form.equals(pair.form1Name()) && !form.equals(pair.form2Name())) {
            return new Orientation(form, direction, null);
        }

        double value = event.dpsi();
        if (!form.equals(pair.form1Name())) value = -value;      // usage of form1 = 1 - usage of form2
        if (direction.equals(GROUP1_MINUS_GROUP2)) value = -value;
        return new Orientation(form, direction, value + 0.0);   // + 0.0 turns -0.0 into 0.0
    }

    private static String canonicalType(String x) {
        String t = x == null ? "" : x.trim().toUpperCase(Locale.ROOT);
        return switch (t) {
            case "MX" -> "MXE";
            case "A5" -> "A5SS";
            case "A3" -> "A3SS";
            default -> t;
        };
    }

    private static String normalizeDirection(String x) {
        if (x == null || x.isBlank()) return null;
        String d = x.trim().toLowerCase(Locale.ROOT).replace('-', '_').replace(' ', '_');
        return switch (d) {
            case "group2_minus_group1", "g2_minus_g1", "condition2_minus_condition1" -> GROUP2_MINUS_GROUP1;
            case "group1_minus_group2", "g1_minus_g2", "condition1_minus_condition2" -> GROUP1_MINUS_GROUP2;
            default -> throw new IllegalArgumentException(
                    "dpsi_direction must be group2_minus_group1 or group1_minus_group2, found: " + x);
        };
    }

    private static String resolveDeclaredForm(String x, IsoformPair pair) {
        if (x == null || x.isBlank()) return null;
        String f = x.trim().toLowerCase(Locale.ROOT);
        if (f.equals("form1")) return pair.form1Name();
        if (f.equals("form2")) return pair.form2Name();
        return f;
    }
}
