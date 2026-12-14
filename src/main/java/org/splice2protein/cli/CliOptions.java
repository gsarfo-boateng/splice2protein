package org.splice2protein.cli;

import org.splice2protein.Main;

import java.io.PrintStream;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.Locale;
import java.util.Map;
import java.util.Set;

public final class CliOptions {

    private static final Set<String> VALUE_OPTIONS = Set.of(
            "--gtf",
            "--fasta",
            "--input",
            "-i",
            "--format",
            "--count-mode",
            "--out",
            "--fdr",
            "--dpsi",
            "--leafcutter-dpsi",
            "--transcript-priority",
            "--sample-sheet",
            "--salmon-dir",
            "--min-tpm",
            "--min-replicates",
            "--interpro",
            "--domains",
            "--hmmer-domtbl",
            "--domain-databases",
            "--plot-format",
            "--plot-palette",
            "--plot-colors",
            "--comparison-name",
            "--suppa-pvalue-mode",
            "--rscript",
            "--structure-format",
            "--structure-min-aa",
            "--structure-seeds",
            "--alphafold-results"
    );

    private static final Set<String> FLAG_OPTIONS = Set.of(
            "--structure-prep",
            "--structure-include-nmd"
    );

    private Path gtf;
    private Path fasta;
    private Path input;
    private Path out;
    private Path sampleSheet;
    private Path salmonDir;
    private Path interpro;
    private Path domains;
    private Path hmmerDomtbl;
    private String domainDatabases = "Pfam";
    private Path alphafoldResults;

    private Main.InputFormat format = Main.InputFormat.rmats;
    private Main.CountMode countMode = Main.CountMode.AUTO;
    private Main.SuppaPvalueMode suppaPvalueMode = Main.SuppaPvalueMode.BH;
    private Main.TranscriptPriorityMode transcriptPriority = Main.TranscriptPriorityMode.ALL;
    private Main.PlotFormat plotFormat = Main.PlotFormat.none;
    private Main.StructureFormat structureFormat = Main.StructureFormat.both;

    private double fdr = 0.05;
    private double dpsi = 0.10;
    private Double leafcutterDpsi = null;
    private double minTpm = 1.0;
    private int minReplicates = 2;
    private int structureMinAa = 30;
    private int structureSeeds = 1;

    private String rscript = "Rscript";
    private String plotPalette = "splice2protein";
    private String plotColors = "";
    private String comparisonName = "";
    private boolean structurePrep;
    private boolean structureIncludeNmd;
    private boolean help;
    private boolean version;
    private boolean citation;

    private CliOptions() {
    }

    public static CliOptions parse(String[] args) {
        CliOptions out = new CliOptions();
        Map<String, String> values = new HashMap<>();

        for (int i = 0; i < args.length; i++) {
            String arg = args[i];

            if (arg.equals("-h") || arg.equals("--help")) {
                out.help = true;
                continue;
            }

            if (arg.equals("-V") || arg.equals("--version")) {
                out.version = true;
                continue;
            }

            if (arg.equals("--citation")) {
                out.citation = true;
                continue;
            }

            if (FLAG_OPTIONS.contains(arg)) {
                if (arg.equals("--structure-prep")) out.structurePrep = true;
                if (arg.equals("--structure-include-nmd")) out.structureIncludeNmd = true;
                continue;
            }

            String key;
            String value;

            int equals = arg.indexOf('=');
            if (equals > 0) {
                key = arg.substring(0, equals);
                value = arg.substring(equals + 1);
                if (FLAG_OPTIONS.contains(key)) {
                    boolean b = parseBoolean(value, key);
                    if (key.equals("--structure-prep")) out.structurePrep = b;
                    if (key.equals("--structure-include-nmd")) out.structureIncludeNmd = b;
                    continue;
                }
            } else {
                key = arg;
                if (!VALUE_OPTIONS.contains(key)) {
                    throw new IllegalArgumentException("unknown option: " + arg);
                }
                if (i + 1 >= args.length) {
                    throw new IllegalArgumentException("missing value for " + key);
                }
                value = args[++i];
            }

            if (!VALUE_OPTIONS.contains(key)) {
                throw new IllegalArgumentException("unknown option: " + key);
            }

            if (key.equals("-i")) key = "--input";
            values.put(key, value);
        }

        if (out.help || out.version || out.citation) return out;

        out.gtf = path(values.get("--gtf"));
        out.fasta = path(values.get("--fasta"));
        out.input = path(values.get("--input"));
        out.out = path(values.get("--out"));
        out.sampleSheet = path(values.get("--sample-sheet"));
        out.salmonDir = path(values.get("--salmon-dir"));
        out.interpro = path(values.get("--interpro"));
        out.domains = path(values.get("--domains"));
        out.hmmerDomtbl = path(values.get("--hmmer-domtbl"));
        if (values.containsKey("--domain-databases")) out.domainDatabases = values.get("--domain-databases").trim();
        out.alphafoldResults = path(values.get("--alphafold-results"));

        if (values.containsKey("--format")) {
            out.format = parseEnum(Main.InputFormat.class, values.get("--format"), "--format");
        }
        if (values.containsKey("--count-mode")) {
            out.countMode = parseEnum(Main.CountMode.class, values.get("--count-mode"), "--count-mode");
        }
        if (values.containsKey("--suppa-pvalue-mode")) {
            out.suppaPvalueMode = parseEnum(
                    Main.SuppaPvalueMode.class,
                    values.get("--suppa-pvalue-mode").replace('-', '_'),
                    "--suppa-pvalue-mode"
            );
        }
        if (values.containsKey("--transcript-priority")) {
            out.transcriptPriority = parseEnum(
                    Main.TranscriptPriorityMode.class,
                    values.get("--transcript-priority"),
                    "--transcript-priority"
            );
        }
        if (values.containsKey("--plot-format")) {
            out.plotFormat = parseEnum(Main.PlotFormat.class, values.get("--plot-format"), "--plot-format");
        }
        if (values.containsKey("--structure-format")) {
            out.structureFormat = parseEnum(
                    Main.StructureFormat.class,
                    values.get("--structure-format"),
                    "--structure-format"
            );
        }

        out.fdr = parseDouble(values.get("--fdr"), out.fdr, "--fdr");
        out.dpsi = parseDouble(values.get("--dpsi"), out.dpsi, "--dpsi");
        if (values.containsKey("--leafcutter-dpsi")) {
            out.leafcutterDpsi = parseDouble(values.get("--leafcutter-dpsi"), 0.0, "--leafcutter-dpsi");
        }
        out.minTpm = parseDouble(values.get("--min-tpm"), out.minTpm, "--min-tpm");
        out.minReplicates = parseInt(values.get("--min-replicates"), out.minReplicates, "--min-replicates");
        out.structureMinAa = parseInt(values.get("--structure-min-aa"), out.structureMinAa, "--structure-min-aa");
        out.structureSeeds = parseInt(values.get("--structure-seeds"), out.structureSeeds, "--structure-seeds");

        if (values.containsKey("--rscript")) out.rscript = values.get("--rscript");
        if (values.containsKey("--plot-palette")) out.plotPalette = values.get("--plot-palette").trim().toLowerCase(Locale.ROOT);
        if (values.containsKey("--plot-colors")) out.plotColors = values.get("--plot-colors").trim();
        if (values.containsKey("--comparison-name")) out.comparisonName = values.get("--comparison-name").trim();

        return out;
    }

    public void validate() {
        require(gtf, "--gtf");
        require(fasta, "--fasta");
        require(input, "--input");
        require(out, "--out");

        if (fdr < 0 || fdr > 1) throw new IllegalArgumentException("--fdr must be between 0 and 1");
        if (dpsi < 0) throw new IllegalArgumentException("--dpsi must be >= 0");
        if (leafcutterDpsi != null && leafcutterDpsi < 0) throw new IllegalArgumentException("--leafcutter-dpsi must be >= 0");
        if (minTpm < 0) throw new IllegalArgumentException("--min-tpm must be >= 0");
        if (minReplicates < 1) throw new IllegalArgumentException("--min-replicates must be >= 1");
        if (structureMinAa < 1) throw new IllegalArgumentException("--structure-min-aa must be >= 1");
        if (structureSeeds < 1 || structureSeeds > 100) throw new IllegalArgumentException("--structure-seeds must be between 1 and 100");
        if (!Set.of("splice2protein", "okabe_ito", "viridis", "custom").contains(plotPalette)) {
            throw new IllegalArgumentException(
                    "--plot-palette must be one of: splice2protein, okabe_ito, viridis, custom"
            );
        }
        if ("custom".equals(plotPalette) && plotColors.isBlank()) {
            throw new IllegalArgumentException("--plot-palette custom requires --plot-colors");
        }
        if (!plotColors.isBlank()) {
            for (String color : plotColors.split(",")) {
                if (!color.trim().matches("#[0-9A-Fa-f]{6}")) {
                    throw new IllegalArgumentException(
                            "--plot-colors expects comma-separated #RRGGBB values; invalid color: " + color.trim()
                    );
                }
            }
        }

        if (transcriptPriority == Main.TranscriptPriorityMode.EXPRESSION && sampleSheet == null) {
            throw new IllegalArgumentException("--transcript-priority expression requires --sample-sheet");
        }
        if (salmonDir != null && sampleSheet == null) {
            throw new IllegalArgumentException("--salmon-dir requires --sample-sheet");
        }
        for (Path f : new Path[]{domains, hmmerDomtbl}) {
            if (f != null && !java.nio.file.Files.isRegularFile(f)) {
                throw new IllegalArgumentException("domain file not found: " + f);
            }
        }
        if (alphafoldResults != null && !structurePrep) {
            throw new IllegalArgumentException(
                    "--alphafold-results requires --structure-prep so the result manifest can be generated"
            );
        }
    }

    public static void printHelp(PrintStream out) {
        out.println("splice2protein " + Main.VERSION);
        out.println();
        out.println("predict transcript and protein consequences of alternative-splicing events.");
        out.println();
        out.println("usage:");
        out.println("  splice2protein --input <path> --gtf <file> --fasta <file> --out <dir> [options]");
        out.println();
        out.println("required:");
        out.println("  -i, --input <path>            caller-specific result file/directory");
        out.println("      --gtf <file>              transcript annotation gtf");
        out.println("      --fasta <file>            reference genome fasta");
        out.println("      --out <dir>               output directory");
        out.println();
        out.println("input:");
        out.println("      --format <format>          rmats, leafcutter, suppa2, or generic [rmats]");
        out.println("      --count-mode <mode>        rmats only: auto, jcec, jc, or both [auto]");
        out.println("      --comparison-name <label>  optional comparison label; useful for leafcutter");
        out.println("      --suppa-pvalue-mode <mode> bh or as_is [bh]; use as_is for already corrected SUPPA2 p-values");
        out.println("                                 leafcutter projects unambiguous SE/A3SS/A5SS clusters only");
        out.println("                                 suppa2 supports SE/A3SS/A5SS/MXE/RI local-event .dpsi files");
        out.println();
        out.println("filtering:");
        out.println("      --fdr <number>             fdr cutoff [0.05]");
        out.println("      --dpsi <number>            absolute delta psi cutoff [0.10]");
        out.println("      --leafcutter-dpsi <number> cutoff for leafcutter projections, whose junction-usage dpsi");
        out.println("                                 is on a smaller scale than exon psi [--dpsi]");
        out.println();
        out.println("transcript prioritization:");
        out.println("      --transcript-priority <mode>");
        out.println("                                 all, primary, expression, annotation, top3 [all]");
        out.println("      --sample-sheet <file>      comparison/group/sample mapping for salmon");
        out.println("      --salmon-dir <dir>         salmon root containing <sample>/quant.sf");
        out.println("      --min-tpm <number>         tpm threshold [1.0]");
        out.println("      --min-replicates <int>     replicates required at threshold [2]");
        out.println();
        out.println("plotting:");
        out.println("      --plot-format <format>     none, svg, pdf, png, html, or all [none]");
        out.println("      --plot-palette <name>      splice2protein, okabe_ito, viridis, custom [splice2protein]");
        out.println("      --plot-colors <hex,...>    comma-separated colors for --plot-palette custom");
        out.println("      --rscript <path>           rscript executable [Rscript]");
        out.println("                                 requires r packages ggplot2, readr, dplyr");
        out.println();
        out.println("structure prediction preparation:");
        out.println("      --structure-prep           write structure candidates and alphafold inputs");
        out.println("      --structure-format <mode>  fasta, alphafold3, or both [both]");
        out.println("      --structure-min-aa <int>   minimum length for both protein forms [30]");
        out.println("      --structure-seeds <int>    model seeds per alphafold 3 job (seeds 1..n) [1]");
        out.println("      --structure-include-nmd    include predicted nmd events as low-priority candidates");
        out.println("      --alphafold-results <dir>  import alphafold 3 confidence outputs after preparation");
        out.println();
        out.println("optional annotation:");
        out.println("      --domains <file>           domains on annotated proteins, keyed by transcript or protein id");
        out.println("                                 (ensembl biomart export or long table); writes domain_impact.tsv");
        out.println("      --interpro <file>          interproscan tsv of this run's predicted_proteins.fasta;");
        out.println("                                 normalized to domain_hits.tsv and used for domain_impact.tsv");
        out.println("      --hmmer-domtbl <file>      hmmscan/hmmsearch --domtblout of predicted_proteins.fasta");
        out.println("      --domain-databases <list>  member databases to assess, comma-separated, or all [Pfam]");
        out.println();
        out.println("other:");
        out.println("  -h, --help                     show help");
        out.println("  -V, --version                  show version");
        out.println("      --citation                 show software citation and exit");
        out.println();
        out.println("runtime dependencies: java 17 or newer. no third-party java libraries required.");
        out.println("plotting is optional and uses the bundled r script through rscript.");
        out.println("alphafold is never bundled or executed by splice2protein; inputs and summaries are handled only.");
    }

    private static void require(Path value, String option) {
        if (value == null) throw new IllegalArgumentException("missing required option: " + option);
    }

    private static Path path(String value) {
        return value == null || value.isBlank() ? null : Path.of(value);
    }

    private static double parseDouble(String value, double defaultValue, String option) {
        if (value == null) return defaultValue;
        try { return Double.parseDouble(value); }
        catch (NumberFormatException e) { throw new IllegalArgumentException(option + " expects a number: " + value); }
    }

    private static int parseInt(String value, int defaultValue, String option) {
        if (value == null) return defaultValue;
        try { return Integer.parseInt(value); }
        catch (NumberFormatException e) { throw new IllegalArgumentException(option + " expects an integer: " + value); }
    }

    private static boolean parseBoolean(String value, String option) {
        if ("true".equalsIgnoreCase(value)) return true;
        if ("false".equalsIgnoreCase(value)) return false;
        throw new IllegalArgumentException(option + " expects true or false: " + value);
    }

    private static <E extends Enum<E>> E parseEnum(Class<E> type, String value, String option) {
        String normalized = value.trim();
        for (E candidate : type.getEnumConstants()) {
            if (candidate.name().equalsIgnoreCase(normalized)) return candidate;
        }
        StringBuilder allowed = new StringBuilder();
        for (E candidate : type.getEnumConstants()) {
            if (allowed.length() > 0) allowed.append(", ");
            allowed.append(candidate.name().toLowerCase(Locale.ROOT));
        }
        throw new IllegalArgumentException(option + " must be one of: " + allowed);
    }

    public Path gtf() { return gtf; }
    public Path fasta() { return fasta; }
    public Path input() { return input; }
    public Path out() { return out; }
    public Path sampleSheet() { return sampleSheet; }
    public Path salmonDir() { return salmonDir; }
    public Path interpro() { return interpro; }
    public Path domains() { return domains; }
    public Path hmmerDomtbl() { return hmmerDomtbl; }
    public String domainDatabases() { return domainDatabases; }
    public Path alphafoldResults() { return alphafoldResults; }
    public Main.InputFormat format() { return format; }
    public Main.CountMode countMode() { return countMode; }
    public Main.SuppaPvalueMode suppaPvalueMode() { return suppaPvalueMode; }
    public Main.TranscriptPriorityMode transcriptPriority() { return transcriptPriority; }
    public Main.PlotFormat plotFormat() { return plotFormat; }
    public Main.StructureFormat structureFormat() { return structureFormat; }
    public double fdr() { return fdr; }
    public double dpsi() { return dpsi; }
    public Double leafcutterDpsi() { return leafcutterDpsi; }

    /** The |dpsi| cutoff applied to this run: --leafcutter-dpsi for LeafCutter input when given, else --dpsi. */
    public double effectiveDpsi() {
        return format == Main.InputFormat.leafcutter && leafcutterDpsi != null ? leafcutterDpsi : dpsi;
    }
    public double minTpm() { return minTpm; }
    public int minReplicates() { return minReplicates; }
    public int structureMinAa() { return structureMinAa; }
    public int structureSeeds() { return structureSeeds; }
    public String rscript() { return rscript; }
    public String plotPalette() { return plotPalette; }
    public String plotColors() { return plotColors; }
    public String comparisonName() { return comparisonName; }
    public boolean structurePrep() { return structurePrep; }
    public boolean structureIncludeNmd() { return structureIncludeNmd; }
    public boolean help() { return help; }
    public boolean version() { return version; }
    public boolean citation() { return citation; }
}
