package org.splice2protein.input;

import org.splice2protein.Main;
import org.splice2protein.io.RmatsParser;
import org.splice2protein.model.SpliceEvent;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.Stream;

/** rMATS adapter supporting JC/JCEC tables. */
public class RmatsInputAdapter implements SpliceEventInputAdapter {

    private final Main.CountMode countMode;

    public RmatsInputAdapter(Main.CountMode countMode) {
        this.countMode = countMode;
    }

    @Override
    public String name() {
        return "rmats";
    }

    @Override
    public List<SpliceEvent> read(
            Path input,
            double fdrCutoff,
            double dpsiCutoff
    ) throws Exception {

        List<Path> files = discoverInputFiles(input, countMode);
        boolean both = countMode == Main.CountMode.BOTH;
        if (both) {
            // JCEC first, so an event significant in both tables keeps its JCEC statistics.
            files = files.stream()
                    .sorted(Comparator.comparingInt((Path p) -> isJcec(p) ? 0 : 1)
                            .thenComparing(Comparator.naturalOrder()))
                    .toList();
        }
        Set<String> seen = new HashSet<>();
        long duplicates = 0;

        System.err.println("count mode: " + countMode.name().toLowerCase(Locale.ROOT));
        System.err.println("splicing result files discovered: " + files.size());

        List<SpliceEvent> events = new ArrayList<>();

        for (Path file : files) {
            String eventType = eventTypeFromFilename(file.getFileName().toString());
            String comparison = file.getParent().getFileName().toString();

            System.err.println(
                    "reading: " + comparison
                    + " | " + eventType.toLowerCase(Locale.ROOT)
                    + " | " + countTypeFromFilename(file.getFileName().toString()).toLowerCase(Locale.ROOT)
            );

            List<? extends SpliceEvent> fromFile = RmatsParser.read(
                    file,
                    eventType,
                    comparison,
                    fdrCutoff,
                    dpsiCutoff
            );

            if (!both) {
                events.addAll(fromFile);
                continue;
            }
            for (SpliceEvent e : fromFile) {
                String key = file.getParent().toAbsolutePath().normalize() + "\t" + eventType + "\t" + e.id();
                if (seen.add(key)) events.add(e);
                else duplicates++;
            }
        }

        if (both) {
            System.err.println("count mode both: events significant in either JC or JCEC are kept once; "
                    + duplicates + " significant in both kept with their JCEC statistics");
        }

        return events;
    }

    private static List<Path> discoverInputFiles(
            Path root,
            Main.CountMode mode
    ) throws Exception {

        if (Files.isRegularFile(root)) {
            String type = eventTypeFromFilename(root.getFileName().toString());

            if (type == null) {
                throw new IllegalArgumentException(
                        "input file is not a recognized rmats jc/jcec event file: " + root
                );
            }

            return List.of(root);
        }

        if (!Files.isDirectory(root)) {
            throw new IllegalArgumentException("input does not exist: " + root);
        }

        List<Path> all = new ArrayList<>();

        try (Stream<Path> s = Files.walk(root)) {
            s.filter(Files::isRegularFile)
                    .filter(p -> eventTypeFromFilename(p.getFileName().toString()) != null)
                    .sorted()
                    .forEach(all::add);
        }

        if (all.isEmpty()) {
            throw new IllegalArgumentException(
                    "no recognized rmats jc/jcec event files were found under: " + root
            );
        }

        if (mode == Main.CountMode.BOTH) return all;

        if (mode == Main.CountMode.JCEC) {
            return all.stream().filter(RmatsInputAdapter::isJcec).toList();
        }

        if (mode == Main.CountMode.JC) {
            return all.stream().filter(RmatsInputAdapter::isJc).toList();
        }

        // AUTO: group equivalent JC/JCEC files by comparison directory + event type.
        Map<String,List<Path>> groups = new TreeMap<>();

        for (Path p : all) {
            String eventType = eventTypeFromFilename(p.getFileName().toString());
            String key = p.getParent().toAbsolutePath().normalize() + "\t" + eventType;
            groups.computeIfAbsent(key, k -> new ArrayList<>()).add(p);
        }

        List<Path> selected = new ArrayList<>();

        for (List<Path> group : groups.values()) {
            Path jcec = group.stream().filter(RmatsInputAdapter::isJcec).findFirst().orElse(null);
            Path jc = group.stream().filter(RmatsInputAdapter::isJc).findFirst().orElse(null);
            if (jcec != null) selected.add(jcec);
            else if (jc != null) selected.add(jc);
        }

        selected.sort(Comparator.naturalOrder());
        return selected;
    }

    private static boolean isJcec(Path p) {
        return p.getFileName().toString().contains(".MATS.JCEC.txt");
    }

    private static boolean isJc(Path p) {
        String n = p.getFileName().toString();
        return n.contains(".MATS.JC.txt") && !n.contains(".MATS.JCEC.txt");
    }

    private static String countTypeFromFilename(String name) {
        if (name.contains(".MATS.JCEC.txt")) return "JCEC";
        if (name.contains(".MATS.JC.txt")) return "JC";
        return "UNKNOWN";
    }

    private static String eventTypeFromFilename(String name) {
        if (name.equals("SE.MATS.JCEC.txt") || name.equals("SE.MATS.JC.txt")) return "SE";
        if (name.equals("A5SS.MATS.JCEC.txt") || name.equals("A5SS.MATS.JC.txt")) return "A5SS";
        if (name.equals("A3SS.MATS.JCEC.txt") || name.equals("A3SS.MATS.JC.txt")) return "A3SS";
        if (name.equals("MXE.MATS.JCEC.txt") || name.equals("MXE.MATS.JC.txt")) return "MXE";
        if (name.equals("RI.MATS.JCEC.txt") || name.equals("RI.MATS.JC.txt")) return "RI";
        return null;
    }
}
