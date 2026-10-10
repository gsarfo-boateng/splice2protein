package org.splice2protein.input;

import org.splice2protein.io.GenericTsvParser;
import org.splice2protein.model.SpliceEvent;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import java.util.Locale;
import java.util.stream.Stream;

/** Caller-independent TSV input adapter. */
public class GenericTsvInputAdapter implements SpliceEventInputAdapter {

    @Override
    public String name() {
        return "generic TSV";
    }

    @Override
    public List<SpliceEvent> read(
            Path input,
            double fdrCutoff,
            double dpsiCutoff
    ) throws Exception {

        List<Path> files = discover(input);
        System.err.println("Generic event TSV files discovered: " + files.size());
        System.err.println("Generic coordinate convention: 1-based inclusive");

        List<SpliceEvent> events = new ArrayList<>();

        for (Path file : files) {
            System.err.println("Reading generic events: " + file);
            events.addAll(GenericTsvParser.read(file, fdrCutoff, dpsiCutoff));
        }

        return events;
    }

    private static List<Path> discover(Path input) throws Exception {
        if (Files.isRegularFile(input)) {
            return List.of(input);
        }

        if (!Files.isDirectory(input)) {
            throw new IllegalArgumentException("Input does not exist: " + input);
        }

        List<Path> files = new ArrayList<>();
        try (Stream<Path> stream = Files.walk(input)) {
            stream.filter(Files::isRegularFile)
                    .filter(GenericTsvInputAdapter::looksLikeGenericEventFile)
                    .sorted(Comparator.naturalOrder())
                    .forEach(files::add);
        }

        if (files.isEmpty()) {
            throw new IllegalArgumentException(
                    "No generic event TSV files were found under " + input
                            + ". For directory input, use filenames ending in "
                            + ".s2p.tsv, .splice2protein.tsv, .generic.tsv, or generic_events.tsv."
            );
        }

        return files;
    }

    private static boolean looksLikeGenericEventFile(Path path) {
        String name = path.getFileName().toString().toLowerCase(Locale.ROOT);
        return name.endsWith(".s2p.tsv")
                || name.endsWith(".splice2protein.tsv")
                || name.endsWith(".generic.tsv")
                || name.equals("generic_events.tsv");
    }
}
