package org.splice2protein.plot;

import org.splice2protein.Main;

import java.io.IOException;
import java.io.InputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.util.ArrayList;
import java.util.List;

public final class PlotRunner {
    private PlotRunner() {}

    public static void run(
            Path outDir,
            Main.PlotFormat format,
            String rscriptCommand,
            String palette,
            String colors
    ) throws Exception {
        if (format == Main.PlotFormat.none) return;

        Path script = extractBundledScript();
        Path figDir = outDir.resolve("figures");
        Files.createDirectories(figDir);

        String rscript = (rscriptCommand == null || rscriptCommand.isBlank()) ? "Rscript" : rscriptCommand;
        List<String> command = new ArrayList<>();
        command.add(rscript);
        command.add(script.toString());
        command.add("--input");
        command.add(outDir.toString());
        command.add("--out");
        command.add(figDir.toString());
        command.add("--format");
        command.add(format.name());
        command.add("--palette");
        command.add(palette == null || palette.isBlank() ? "splice2protein" : palette);
        if (colors != null && !colors.isBlank()) {
            command.add("--colors");
            command.add(colors);
        }

        Process process;
        try {
            process = new ProcessBuilder(command).inheritIO().start();
        } catch (IOException e) {
            Files.deleteIfExists(script);
            throw new IllegalArgumentException(
                    "plotting requested but Rscript could not be started; install R or set --rscript <path>"
            );
        }

        int exit = process.waitFor();
        Files.deleteIfExists(script);
        if (exit != 0) {
            throw new IllegalStateException(
                    "plotting failed with exit code " + exit
                            + "; see scripts/plot_splice2protein.R dependencies in docs/plotting.md"
            );
        }
    }

    private static Path extractBundledScript() throws IOException {
        try (InputStream in = PlotRunner.class.getResourceAsStream("/scripts/plot_splice2protein.R")) {
            if (in == null) {
                throw new IOException("bundled plot_splice2protein.R resource was not found");
            }
            Path temp = Files.createTempFile("splice2protein_plot_", ".R");
            Files.copy(in, temp, StandardCopyOption.REPLACE_EXISTING);
            return temp;
        }
    }
}
