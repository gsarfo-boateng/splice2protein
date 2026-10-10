package org.splice2protein.io;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.time.OffsetDateTime;
import java.util.LinkedHashMap;
import java.util.Map;

public final class RunMetadataWriter {

    private RunMetadataWriter() {
    }

    public static void write(Path outDir, Map<String, String> metadata) throws IOException {
        Path file = outDir.resolve("run_metadata.tsv");

        Map<String, String> values = new LinkedHashMap<>();
        values.put("run_timestamp", OffsetDateTime.now().toString());
        values.putAll(metadata);

        try (BufferedWriter writer = Files.newBufferedWriter(file)) {
            writer.write("key\tvalue");
            writer.newLine();

            for (Map.Entry<String, String> entry : values.entrySet()) {
                writer.write(clean(entry.getKey()));
                writer.write('\t');
                writer.write(clean(entry.getValue()));
                writer.newLine();
            }
        }
    }

    private static String clean(String value) {
        if (value == null) return "";
        return value.replace('\t', ' ').replace('\n', ' ').replace('\r', ' ');
    }
}
