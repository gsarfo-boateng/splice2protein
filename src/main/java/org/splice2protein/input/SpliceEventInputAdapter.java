package org.splice2protein.input;

import org.splice2protein.model.SpliceEvent;

import java.nio.file.Path;
import java.util.List;

/**
 * Adapter contract for converting caller-specific splicing results into the
 * canonical SpliceEvent representation used by the rest of Splice2Protein.
 */
public interface SpliceEventInputAdapter {

    String name();

    List<SpliceEvent> read(
            Path input,
            double fdrCutoff,
            double dpsiCutoff
    ) throws Exception;

    default void writeDiagnostics(Path outDir) throws Exception {
        // Most callers do not need projection diagnostics.
    }
}
