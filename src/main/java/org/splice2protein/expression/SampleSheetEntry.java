package org.splice2protein.expression;

import java.nio.file.Path;

public record SampleSheetEntry(
        String comparison,
        String group,
        String sample,
        Path quantSf
) {}
