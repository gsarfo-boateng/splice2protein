# plotting

splice2protein includes an optional companion r plotting layer. the java core remains dependency-free.

## automatic plotting

add one of:

```bash
--plot-format svg
--plot-format pdf
--plot-format png
--plot-format html
--plot-format all
```

example:

```bash
java -jar target/splice2protein.jar \
  --input results/rmats \
  --gtf annotation.gtf \
  --fasta genome.fa \
  --out results/splice2protein \
  --plot-format svg
```

`--plot-format all` writes svg, pdf, png, and a standalone html report.

## palettes and custom colors

built-in palettes are:

```text
splice2protein
okabe_ito
viridis
```

example:

```bash
--plot-format all \
--plot-palette okabe_ito
```

for a user-defined palette:

```bash
--plot-palette custom \
--plot-colors "#1F77B4,#FF7F0E,#2CA02C,#D62728,#9467BD"
```

custom colors must be comma-separated six-digit hexadecimal colors. the palette is recycled when a plot contains more categories than supplied colors.

required r packages:

```r
install.packages(c("ggplot2", "readr", "dplyr"))
```

if `Rscript` is not on `PATH`, use:

```bash
--rscript /path/to/Rscript
```

## direct plotting

plots can be regenerated without rerunning the java analysis:

```bash
Rscript scripts/plot_splice2protein.R \
  --input results/splice2protein \
  --out results/splice2protein/figures \
  --format pdf
```

## generated figures

```text
consequence_summary
severity_summary
consequence_by_event_type
transcript_ambiguity
dpsi_vs_protein_length_change
```

for `html`, the same plots are embedded into:

```text
splice2protein_report.html
```

biological identifiers retain source case. consequence categories, headers, and most generated labels use lowercase. canonical event labels remain uppercase as `SE`, `MXE`, `RI`, `A3SS`, and `A5SS`.
