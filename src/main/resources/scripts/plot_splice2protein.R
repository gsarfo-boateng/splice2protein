#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("package 'ggplot2' is required")
  if (!requireNamespace("readr", quietly = TRUE)) stop("package 'readr' is required")
  if (!requireNamespace("dplyr", quietly = TRUE)) stop("package 'dplyr' is required")
})

library(ggplot2)
library(readr)
library(dplyr)

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default = NULL) {
  i <- match(name, args)
  if (is.na(i)) return(default)
  if (i == length(args)) stop("missing value for ", name)
  args[[i + 1]]
}

input_dir <- get_arg("--input")
out_dir <- get_arg("--out", file.path(input_dir, "figures"))
format_out <- tolower(get_arg("--format", "svg"))
palette_name <- tolower(get_arg("--palette", "splice2protein"))
custom_colors <- get_arg("--colors", "")

if (is.null(input_dir)) stop("--input is required")
if (!format_out %in% c("svg", "pdf", "png", "html", "all")) {
  stop("--format must be one of: svg, pdf, png, html, all")
}

palettes <- list(
  splice2protein = c("#2563EB", "#14B8A6", "#F59E0B", "#E11D48", "#7C3AED", "#0891B2", "#65A30D", "#EA580C", "#64748B"),
  okabe_ito = c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#000000"),
  viridis = c("#440154", "#46327E", "#365C8D", "#277F8E", "#1FA187", "#4AC16D", "#A0DA39", "#FDE725")
)

if (palette_name == "custom") {
  plot_colors <- trimws(strsplit(custom_colors, ",", fixed = TRUE)[[1]])
  if (!length(plot_colors) || any(!grepl("^#[0-9A-Fa-f]{6}$", plot_colors))) {
    stop("--colors must be a comma-separated list of #RRGGBB colors when --palette custom is used")
  }
} else {
  if (!palette_name %in% names(palettes)) {
    stop("--palette must be one of: splice2protein, okabe_ito, viridis, custom")
  }
  plot_colors <- palettes[[palette_name]]
}

colour_values <- function(values) {
  values <- sort(unique(as.character(values)))
  if (length(values) > length(plot_colors)) {
    warning("more categories (", length(values), ") than palette colours (", length(plot_colors), "); colours repeat")
  }
  stats::setNames(rep(plot_colors, length.out = length(values)), values)
}

# Fixed colours, so a consequence or severity has the same colour in every figure and run.
# Consequences are grouped by severity: high = reds/browns, moderate = blues/purples,
# low = greys. --palette applies to event types and the report accent only.
consequence_colors <- c(
  predicted_nmd = "#67001F",
  frameshift = "#B2182B",
  in_frame_premature_stop = "#D6604D",
  start_codon_disruption = "#F4A582",
  possible_stop_loss_or_extended_orf = "#8C510A",
  in_frame_deletion = "#2166AC",
  in_frame_insertion = "#4393C3",
  in_frame_substitution = "#5E3C99",
  in_frame_sequence_change = "#92C5DE",
  altered_protein_sequence = "#B2ABD2",
  no_predicted_protein_change = "#636363",
  utr_only = "#A6A6A6",
  noncoding_transcript = "#D9D9D9"
)
severity_levels <- c("high", "moderate", "low", "unclassified")
severity_colors <- c(high = "#B2182B", moderate = "#F4A582", low = "#92C5DE", unclassified = "#BDBDBD")

fixed_values <- function(values, map) {
  values <- unique(as.character(values))
  extra <- setdiff(values, names(map))
  c(map, stats::setNames(rep("#000000", length(extra)), extra))
}

s2p_theme <- function() {
  theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 13),
      axis.title = element_text(size = 10.5),
      axis.text = element_text(colour = "#30343B"),
      legend.title = element_text(face = "bold"),
      legend.key.height = grid::unit(0.45, "cm")
    )
}

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

consequence_file <- file.path(input_dir, "splice_protein_consequences.tsv")
priority_file <- file.path(input_dir, "transcript_prioritization.tsv")
if (!file.exists(consequence_file)) stop("missing: ", consequence_file)
if (!file.exists(priority_file)) stop("missing: ", priority_file)

con <- read_tsv(consequence_file, show_col_types = FALSE, progress = FALSE)
pri <- read_tsv(priority_file, show_col_types = FALSE, progress = FALSE)

names(con) <- tolower(names(con))
names(pri) <- tolower(names(pri))

required_con <- c("comparison", "event_type", "event_id", "predicted_consequence", "severity", "dpsi")
missing_con <- setdiff(required_con, names(con))
if (length(missing_con)) stop("consequence table missing columns: ", paste(missing_con, collapse = ", "))

key <- paste(pri$comparison, pri$event_type, pri$event_id, sep = "\t")
candidate_counts <- data.frame(key = key) |>
  count(key, name = "candidate_transcripts")

# One row per event: its top-ranked selected transcript. In --transcript-priority all/top3,
# events in genes with many isoforms would otherwise be counted several times.
con$event_key <- paste(con$comparison, con$event_type, con$event_id, sep = "\t")
if ("transcript_priority_rank" %in% names(con)) {
  ev <- con |>
    group_by(event_key) |>
    slice_min(transcript_priority_rank, n = 1, with_ties = FALSE) |>
    ungroup()
} else {
  ev <- con |> distinct(event_key, .keep_all = TRUE)
}
mode_note <- paste0(
  "n = ", nrow(ev), " events",
  if ("priority_mode" %in% names(con)) paste0("; priority mode: ", paste(unique(con$priority_mode), collapse = ", ")) else ""
)
integer_breaks <- function(lims) {
  b <- pretty(lims)
  b[b == round(b)]
}
count_label <- "events (top-ranked transcript per event)"

plots <- list()

p1_df <- ev |>
  count(predicted_consequence, sort = TRUE, name = "count")
plots[["consequence_summary"]] <- ggplot(
  p1_df,
  aes(x = reorder(predicted_consequence, count), y = count, fill = predicted_consequence)
) +
  geom_col(width = 0.76, show.legend = FALSE, colour = "#4D4D4D", linewidth = 0.25) + coord_flip() +
  scale_fill_manual(values = fixed_values(p1_df$predicted_consequence, consequence_colors)) +
  labs(title = "predicted protein consequences", subtitle = mode_note, x = NULL, y = count_label) +
  s2p_theme()

p2_df <- ev |>
  count(severity, name = "count") |>
  mutate(severity = factor(severity, levels = rev(union(severity_levels, unique(severity)))))
plots[["severity_summary"]] <- ggplot(
  p2_df,
  aes(x = severity, y = count, fill = severity)
) +
  geom_col(width = 0.76, show.legend = FALSE, colour = "#4D4D4D", linewidth = 0.25) + coord_flip() +
  scale_fill_manual(values = fixed_values(levels(p2_df$severity), severity_colors)) +
  labs(title = "consequence severity", subtitle = mode_note, x = NULL, y = count_label) +
  s2p_theme()

p3_df <- ev |>
  count(event_type, predicted_consequence, name = "count") |>
  group_by(event_type) |>
  mutate(percent = 100 * count / sum(count)) |>
  ungroup()
# One small bar chart per event type, consequences named on the shared axis, so that
# categories are told apart by position and label, not by colour alone.
p3_df <- p3_df |>
  mutate(predicted_consequence = factor(
    predicted_consequence,
    levels = rev(union(names(consequence_colors), unique(as.character(predicted_consequence))))
  ))
n_by_type <- ev |> count(event_type, name = "n")
p3_df <- p3_df |>
  left_join(n_by_type, by = "event_type") |>
  mutate(panel = paste0(event_type, " (n = ", n, ")"))
plots[["consequence_by_event_type"]] <- ggplot(
  p3_df,
  aes(x = predicted_consequence, y = percent, fill = predicted_consequence)
) +
  geom_col(width = 0.76, show.legend = FALSE, colour = "#4D4D4D", linewidth = 0.25) + coord_flip() +
  facet_wrap(~panel, nrow = 1) +
  scale_fill_manual(values = fixed_values(levels(p3_df$predicted_consequence), consequence_colors)) +
  scale_x_discrete(drop = TRUE) +
  scale_y_continuous(limits = c(0, 100), breaks = c(0, 50, 100)) +
  labs(title = "protein consequences by splicing event type", subtitle = mode_note,
       x = NULL, y = "percent of events of that type") +
  s2p_theme() +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
        panel.spacing.x = grid::unit(0.6, "lines"))

plots[["transcript_ambiguity"]] <- ggplot(candidate_counts, aes(x = candidate_transcripts)) +
  geom_histogram(binwidth = 1, boundary = 0.5, fill = plot_colors[[1]], colour = "white", linewidth = 0.35) +
  scale_x_continuous(breaks = integer_breaks) +
  scale_y_continuous(breaks = integer_breaks) +
  labs(title = "compatible transcript ambiguity", subtitle = paste0("n = ", nrow(candidate_counts), " events"),
       x = "compatible transcripts per event", y = "events") +
  s2p_theme()

# Prefer the oriented dPSI (form1 usage, group2 - group1), which has one sign convention for
# every caller; fall back to the caller's own dpsi only if no row has it.
has_oriented <- "form1_dpsi_group2_minus_group1" %in% names(ev) &&
  any(!is.na(suppressWarnings(as.numeric(ev$form1_dpsi_group2_minus_group1))))
scatter_df <- ev |>
  mutate(
    x_dpsi = if (has_oriented) suppressWarnings(as.numeric(form1_dpsi_group2_minus_group1)) else dpsi,
    abs_protein_length_difference = abs(protein_length_difference)
  )
n_before <- nrow(scatter_df)
scatter_df <- scatter_df |> filter(!is.na(x_dpsi), !is.na(abs_protein_length_difference))
if (nrow(scatter_df) < n_before) {
  message("[splice2protein plot] dpsi scatter: ", n_before - nrow(scatter_df),
          " event(s) without an oriented dpsi or a translated protein were left out")
}
x_label <- if (has_oriented) "change in form1 usage, group 2 - group 1" else "dpsi (caller's own sign convention)"
plots[["dpsi_vs_protein_length_change"]] <- ggplot(
  scatter_df,
  aes(x = x_dpsi, y = abs_protein_length_difference, colour = event_type)
) +
  geom_vline(xintercept = 0, colour = "#BDBDBD", linewidth = 0.4) +
  geom_point(alpha = 0.78, size = 2.2) +
  scale_colour_manual(values = colour_values(scatter_df$event_type)) +
  labs(title = "splicing change versus protein length change",
       subtitle = paste0("n = ", nrow(scatter_df), " of ", nrow(ev), " events plotted",
                         sub("^n = [0-9]+ events", "", mode_note)),
       x = x_label, y = "absolute protein length change (aa)", colour = "event type") +
  s2p_theme()

save_plot <- function(name, plot, ext) {
  file <- file.path(out_dir, paste0(name, ".", ext))
  if (ext == "pdf") {
    if (capabilities("cairo")) {
      ggsave(file, plot, width = 8.5, height = 5.5, device = cairo_pdf)
    } else {
      ggsave(file, plot, width = 8.5, height = 5.5, device = pdf)
    }
  } else if (ext == "png") {
    ggsave(file, plot, width = 8.5, height = 5.5, dpi = 300, device = png)
  } else if (ext == "svg") {
    ggsave(file, plot, width = 8.5, height = 5.5, device = grDevices::svg)
  }
  message("[splice2protein plot] wrote ", file)
}

html_escape <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

svg_fragment <- function(plot) {
  tmp <- tempfile(fileext = ".svg")
  ggsave(tmp, plot, width = 8.5, height = 5.5, device = grDevices::svg)
  x <- readLines(tmp, warn = FALSE)
  unlink(tmp)
  start <- grep("<svg", x, fixed = TRUE)[1]
  if (is.na(start)) return("")
  paste(x[start:length(x)], collapse = "\n")
}

write_html <- function() {
  n_rows <- nrow(con)
  n_events <- nrow(ev)
  n_candidates <- nrow(pri)
  n_genes <- if ("gene_symbol" %in% names(con)) length(unique(con$gene_symbol)) else NA_integer_
  n_ready <- NA_integer_
  structure_file <- file.path(input_dir, "structure", "structure_candidates.tsv")
  if (file.exists(structure_file)) {
    s <- read_tsv(structure_file, show_col_types = FALSE, progress = FALSE)
    names(s) <- tolower(names(s))
    if ("structure_ready" %in% names(s)) n_ready <- sum(s$structure_ready %in% c(TRUE, "true"), na.rm = TRUE)
  }

  cards <- paste0(
    "<div class='cards'>",
    "<div><b>", n_events, "</b><span>events</span></div>",
    "<div><b>", n_rows, "</b><span>event-transcript rows</span></div>",
    "<div><b>", n_candidates, "</b><span>transcript candidates</span></div>",
    "<div><b>", n_genes, "</b><span>genes</span></div>",
    if (!is.na(n_ready)) paste0("<div><b>", n_ready, "</b><span>structure-ready events</span></div>") else "",
    "</div>"
  )

  sections <- unlist(lapply(names(plots), function(nm) {
    c("<section><h2>", gsub("_", " ", nm), "</h2>", svg_fragment(plots[[nm]]), "</section>")
  }))

  html <- c(
    "<!doctype html><html><head><meta charset='utf-8'>",
    "<meta name='viewport' content='width=device-width, initial-scale=1'>",
    "<title>splice2protein report</title>",
    paste0("<style>:root{--accent:", plot_colors[[1]], ";}body{font-family:Arial,sans-serif;max-width:1200px;margin:30px auto;padding:0 18px;color:#222}h1,h2{text-transform:lowercase}h1{border-bottom:3px solid var(--accent);padding-bottom:9px}.cards{display:flex;gap:12px;flex-wrap:wrap;margin:18px 0 28px}.cards div{border:1px solid #ddd;border-top:4px solid var(--accent);border-radius:8px;padding:14px 18px;min-width:160px}.cards b{display:block;font-size:24px}.cards span{font-size:13px;color:#555}section{margin:34px 0}svg{width:100%;height:auto;border:1px solid #eee}.note{font-size:13px;color:#555}</style>"),
    "</head><body>",
    "<h1>splice2protein report</h1>",
    "<p class='note'>generated from splice2protein result tables; biological identifiers retain their source case.</p>",
    cards,
    sections,
    "</body></html>"
  )
  file <- file.path(out_dir, "splice2protein_report.html")
  writeLines(html, file, useBytes = TRUE)
  message("[splice2protein plot] wrote ", file)
}

if (format_out == "all") {
  for (nm in names(plots)) {
    save_plot(nm, plots[[nm]], "svg")
    save_plot(nm, plots[[nm]], "pdf")
    save_plot(nm, plots[[nm]], "png")
  }
  write_html()
} else if (format_out == "html") {
  write_html()
} else {
  for (nm in names(plots)) save_plot(nm, plots[[nm]], format_out)
}

message("[splice2protein plot] finished")
