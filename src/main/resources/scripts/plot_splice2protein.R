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
  values <- unique(as.character(values))
  stats::setNames(rep(plot_colors, length.out = length(values)), values)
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

plots <- list()

p1_df <- con |>
  count(predicted_consequence, sort = TRUE, name = "count")
plots[["consequence_summary"]] <- ggplot(
  p1_df,
  aes(x = reorder(predicted_consequence, count), y = count, fill = predicted_consequence)
) +
  geom_col(width = 0.76, show.legend = FALSE) + coord_flip() +
  scale_fill_manual(values = colour_values(p1_df$predicted_consequence)) +
  labs(title = "predicted protein consequences", x = NULL, y = "event-transcript predictions") +
  s2p_theme()

p2_df <- con |>
  count(severity, sort = TRUE, name = "count")
plots[["severity_summary"]] <- ggplot(
  p2_df,
  aes(x = reorder(severity, count), y = count, fill = severity)
) +
  geom_col(width = 0.76, show.legend = FALSE) + coord_flip() +
  scale_fill_manual(values = colour_values(p2_df$severity)) +
  labs(title = "consequence severity", x = NULL, y = "event-transcript predictions") +
  s2p_theme()

p3_df <- con |>
  count(event_type, predicted_consequence, name = "count") |>
  group_by(event_type) |>
  mutate(percent = 100 * count / sum(count)) |>
  ungroup()
plots[["consequence_by_event_type"]] <- ggplot(
  p3_df,
  aes(x = event_type, y = percent, fill = predicted_consequence)
) +
  geom_col(width = 0.76) +
  scale_fill_manual(values = colour_values(p3_df$predicted_consequence)) +
  labs(title = "protein consequences by splicing event type", x = "event type", y = "percent", fill = "consequence") +
  s2p_theme() +
  theme(legend.position = "right")

plots[["transcript_ambiguity"]] <- ggplot(candidate_counts, aes(x = candidate_transcripts)) +
  geom_histogram(binwidth = 1, boundary = 0.5, fill = plot_colors[[1]], colour = "white", linewidth = 0.35) +
  labs(title = "compatible transcript ambiguity", x = "compatible transcripts per event", y = "events") +
  s2p_theme()

scatter_df <- con |>
  filter(!is.na(protein_length_difference)) |>
  mutate(abs_protein_length_difference = abs(protein_length_difference))
plots[["dpsi_vs_protein_length_change"]] <- ggplot(
  scatter_df,
  aes(x = dpsi, y = abs_protein_length_difference, colour = event_type)
) +
  geom_point(alpha = 0.78, size = 2.2) +
  scale_colour_manual(values = colour_values(scatter_df$event_type)) +
  labs(title = "splicing magnitude versus protein length change", x = "dpsi", y = "absolute protein length change (aa)", colour = "event type") +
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
  n_events <- nrow(con)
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
    "<div><b>", n_events, "</b><span>consequence rows</span></div>",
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
