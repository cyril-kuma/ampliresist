#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Nextflow stages bin/ onto PATH inside the task, so resolve our own location to
# source the shared preamble (_setup.R -> _pipeline_paths.R) that sits alongside.
# ---------------------------------------------------------------------------
local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  assign("NR_BIN", dirname(normalizePath(f[1])), envir = .GlobalEnv)
})
source(file.path(NR_BIN, "_setup.R"))

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(reshape2)
})

# The run output directory is supplied by _setup.R (run_paths / run_output_dir),
# which Nextflow populates from NANORAVE_RUN_OUTPUT_DIR. The old filesystem-walk
# discovery (nr_resolve_run_dir + home_dir) is gone.
run_name_current <- MinION_run_name

run_paths <- run_paths[file.exists(run_paths)]
if (length(run_paths) == 0) {
  stop("Run output directory does not exist for: ", run_name_current)
}

# Output directories (04_summary block). Only plots are written here: the tables
# they are drawn from are published once, in 01_coverage_qc/ and 03_frequencies/.
in_paths <- nr_block_paths(run_paths[[1]])
summary_root <- in_paths$geno_summarised
summary_cov_plot_dir <- file.path(summary_root, "coverage", "plots")
summary_tab_plot_dir <- file.path(summary_root, "tables", "plots")

# Created even when nothing is plottable: 04_summary is a declared process output.
for (d in c(summary_cov_plot_dir, summary_tab_plot_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

read_tables <- function(dir, pattern) {
  files <- list.files(dir, pattern = pattern, full.names = TRUE)
  bind_rows(lapply(files, read.csv, stringsAsFactors = FALSE))
}

# -------------------------
# Coverage plot
# -------------------------
amplicon <- read_tables(in_paths$quality, "_coverage_amplicon_run_summary_")

if (nrow(amplicon) > 0) {
  plot_df <- amplicon %>%
    mutate(
      # The cohort name, not the staged directory's basename ("run").
      run_name = MinION_run_name,
      coverage_median = suppressWarnings(as.numeric(coverage_median)),
      gene_target = as.character(gene_target)
    ) %>%
    filter(!is.na(coverage_median))

  if (nrow(plot_df) > 0) {
    p <- ggplot(plot_df, aes(x = run_name, y = coverage_median, fill = gene_target)) +
      geom_col(position = "dodge") +
      labs(x = "Run", y = "Median coverage", title = "Coverage amplicon run summary") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))

    ggsave(
      file.path(summary_cov_plot_dir, "coverage_amplicon_run_summary.jpeg"),
      plot = p,
      width = 10,
      height = 6
    )
  }
}

# -------------------------
# Drug-response call counts plot
# -------------------------
variants <- read_tables(in_paths$geno_freq, "drug_resistance_variants_")

if (all(c("CQ", "PYR", "SX", "SP.Rx", "SP.IPTp", "ART") %in% colnames(variants))) {
  variant_counts <- variants %>%
    select(CQ, PYR, SX, SP.Rx, SP.IPTp, ART) %>%
    na.omit()

  if (nrow(variant_counts) > 0) {
    count_df <- data.frame(
      Feature = colnames(variant_counts),
      R = colSums(variant_counts == "R", na.rm = TRUE),
      S = colSums(variant_counts == "S", na.rm = TRUE)
    )

    data_melted <- reshape2::melt(count_df, id.vars = "Feature")
    colnames(data_melted)[2] <- "status"

    p <- ggplot(data_melted, aes(x = Feature, y = value, fill = status)) +
      geom_bar(stat = "identity") +
      labs(x = "", y = "Count", title = "All sample drug-response call summary") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))

    ggsave(
      file.path(summary_tab_plot_dir, "count_Summary_1_plot.jpeg"),
      plot = p,
      width = 8,
      height = 7
    )
  }
}
