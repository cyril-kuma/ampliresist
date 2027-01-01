#!/usr/bin/env Rscript
# Single-clone donors from base counts (step 3 of the admixture benchmark).
#
#   Rscript tests/admixture/select_donors.R --counts <dir from donor_counts.py> \
#       [--manifest tests/admixture/manifest.csv] --out donors.tsv \
#       [--systematic_share 0.5] [--systematic_min_runs 5]
#
# Rule (tests/admixture/_admixture.R, adm_donor_rule; docs/ADMIXTURE.md): at least 1,000
# reads at every panel position, and no non-majority base at 2% or more of the reads on
# both strands at any position of the crt, dhfr, dhps, mdr1 and k13 amplicon windows.
# de Cesare's lab lines are single clones by label and skip the second test; lab
# mixtures are never donors. Every run gets a row with its verdict and the reason.
local({
  a <- commandArgs(trailingOnly = FALSE)
  assign("ADM_DIR", dirname(normalizePath(sub("^--file=", "", a[grep("^--file=", a)][1]))), .GlobalEnv)
})
ROOT <- normalizePath(file.path(ADM_DIR, "..", ".."))
source(file.path(ROOT, "bin", "_panel_calls.R"))
source(file.path(ADM_DIR, "_admixture.R"))

opt <- function(name, default = NULL) {
  a <- commandArgs(trailingOnly = TRUE); i <- match(paste0("--", name), a)
  if (is.na(i)) default else a[i + 1]
}
counts_dir <- opt("counts"); out <- opt("out", "donors.tsv")
if (is.null(counts_dir)) stop("usage: select_donors.R --counts <dir> [--manifest file] [--out donors.tsv]")
man <- utils::read.csv(opt("manifest", file.path(ADM_DIR, "manifest.csv")), stringsAsFactors = FALSE)

sys_share <- as.numeric(opt("systematic_share", 0.5))
sys_min_runs <- as.integer(opt("systematic_min_runs", 5))
markers <- adm_markers(ROOT); windows <- adm_windows(ROOT)
files <- list.files(counts_dir, pattern = "\\.base_counts\\.tsv$", recursive = TRUE, full.names = TRUE)
dirs  <- unique(dirname(files))
counts <- do.call(rbind, lapply(dirs, function(d) nr_read_base_counts(d)$counts))
counts$donor <- paste(counts$run, counts$ont_barcode, sep = "_")

by_donor <- split(counts, counts$donor)
kind_of <- function(x) {
  m <- man[man$flowcell == x$run[1] & man$barcode == x$ont_barcode[1], ]
  if (nrow(m)) m$donor_kind[1] else "field"
}
# Positions where the platform puts a second base on both strands in most runs of a flowcell.
systematic <- lapply(split(by_donor, vapply(by_donor, function(x) x$run[1], "")), function(xs) {
  xs <- xs[vapply(xs, kind_of, "") == "field"]
  adm_systematic_positions(lapply(xs, adm_window_second_bases, windows = windows),
                           share = sys_share, min_runs = sys_min_runs)
})
rows <- lapply(by_donor, function(x) {
  m <- man[man$flowcell == x$run[1] & man$barcode == x$ont_barcode[1], ]
  kind <- kind_of(x)
  v <- if (kind == "lab_mixture") data.frame(ok = FALSE, reason = "lab mixture, never a donor",
                                              min_panel_depth = NA_real_, noisy_positions = 0L)
       else adm_donor_rule(x, markers, windows, lab_line = kind == "lab_line",
                           ignore = systematic[[x$run[1]]])
  cbind(data.frame(donor = x$donor[1], flowcell = x$run[1], barcode = x$ont_barcode[1],
                   run_accession = if (nrow(m)) m$run_accession[1] else NA,
                   study = if (nrow(m)) m$study[1] else NA, donor_kind = kind,
                   stringsAsFactors = FALSE), v)
})
donors <- do.call(rbind, rows)
utils::write.table(donors, out, sep = "\t", quote = FALSE, row.names = FALSE)
for (fc in names(systematic)) if (length(systematic[[fc]]))
  cat(sprintf("%s: %d systematic position(s) ignored by the strand rule: %s\n", fc,
              length(systematic[[fc]]), paste(systematic[[fc]], collapse = ", ")))
cat(sprintf("%d runs, %d single-clone donors; by flowcell:\n", nrow(donors), sum(donors$ok)))
print(table(donors$flowcell, ifelse(donors$ok, "donor", "excluded")))
