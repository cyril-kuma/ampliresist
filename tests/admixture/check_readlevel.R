#!/usr/bin/env Rscript
# Read-level check (step 7): the pipeline's panel read-call table for the synthetic
# flowcells must equal the count-level prediction, and the run-level background check
# must pass on every synthetic flowcell.
#
#   Rscript tests/admixture/check_readlevel.R --synthetic <make_synthetic_flowcells out> \
#       --counts-a <donor_counts out of parts_a> --counts-b <... of parts_b> --outdir <pipeline outdir>
#
# Prediction of a barcode: the base counts of its donor-A reads plus those of its donor-B
# reads (counted with stage 07's command by donor_counts.py), called by nr_panel_calls.
# Compared in every (barcode, marker) cell: depth, ref_count, alt_count and the call.
# A cell the pipeline masks as "not callable" because its amplicon's median depth is under
# --min_cov (stage 13 does that on top of nr_panel_calls) must have a prediction whose amplicon
# is under threshold too, which is read from the pipeline's own coverage table.
# Exit status 0 only when every cell equals its prediction and every run's status is PASS.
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
syn <- opt("synthetic"); ca <- opt("counts-a"); cb <- opt("counts-b"); outdir <- file.path(opt("outdir", ""), "04_resistance")
if (any(vapply(list(syn, ca, cb, opt("outdir")), is.null, NA))) stop("usage: see the header of check_readlevel.R")
dflt <- adm_pipeline_defaults(ROOT)
markers <- adm_markers(ROOT)

load_counts <- function(d) {
  if (!dir.exists(d)) return(NULL)
  files <- list.files(d, pattern = "\\.base_counts\\.tsv$", recursive = TRUE, full.names = TRUE)
  do.call(rbind, lapply(unique(dirname(files)), function(x) nr_read_base_counts(x)$counts))
}
ka <- c("run", "ont_barcode", "gene", "pos"); cols <- c(ADM_FWD, ADM_REV)
A <- load_counts(ca); B <- load_counts(cb)
if (is.null(B)) B <- A[0, ]
tot <- merge(A[, c(ka, cols)], B[, c(ka, cols)], by = ka, all = TRUE, suffixes = c(".a", ".b"))
for (c in cols) tot[[c]] <- rowSums(cbind(tot[[paste0(c, ".a")]], tot[[paste0(c, ".b")]]), na.rm = TRUE)
pred_counts <- tot[, c(ka, cols)]
mix <- utils::read.delim(file.path(syn, "mixtures.tsv"), stringsAsFactors = FALSE)
grid <- data.frame(run = mix$run, ont_barcode = mix$barcode, stringsAsFactors = FALSE)
pred <- nr_panel_calls(pred_counts, markers, grid,
                       min_depth = dflt$min_cov, mixed_min_frac = dflt$mixed_min_frac)

pf <- Sys.glob(file.path(outdir, "02_genotype_calls", "*_panel_read_calls.csv"))
cf <- Sys.glob(file.path(outdir, "01_coverage_qc", "*_coverage_by_run_sample*.csv"))
qf <- Sys.glob(file.path(outdir, "02_genotype_calls", "*_run_qc.csv"))
if (length(pf) != 1 || length(qf) != 1 || length(cf) < 1)
  stop("expected one panel_read_calls, one run_qc and a coverage table in ", outdir)
obs <- utils::read.csv(pf, stringsAsFactors = FALSE)
cov <- utils::read.csv(cf[1], stringsAsFactors = FALSE)
qc  <- utils::read.csv(qf, stringsAsFactors = FALSE)

key <- function(x) paste(x$run, x$ont_barcode, x$snp_id)
m <- merge(pred[, c("run", "ont_barcode", "snp_id", "gene", "depth", "ref_count", "alt_count", "call")],
           obs[, c("run", "ont_barcode", "snp_id", "depth", "ref_count", "alt_count", "call", "sample_id")],
           by = c("run", "ont_barcode", "snp_id"), suffixes = c(".pred", ".pipe"), all = TRUE)
problems <- character()
if (any(is.na(m$depth.pred) | is.na(m$depth.pipe)))
  problems <- c(problems, sprintf("%d cell(s) present on only one side", sum(is.na(m$depth.pred) | is.na(m$depth.pipe))))
m <- m[!is.na(m$depth.pred) & !is.na(m$depth.pipe), ]
for (f in c("depth", "ref_count", "alt_count")) {
  d <- m[m[[paste0(f, ".pred")]] != m[[paste0(f, ".pipe")]], ]
  if (nrow(d)) problems <- c(problems, sprintf("%d cell(s) differ in %s, e.g. %s", nrow(d), f,
                             paste(utils::head(paste(d$run, d$ont_barcode, d$snp_id), 2), collapse = "; ")))
}
cov_ok <- function(sample, gene) vapply(seq_along(sample), function(i) {
  col <- paste0(gene[i], "_coverage_above_threshold")
  col %in% names(cov) && as.character(cov[[col]][match(sample[i], cov$sample_id)]) %in% c("TRUE", "true", "1", "yes")
}, NA)
masked <- m$call.pipe == "not callable" & m$call.pred != "not callable"
ok_mask <- masked & !cov_ok(m$sample_id, m$gene)
bad <- m$call.pred != m$call.pipe & !ok_mask
if (any(bad)) problems <- c(problems, sprintf("%d cell(s) differ in call, e.g. %s", sum(bad),
                           paste(utils::head(paste(m$ont_barcode[bad], m$snp_id[bad], m$call.pred[bad], "vs", m$call.pipe[bad]), 2), collapse = "; ")))
syn_runs <- unique(mix$run)
st <- qc$status[match(syn_runs, qc$run)]
if (any(is.na(st) | st != "PASS"))
  problems <- c(problems, paste("run-level background check not PASS:", paste(syn_runs, st, collapse = ", ")))

cat(sprintf("%d barcodes, %d cells compared (%d masked for amplicon coverage); run background: %s\n",
            nrow(mix), nrow(m), sum(ok_mask), paste(syn_runs, st, collapse = ", ")))
if (length(problems)) { cat(paste0("FAIL  ", problems, "\n"), sep = ""); quit(status = 1) }
cat("PASS  every read-level cell equals its count-level prediction\n")
