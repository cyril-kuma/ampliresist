#!/usr/bin/env Rscript
# Seeded count-level mixtures of single-clone donors, called by the pipeline's own
# nr_panel_calls and scored (steps 4-6 of the admixture benchmark).
#
#   Rscript tests/admixture/mix_score.R --counts <donor_counts dir> --donors donors.tsv \
#       --out <dir> --flowcell DBS_A,DBS_B,DBS_C,DBS_D [--draws 20] [--seed 20260101] [--boot 500] [--max_pairs N]
#
# Run it once for the DBS flowcells and once for VB (--flowcell); de Cesare's runs are not
# donors here. Within each flowcell, for every ordered pair of donors (A major, B minor), minor shares
# 0, 1, 2, 3, 5, 7.5, 10, 15, 20, 30, 50% at depths 50, 100, 250, 500, 1,000, 2,000 and
# 5,000 reads, --draws draws each. The minor reads of a draw are sampled from B's
# base-by-strand counts at the marker, the others from A's. The call is nr_panel_calls
# with the pipeline's own --min_cov and --mixed_min_frac (read from nextflow.config).
# A later mixed-call rule plugs in by changing bin/_panel_calls.R; nothing else here.
#
# Writes to --out: donor_markers.tsv (each donor's call at each marker), pair_cells.tsv.gz
# (sums per pair, marker, direction, share and depth) and scores.tsv (per marker and all
# markers pooled: flag_rate = false-flag rate where the truth is one allele and detection
# rate where it is a mixture; majority_accuracy; observed vs set minor share; 95%
# intervals resampled over donors).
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
need <- function(name) { v <- opt(name); if (is.null(v)) stop("missing --", name); v }
counts_dir <- need("counts"); donors_file <- need("donors"); out_dir <- need("out")
draws <- as.integer(opt("draws", 20)); seed <- as.integer(opt("seed", 20260101))
reps <- as.integer(opt("boot", 500)); max_pairs <- opt("max_pairs")
shares <- c(0, 1, 2, 3, 5, 7.5, 10, 15, 20, 30, 50) / 100
depths <- c(50, 100, 250, 500, 1000, 2000, 5000)
dflt <- adm_pipeline_defaults(ROOT)
min_cov <- as.numeric(opt("min_cov", dflt$min_cov))
mixed_min_frac <- as.numeric(opt("mixed_min_frac", dflt$mixed_min_frac))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
message(sprintf("[mix] min_cov=%g mixed_min_frac=%g draws=%d seed=%d", min_cov, mixed_min_frac, draws, seed))

markers <- adm_markers(ROOT)
donors <- utils::read.delim(donors_file, stringsAsFactors = FALSE)
donors <- donors[donors$ok %in% c(TRUE, "TRUE"), ]
# Blood spots and venous blood are scored apart (their noise differs) and de Cesare's runs are
# a lab check, never mixture donors: pick the flowcells of one group with --flowcell DBS_A,DBS_B.
if (!is.null(opt("flowcell"))) donors <- donors[donors$flowcell %in% strsplit(opt("flowcell"), ",")[[1]], ]
if ("study" %in% names(donors)) donors <- donors[donors$study != "PRJNA956048", ]
groups <- unique(sub("_.*$", "", donors$flowcell))
if (length(groups) > 1)
  stop("donors from more than one sample type (", paste(groups, collapse = ", "),
       "): score DBS and VB apart with --flowcell, e.g. --flowcell DBS_A,DBS_B,DBS_C,DBS_D")
if (nrow(donors) < 2) stop("fewer than two single-clone donors in ", donors_file)

files <- list.files(counts_dir, pattern = "\\.base_counts\\.tsv$", recursive = TRUE, full.names = TRUE)
counts <- do.call(rbind, lapply(unique(dirname(files)), function(d) nr_read_base_counts(d)$counts))
counts <- counts[paste(counts$run, counts$ont_barcode) %in% paste(donors$flowcell, donors$barcode), ]

dcalls <- nr_panel_calls(counts, markers, unique(counts[, c("run", "ont_barcode")]),
                         min_depth = min_cov, mixed_min_frac = mixed_min_frac)
dcalls$donor <- paste(dcalls$run, dcalls$ont_barcode, sep = "_")
utils::write.table(dcalls[, c("donor", "snp_id", "depth", "alt_frac", "minor_frac", "genotype", "mixed", "call")],
                   file.path(out_dir, "donor_markers.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
calls_by <- split(dcalls, dcalls$donor)
prof <- adm_panel_profiles(counts, markers)
names(prof) <- sub(" ", "_", names(prof))

pairs <- do.call(rbind, lapply(split(donors, donors$flowcell), function(d) {
  id <- sort(paste(d$flowcell, d$barcode, sep = "_"))
  g <- expand.grid(a = id, b = id, stringsAsFactors = FALSE)
  g[g$a != g$b, ]
}))
rownames(pairs) <- NULL
message(sprintf("[mix] %d donors, %d ordered same-flowcell pairs", nrow(donors), nrow(pairs)))
if (!is.null(max_pairs) && as.integer(max_pairs) < nrow(pairs)) {
  set.seed(adm_seed(seed, "pairs"))
  pairs <- pairs[sort(sample.int(nrow(pairs), as.integer(max_pairs))), ]
}

design <- adm_design(shares, depths, draws)
cells <- vector("list", nrow(pairs))
for (i in seq_len(nrow(pairs))) {
  a <- pairs$a[i]; b <- pairs$b[i]
  r <- adm_score_pair(prof[[a]], prof[[b]], calls_by[[a]], calls_by[[b]], markers, design,
                      paste(a, b), seed, min_cov, mixed_min_frac)
  if (!is.null(r)) cells[[i]] <- cbind(a = a, b = b, r, stringsAsFactors = FALSE)
  if (i %% 25 == 0) message(sprintf("[mix] %d/%d pairs", i, nrow(pairs)))
}
cells <- do.call(rbind, cells)
con <- gzfile(file.path(out_dir, "pair_cells.tsv.gz"), "w")
utils::write.table(cells, con, sep = "\t", quote = FALSE, row.names = FALSE); close(con)

scores <- adm_summarise(cells, reps = reps, seed = seed)
utils::write.table(scores, file.path(out_dir, "scores.tsv"), sep = "\t", quote = FALSE,
                   row.names = FALSE)
message("[mix] wrote scores.tsv: ", nrow(scores), " rows")
