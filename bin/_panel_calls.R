# ============================================================================
# _panel_calls.R  —  genotype the panel markers from read counts.
#
# Not an entrypoint; sourced by 02_genotype_calls.R and by tests/test_panel_calls.R.
# Base R only, so the test needs nothing but Rscript.
#
# Why read counts and not the Clair3 VCF: at mixed sites Clair3 often writes no
# record or a RefCall, and "no record" used to become the reference allele. On
# published DRAG1 data that reported 19/374 mixed cells as wild type, 5 of them
# with a mutant majority (reanalysis report 4, 2026-12).
#
# Rules, for one sample at one marker (<gene>_<pos>_<REF><ALT>):
#   depth     = A + C + G + T reads at the position (deletions not counted)
#   alt_frac  = ALT reads / depth
#   genotype  = NA if depth < min_depth (or 0); otherwise 1 if alt_frac >= 0.5,
#               0 if REF reads / depth >= 0.5, else NA (no majority allele: a third
#               base or noise holds the reads). 1 means "non-reference majority",
#               not "resistant".
#   minor_frac= second most common base / depth
#   mixed     = minor_frac >= mixed_min_frac (NA when genotype is NA)
#   resistant = genotype, flipped where the 3D7 reference carries the mutant
#               allele (ref_is_mutant, e.g. dhps A437G)
#
# ============================================================================

nr_read_base_counts <- function(dir) {
  files <- list.files(dir, pattern = "\\.base_counts\\.tsv$", full.names = TRUE)
  if (length(files) == 0) stop("No *.base_counts.tsv files in ", dir)
  stem <- sub("\\.base_counts\\.tsv$", "", basename(files))
  bams <- data.frame(
    run         = sub("_barcode\\d+_.*$", "", stem),
    ont_barcode = sub("^.*_(barcode\\d+)_.*$", "\\1", stem),
    gene        = sub("^.*_barcode\\d+_", "", stem),
    stringsAsFactors = FALSE
  )
  counts <- do.call(rbind, lapply(seq_along(files), function(i) {
    x <- utils::read.delim(files[i], colClasses = c(chrom = "character"))
    if (nrow(x) == 0) return(NULL)
    cbind(bams[rep(i, nrow(x)), ], x, row.names = NULL)
  }))
  list(bams = bams, counts = counts)
}

# Pair every (run, barcode) that has base counts with its sample_id from the sample
# sheet. A barcode with reads but no sheet row stops the run and is named: dropping
# it silently would leave a sequenced library out of every table. `bams` has columns
# run and ont_barcode; `meta` has ont_multiplex_group, ont_barcode and sample_id.
nr_match_panel_samples <- function(bams, meta) {
  ps <- merge(unique(bams[, c("run", "ont_barcode")]),
              meta[, c("ont_multiplex_group", "ont_barcode", "sample_id")],
              by.x = c("run", "ont_barcode"),
              by.y = c("ont_multiplex_group", "ont_barcode"), all.x = TRUE)
  unmatched <- is.na(ps$sample_id)
  if (any(unmatched)) {
    stop("[stage2] ", sum(unmatched), " barcode(s) have reads but no row in the sample sheet: ",
         paste(paste0(ps$run[unmatched], "/", ps$ont_barcode[unmatched]), collapse = ", "),
         ". Add them to the sheet (or remove them from the run sheet) and rerun.")
  }
  ps <- ps[order(ps$run, ps$ont_barcode), ]
  if (anyDuplicated(ps$sample_id)) {
    stop("[stage2] sample_id appears on more than one (run, barcode): ",
         paste(unique(ps$sample_id[duplicated(ps$sample_id)]), collapse = ", "),
         ". Give each sequenced library its own sample_id.")
  }
  ps
}

nr_panel_calls <- function(counts, markers, samples, min_depth, mixed_min_frac) { {
  stopifnot(all(c("snp_id", "ref_is_mutant") %in% names(markers)),
            all(c("run", "ont_barcode") %in% names(samples)))
  parts <- do.call(rbind, strsplit(markers$snp_id, "_", fixed = TRUE))
  mk <- data.frame(snp_id = markers$snp_id, gene = parts[, 1],
                   pos = as.integer(parts[, 2]),
                   ref = substr(parts[, 3], 1, 1), alt = substr(parts[, 3], 2, 2),
                   ref_is_mutant = as.logical(markers$ref_is_mutant),
                   stringsAsFactors = FALSE)
  if (!is.null(markers$aa_mut_name)) mk$aa_mut_name <- markers$aa_mut_name

  grid <- merge(unique(samples[, c("run", "ont_barcode")]), mk, by = NULL)

  if (is.null(counts) || nrow(counts) == 0) {
    counts <- data.frame(run = character(), ont_barcode = character(), gene = character(),
                         pos = integer(), A = integer(), C = integer(), G = integer(),
                         T = integer(), a = integer(), c = integer(), g = integer(),
                         t = integer())
  }
  cnt <- data.frame(run = counts$run, ont_barcode = counts$ont_barcode,
                    gene = counts$gene, pos = as.integer(counts$pos),
                    A = counts$A + counts$a, C = counts$C + counts$c,
                    G = counts$G + counts$g, T = counts$T + counts$t,
                    stringsAsFactors = FALSE)
  x <- merge(grid, cnt, by = c("run", "ont_barcode", "gene", "pos"), all.x = TRUE)
  for (b in setdiff(names(cnt), c("run", "ont_barcode", "gene", "pos"))) x[[b]][is.na(x[[b]])] <- 0L

  bases <- as.matrix(x[, c("A", "C", "G", "T")])
  x$depth     <- rowSums(bases)
  x$ref_count <- bases[cbind(seq_len(nrow(x)), match(x$ref, colnames(bases)))]
  x$alt_count <- bases[cbind(seq_len(nrow(x)), match(x$alt, colnames(bases)))]
  callable    <- x$depth > 0 & x$depth >= min_depth
  x$alt_frac  <- ifelse(x$depth > 0, x$alt_count / x$depth, NA_real_)
  second      <- if (nrow(x)) apply(bases, 1, function(r) sort(r, decreasing = TRUE)[2]) else numeric()
  x$minor_frac <- ifelse(x$depth > 0, second / x$depth, NA_real_)

  ref_frac    <- ifelse(x$depth > 0, x$ref_count / x$depth, NA_real_)
  majority    <- callable & (x$alt_frac >= 0.5 | ref_frac >= 0.5)
  x$genotype  <- ifelse(majority, as.integer(x$alt_frac >= 0.5), NA_integer_)
  x$mixed     <- ifelse(majority, x$minor_frac >= mixed_min_frac, NA)
  x$resistant <- ifelse(x$ref_is_mutant, 1L - x$genotype, x$genotype)
  x$call <- ifelse(!callable, "not callable",
            ifelse(!majority, "no majority allele",
            ifelse(is.na(x$mixed),
                   ifelse(x$resistant == 1, "resistant, mixed not assessable",
                                            "sensitive, mixed not assessable"),
            ifelse(x$mixed,
                   ifelse(x$resistant == 1, "mixed, resistant majority", "mixed, sensitive majority"),
                   ifelse(x$resistant == 1, "resistant", "sensitive")))))

  x$alt_frac   <- round(x$alt_frac, 4)
  x$minor_frac <- round(x$minor_frac, 4)
  keep <- c("run", "ont_barcode", "snp_id", intersect("aa_mut_name", names(x)), "gene", "pos",
            "ref", "alt", "ref_is_mutant", "depth", "ref_count", "alt_count", "alt_frac",
            "minor_frac", "genotype", "mixed", "resistant", "call")
  x <- x[order(x$run, x$ont_barcode, x$snp_id), keep]
  rownames(x) <- NULL
  x
}
