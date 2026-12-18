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
# Two rules decide the `mixed` flag (argument `mixed_rule`):
#   "pooled" (DEFAULT) the rule above: minor_frac >= mixed_min_frac, pooled over both
#            strands. Output columns and values are exactly those of earlier releases.
#   "strand" the strand-resolved, background-guarded rule (mixed-call research,
#            2026-12). Optional; it is NOT the default until a lab-mixture series has
#            been sequenced: its thresholds were tuned and checked on the same 22
#            published DBS, with no lab mixtures. Per sample x position:
#              f_fwd, f_rev = minor reads on each strand / that strand's depth
#              f_min        = min(f_fwd, f_rev)   (ONT context noise sits mostly on
#                             one strand; a real minor clone is on both)
#              bg_f_min     = leave-one-out median f_min over the other samples of
#                             the same run with the same site and majority base
#                             (needs >= 8 of them; else 0.3% and bg_note says so)
#              assessable   = depth >= 400 and >= 50 reads on each strand
#              mixed        = NA if not assessable; else TRUE iff f_min >= 5%,
#                             minor reads >= 20 and f_min - bg >= max(3 pp, bg)
#            The flag is three-state (TRUE / FALSE / NA = not assessable). The
#            majority call is the same under both rules. The strand rule's
#            thresholds are the arguments strand_* below and are not pipeline
#            parameters; `mixed_min_frac` is used by the pooled rule only.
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

nr_panel_calls <- function(counts, markers, samples, min_depth, mixed_min_frac,
                           mixed_rule = "pooled",
                           strand_min_frac = 0.05, strand_min_reads = 20,
                           strand_min_depth = 400, strand_min_strand_depth = 50,
                           strand_margin = 0.03, strand_min_peers = 8,
                           strand_default_bg = 0.003) {
  if (!(is.character(mixed_rule) && length(mixed_rule) == 1 && mixed_rule %in% c("pooled", "strand"))) {
    stop("mixed_rule must be \"pooled\" or \"strand\", not ", deparse(mixed_rule))
  }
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
  if (mixed_rule == "strand") {
    # keep the strands apart for the strand rule (upper case = forward, lower = reverse)
    for (b in c("A", "C", "G", "T")) {
      cnt[[paste0("f", b)]] <- counts[[b]]
      cnt[[paste0("r", b)]] <- counts[[tolower(b)]]
    }
  }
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
  strand_cols <- character()
  if (mixed_rule == "strand") {
    x <- nr_strand_minor(x, strand_min_frac, strand_min_reads, strand_min_depth,
                         strand_min_strand_depth, strand_margin, strand_min_peers,
                         strand_default_bg)
    x$mixed <- ifelse(majority, x$strand_mixed, NA)
    # 45-55% ALT is reported as an ambiguous majority; the majority call itself is unchanged
    x$ambiguous_majority <- ifelse(majority, x$alt_frac >= 0.45 & x$alt_frac <= 0.55, NA)
    strand_cols <- c("minor_base", "minor_label", "minor_reads", "minor_fwd", "minor_rev",
                     "depth_fwd", "depth_rev", "f_fwd", "f_rev", "f_min", "bg_f_min", "bg_note",
                     "assessable", "mixed_detect_limit", "ambiguous_majority")
  } else {
    x$mixed   <- ifelse(majority, x$minor_frac >= mixed_min_frac, NA)
  }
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
            "minor_frac", "genotype", "mixed", "resistant", "call", strand_cols)
  x <- x[order(x$run, x$ont_barcode, x$snp_id), keep]
  rownames(x) <- NULL
  x
}

# Strand-resolved minor-allele statistics for the "strand" rule. `x` has one row per
# sample x marker with per-strand counts fA..fT (forward) and rA..rT (reverse). The
# statistics belong to the sample x POSITION, so sibling markers at one position
# (S108N/S108T, A613T/S, codon 436) get the same values, and the background is
# computed over positions, not markers. Adds the columns documented in the header
# plus `strand_mixed` (TRUE/FALSE/NA from assessability and the rule alone; the
# caller sets `mixed` to NA where there is no majority allele).
nr_strand_minor <- function(x, min_frac, min_reads, min_depth, min_strand_depth,
                            margin, min_peers, default_bg) {
  B <- c("A", "C", "G", "T")
  key <- paste(x$run, x$ont_barcode, x$gene, x$pos, sep = "\r")
  p <- x[!duplicated(key), c("run", "ont_barcode", "gene", "pos", paste0("f", B), paste0("r", B))]
  Fm <- as.matrix(p[, paste0("f", B)]); Rm <- as.matrix(p[, paste0("r", B)])
  colnames(Fm) <- colnames(Rm) <- B
  M <- Fm + Rm
  n <- nrow(p)
  depth <- rowSums(M); depth_f <- rowSums(Fm); depth_r <- rowSums(Rm)

  maj <- rep(NA_integer_, n); mino <- rep(NA_integer_, n)
  for (i in seq_len(n)) if (depth[i] > 0) {
    maj[i] <- which.max(M[i, ])
    rest <- M[i, ]; rest[maj[i]] <- -1
    mi <- which.max(rest)
    if (M[i, mi] > 0) mino[i] <- mi
  }
  at <- function(mat, j) { out <- rep(NA_real_, n); ok <- !is.na(j); out[ok] <- mat[cbind(which(ok), j[ok])]; out }
  minor_n <- ifelse(is.na(mino), 0, at(M, mino))
  minor_f <- ifelse(is.na(mino), 0, at(Fm, mino))
  minor_r <- ifelse(is.na(mino), 0, at(Rm, mino))
  f_fwd <- ifelse(depth_f > 0, minor_f / depth_f, NA_real_)
  f_rev <- ifelse(depth_r > 0, minor_r / depth_r, NA_real_)
  f_min <- pmin(f_fwd, f_rev)                       # NA if either strand has no reads

  # leave-one-out run background: median f_min of the OTHER samples of the same run
  # with the same site and majority base; peers must have a defined f_min
  bg <- rep(NA_real_, n)
  grp <- paste(p$run, p$gene, p$pos, ifelse(is.na(maj), "none", B[maj]), sep = "\r")
  for (ix in split(seq_len(n), grp)) {
    if (length(ix) < 2) next
    for (j in ix) {
      peers <- setdiff(ix, j)
      v <- f_min[peers]; v <- v[!is.na(v)]
      if (length(v) >= min_peers) bg[j] <- stats::median(v)
    }
  }
  bg_eff <- ifelse(is.na(bg), default_bg, bg)

  assessable <- depth >= min_depth & depth_f >= min_strand_depth & depth_r >= min_strand_depth
  flag <- !is.na(f_min) & f_min >= min_frac & minor_n >= min_reads &
          (f_min - bg_eff) >= pmax(margin, bg_eff)
  pmixed <- ifelse(assessable, flag, NA)

  pos_stats <- data.frame(
    minor_base = ifelse(is.na(mino), NA_character_, B[mino]),
    minor_reads = minor_n, minor_fwd = minor_f, minor_rev = minor_r,
    depth_fwd = depth_f, depth_rev = depth_r, f_fwd = f_fwd, f_rev = f_rev, f_min = f_min,
    bg_f_min = bg,
    bg_note = ifelse(is.na(bg) & !is.na(maj), "no run background", NA_character_),
    assessable = assessable,
    mixed_detect_limit = ifelse(depth > 0, pmax(min_frac, min_reads / depth), NA_real_),
    strand_mixed = pmixed,
    stringsAsFactors = FALSE)
  # copy onto the marker rows by match(), which keeps their order (the caller's
  # `majority` and `callable` vectors are aligned to it)
  idx <- match(key, key[!duplicated(key)])
  for (cl in names(pos_stats)) x[[cl]] <- pos_stats[[cl]][idx]
  # label the minor base against THIS marker: its resistant allele, its sensitive
  # allele, or a base the marker does not cover
  res_base <- ifelse(x$ref_is_mutant, x$ref, x$alt)
  sen_base <- ifelse(x$ref_is_mutant, x$alt, x$ref)
  x$minor_label <- ifelse(is.na(x$minor_base), NA_character_,
                   ifelse(x$minor_base == res_base, "resistant allele",
                   ifelse(x$minor_base == sen_base, "sensitive allele", "non-panel base")))
  for (cl in c("f_fwd", "f_rev", "f_min", "bg_f_min", "mixed_detect_limit")) x[[cl]] <- round(x[[cl]], 4)
  x
}
