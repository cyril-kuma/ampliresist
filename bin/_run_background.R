# ============================================================================
# _run_background.R  —  run-level background / contamination check.
#
# Not an entrypoint; sourced by 02_genotype_calls.R and tests/test_run_background.R.
# Base R only.
#
# Why: panel markers are genotyped from read counts, so DNA shared by every
# library of a run (contamination, amplicon carry-over) is read as each sample's
# own genotype. A shared allele at a fixed share of every sample's reads moves
# majority calls and raises mixed flags in every sample at once, and nothing at
# the level of one sample can tell it apart. Independent infections do not share
# a clone ratio, so the check looks across a run's field samples.
#
# Rule (per run; see docs/CALLABILITY.md), with the defaults below:
#   scan     every position inside the amplicon window (amplicon_gene_positions.csv)
#            of crt, dhfr, dhps, mdr1 and k13. csp and msp1 are not scanned: the
#            csp repeat region carries strand-balanced intermediate patterns in most
#            samples of a clean run.
#   eligible a field barcode with depth >= min_depth and >= min_strand reads on
#            each strand at the position. A position with fewer than min_barcodes
#            eligible field barcodes is not assessed.
#   carries  a barcode carries the position's shared pattern when BOTH of the two
#            most common bases at the position (summed over the eligible field
#            barcodes) hold >= floor of the reads on the forward strand AND on the
#            reverse strand. Using both bases keeps a contaminant near 50% visible
#            whichever base is the majority; requiring both strands keeps
#            strand-specific sequencing noise out.
#   flagged  share of eligible field barcodes that carry it >= share.
#   run      FAIL when any position is flagged; NOT_ASSESSABLE when no position
#            could be assessed (never a silent pass); PASS otherwise.
#   negative control  judged against the run's own depth. At each assessed position
#            the NC's depth (the run's NCs summed) is divided by the median depth of
#            the eligible field barcodes. The NC is over the cutoff there when that
#            fraction is >= nc_frac (0.05) and it has >= nc_min_reads (10) reads: a
#            few reads are expected in a real NC (published NCs hold 5-62 reads,
#            0.7-3% of a positive sample), so the cutoff scales with the run's depth.
#            nc_over "fail" (default): any position over the cutoff fails the run,
#            also with no flagged position, and the reason names gene:pos and the
#            percentage. "report": the NC is named in the reasons, status unchanged.
#            Its reads of each of the two bases at every reported position are
#            evidence. Refs: Girgis 2023, Early 2019, Holzschuh 2024, de Cesare 2024.
#   positive control  evidence only: its fraction of the two bases at each flagged
#            position. It never clears a run.
#
# The defaults were set on published DRAG1 data (22 dried blood spots): the clean
# run reaches a share of 0.23 at most, and synthetic shared contamination at about
# 8% of every sample's reads is flagged. The check reports a run, never a marker.
# ============================================================================

NR_RUN_BG_GENES        <- c("crt", "dhfr", "dhps", "mdr1", "k13")
NR_NEGATIVE_CONTROL_IDS <- c("NC")

# "negative" for a negative control, "positive" for any other control id, "field"
# otherwise. `is_control` and `base_id` come from _controls.R.
nr_control_role <- function(sample_id, is_control = nr_is_control,
                            base_id = nr_base_sample_id) {
  ifelse(base_id(sample_id) %in% NR_NEGATIVE_CONTROL_IDS, "negative",
  ifelse(is_control(sample_id), "positive", "field"))
}

# Amplicon windows in gene coordinates. The resource names kelch13; the base-count
# files name the gene k13.
nr_amplicon_windows <- function(path) {
  w <- utils::read.csv(path, stringsAsFactors = FALSE)
  w$gene[w$gene == "kelch13"] <- "k13"
  w[, c("gene", "amplicon_start", "amplicon_end")]
}

nr_run_background <- function(counts, samples, windows, min_depth = 50, floor = 0.05,
                              share = 0.80, min_strand = 20, min_barcodes = 5,
                              nc_min_reads = 10, nc_frac = 0.05, nc_over = "fail", genes = NR_RUN_BG_GENES) {
  if (!nc_over %in% c("fail", "report")) stop("nc_over must be 'fail' or 'report', got '", nc_over, "'")
  stopifnot(all(c("run", "ont_barcode", "sample_id", "role") %in% names(samples)),
            all(c("gene", "amplicon_start", "amplicon_end") %in% names(windows)))
  fwd <- c("A", "C", "G", "T"); rev <- c("a", "c", "g", "t")
  pos_cols <- c("run", "gene", "pos", "base_1", "base_2", "n_eligible", "n_carrying",
                "share", "median_minor_frac", "flagged", "nc_depth", "nc_reads_base_1",
                "nc_reads_base_2", "nc_frac_of_field", "nc_over", "pc_depth", "pc_frac_base_1")
  empty_pos <- as.data.frame(setNames(replicate(length(pos_cols), logical(), simplify = FALSE),
                                      pos_cols))

  if (is.null(counts) || nrow(counts) == 0) counts <- data.frame(
    run = character(), ont_barcode = character(), gene = character(), pos = integer(),
    A = integer(), C = integer(), G = integer(), T = integer(),
    a = integer(), c = integer(), g = integer(), t = integer())
  x <- merge(counts[counts$gene %in% genes, c("run", "ont_barcode", "gene", "pos", fwd, rev)],
             samples[, c("run", "ont_barcode", "role")], by = c("run", "ont_barcode"))
  x <- merge(x, windows, by = "gene")
  x <- x[x$pos >= x$amplicon_start & x$pos <= x$amplicon_end, ]
  fw <- as.matrix(x[, fwd]); rv <- as.matrix(x[, rev])
  x$depth_fwd <- rowSums(fw); x$depth_rev <- rowSums(rv)

  pos_rows <- list(); run_rows <- list()
  for (r in sort(unique(samples$run))) {
    xr <- x[x$run == r, ]
    roles <- samples$role[samples$run == r]
    field <- xr[xr$role == "field" & xr$depth_fwd + xr$depth_rev >= min_depth &
                  xr$depth_fwd >= min_strand & xr$depth_rev >= min_strand, ]
    nc <- xr[xr$role == "negative", ]
    pc <- xr[xr$role == "positive", ]
    groups <- split(seq_len(nrow(field)), paste(field$gene, field$pos))
    groups <- groups[lengths(groups) >= min_barcodes]
    out <- lapply(groups, function(i) {
      f <- field[i, ]
      tot <- colSums(f[, fwd]) + colSums(f[, rev])
      top <- order(-tot)[1:2]
      b <- fwd[top]
      ff <- as.matrix(f[, b]) / f$depth_fwd
      fr <- as.matrix(f[, tolower(b)]) / f$depth_rev
      carries <- pmin(ff[, 1], ff[, 2], fr[, 1], fr[, 2]) >= floor
      pooled <- (as.matrix(f[, b]) + as.matrix(f[, tolower(b)])) / (f$depth_fwd + f$depth_rev)
      data.frame(run = r, gene = f$gene[1], pos = f$pos[1], base_1 = b[1], base_2 = b[2],
                 n_eligible = nrow(f), n_carrying = sum(carries),
                 share = round(mean(carries), 4),
                 median_minor_frac = round(stats::median(pmin(pooled[, 1], pooled[, 2])), 4),
                 field_median_depth = stats::median(f$depth_fwd + f$depth_rev),
                 stringsAsFactors = FALSE)
    })
    p <- if (length(out)) do.call(rbind, out) else
      cbind(empty_pos[, 1:9], field_median_depth = numeric())
    p$flagged <- p$share >= share
    # Controls: evidence at every reported position (the run's controls of a role summed).
    ctrl <- function(cx, gene, pos, b) {
      z <- cx[cx$gene == gene & cx$pos == pos, ]
      if (nrow(z) == 0) return(c(depth = 0, n1 = 0, n2 = 0, frac1 = NA_real_))
      d <- sum(z$depth_fwd + z$depth_rev)
      n1 <- sum(z[[b[1]]] + z[[tolower(b[1])]]); n2 <- sum(z[[b[2]]] + z[[tolower(b[2])]])
      c(depth = d, n1 = n1, n2 = n2, frac1 = if (d > 0) n1 / d else NA_real_)
    }
    if (nrow(p)) {
      ncv <- t(mapply(function(g, q, b1, b2) ctrl(nc, g, q, c(b1, b2)), p$gene, p$pos, p$base_1, p$base_2))
      pcv <- t(mapply(function(g, q, b1, b2) ctrl(pc, g, q, c(b1, b2)), p$gene, p$pos, p$base_1, p$base_2))
      p$nc_depth <- ncv[, "depth"]; p$nc_reads_base_1 <- ncv[, "n1"]; p$nc_reads_base_2 <- ncv[, "n2"]
      has_nc <- any(roles == "negative")
      p$nc_frac_of_field <- if (has_nc) round(p$nc_depth / p$field_median_depth, 4) else NA_real_
      p$nc_over <- if (has_nc) p$nc_depth >= nc_min_reads & p$nc_depth / p$field_median_depth >= nc_frac else NA
      p$pc_depth <- pcv[, "depth"]
      p$pc_frac_base_1 <- if (any(roles == "positive")) round(pcv[, "frac1"], 4) else NA_real_
      p$field_median_depth <- NULL
    } else p <- empty_pos
    rownames(p) <- NULL

    fl <- p[p$flagged, ]
    n_nc <- sum(roles == "negative"); n_pc <- sum(roles == "positive")
    nc_max <- if (nrow(nc)) max(nc$depth_fwd + nc$depth_rev) else 0
    status <- if (nrow(p) == 0) "NOT_ASSESSABLE" else if (nrow(fl) > 0) "FAIL" else "PASS"
    reasons <- character()
    if (status == "NOT_ASSESSABLE")
      reasons <- c(reasons, sprintf("no position had >= %d eligible field barcodes (depth >= %d, >= %d reads per strand)",
                                    min_barcodes, min_depth, min_strand))
    if (nrow(fl) > 0)
      reasons <- c(reasons, sprintf("shared allele pattern in >= %.0f%% of field barcodes at %s",
                                    100 * share, paste0(fl$gene, ":", fl$pos, collapse = ", ")))
    nc_over_any <- if (n_nc > 0 && nrow(p) > 0) any(p$nc_over) else NA
    nc_max_frac <- if (n_nc > 0 && nrow(p) > 0) max(p$nc_frac_of_field) else NA_real_
    if (isTRUE(nc_over_any)) {
      ov <- p[p$nc_over, ]
      reasons <- c(reasons, sprintf("negative control over the cutoff (>= %.0f%% of the field median depth and >= %d reads) at %s%s",
                                    100 * nc_frac, nc_min_reads,
                                    paste0(ov$gene, ":", ov$pos, " (", sprintf("%.1f%%", 100 * ov$nc_frac_of_field), ", ",
                                           ov$nc_depth, " reads)", collapse = ", "),
                                    if (nc_over == "fail") "" else "; status unchanged (nc_over = report)"))
      if (nc_over == "fail" && status != "FAIL") status <- "FAIL"
    }
    if (n_nc == 0) reasons <- c(reasons, "no negative control in this run")
    run_rows[[r]] <- data.frame(
      run = r, status = status,
      n_field = sum(roles == "field"), n_positions_assessed = nrow(p), n_flagged = nrow(fl),
      flagged_positions = if (nrow(fl)) paste0(fl$gene, ":", fl$pos, " ", fl$base_1, "/", fl$base_2,
                                               " share ", fl$share, collapse = "; ") else "",
      max_share = if (nrow(p)) max(p$share) else NA_real_,
      n_negative_controls = n_nc, nc_max_depth = nc_max,
      nc_max_frac_of_field = nc_max_frac, nc_over_cutoff = nc_over_any,
      n_positive_controls = n_pc,
      reasons = paste(reasons, collapse = "; "),
      stringsAsFactors = FALSE)
    pos_rows[[r]] <- p[p$n_carrying > 0, ]
  }
  runs <- do.call(rbind, run_rows); rownames(runs) <- NULL
  positions <- if (length(pos_rows)) do.call(rbind, pos_rows) else empty_pos
  rownames(positions) <- NULL
  list(positions = positions, runs = runs)
}

# Names of the runs that failed the check and were NOT masked (action "report"), whose
# calls therefore feed the frequency, haplotype and GRC tables. `run_qc` is the
# *_run_qc.csv table (columns run, status, action); NULL or empty gives character(0).
nr_unmasked_failed_runs <- function(run_qc) {
  if (is.null(run_qc) || nrow(run_qc) == 0) return(character())
  as.character(run_qc$run[run_qc$status %in% "FAIL" & !run_qc$action %in% "mask"])
}

# Apply a run verdict to the panel calls. "mask" (default): every panel cell of a
# FAIL run loses its genotype, resistance and mixed flag (counts are kept) and its
# call reads "run failed background check". "report": calls are kept, labelled by
# the run_background column only. "stop" is handled by the caller. Every row gets
# run_background = the run's status.
nr_apply_run_background <- function(panel_calls, runs, action = "mask") {
  if (!action %in% c("mask", "report", "stop"))
    stop("run_background_action must be 'mask', 'report' or 'stop', got '", action, "'")
  panel_calls$run_background <- runs$status[match(panel_calls$run, runs$run)]
  if (action == "mask") {
    bad <- panel_calls$run_background %in% "FAIL"
    panel_calls$genotype[bad]  <- NA_integer_
    panel_calls$resistant[bad] <- NA_integer_
    panel_calls$mixed[bad]     <- NA
    panel_calls$call[bad]      <- "run failed background check"
  }
  panel_calls
}
