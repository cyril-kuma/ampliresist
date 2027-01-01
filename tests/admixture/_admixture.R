# ============================================================================
# _admixture.R  -  functions of the computational admixture benchmark.
#
# Not an entrypoint; sourced by select_donors.R, mix_score.R and tests/test_admixture.R.
# Base R plus readxl (already needed by the marker-table test). Call the pipeline's
# own bin/_panel_calls.R (nr_panel_calls) for every call; nothing here decides a call.
#
# Vocabulary. A "donor" is one single-clone library (flowcell + barcode). A "pair"
# is an ordered (major donor A, minor donor B) from the same flowcell. A "draw" is
# one mixture: minor share s and depth D. At a marker where A and B carry different
# majority alleles the truth is a mixture of share s (direction resistant_minor or
# sensitive_minor, by what B carries); where they carry the same allele, or s = 0,
# the truth is a single allele and every mixed flag is a false flag.
# ============================================================================

ADM_FWD <- c("A", "C", "G", "T")
ADM_REV <- c("a", "c", "g", "t")
ADM_WINDOW_GENES <- c("crt", "dhfr", "dhps", "mdr1", "k13")

# Pipeline defaults, read from nextflow.config so the benchmark cannot drift from them.
adm_pipeline_defaults <- function(root) {
  cfg <- readLines(file.path(root, "nextflow.config"))
  num <- function(name) {
    l <- grep(paste0("^\\s*", name, "\\s*="), cfg, value = TRUE)[1]
    as.numeric(sub("^.*=\\s*([0-9.]+).*$", "\\1", l))
  }
  list(min_cov = num("min_cov"), mixed_min_frac = num("mixed_min_frac"))
}

# The 17 key panel markers with polarity, as stage 13 builds them (02_genotype_calls.R):
# ref_is_mutant when the amino acid the reference codon encodes is not the table's aa_ref.
adm_markers <- function(root) {
  d  <- as.data.frame(readxl::read_xlsx(file.path(root, "assets/resources/DR_variant_info_v2.xlsx")))
  gc <- utils::read.csv(file.path(root, "assets/resources/genetic_code.csv"), stringsAsFactors = FALSE)
  aa <- setNames(gc$aa_letter, gc$codon)
  d  <- d[as.character(d$key_snp) %in% c("TRUE", "1"), ]
  m <- data.frame(snp_id = d$snp_id, aa_mut_name = d$aa_mut_name, gene = d$gene_short_name,
                  pos = as.integer(d$pos_in_gene_coding),
                  ref_is_mutant = unname(aa[toupper(d$codon_ref)]) != d$aa_ref,
                  stringsAsFactors = FALSE)
  m <- m[order(m$snp_id), ]   # nr_panel_calls returns its rows in snp_id order
  rownames(m) <- NULL
  m
}

adm_windows <- function(root) {
  w <- utils::read.csv(file.path(root, "assets/resources/amplicon_gene_positions.csv"),
                       stringsAsFactors = FALSE)
  w$gene[w$gene == "kelch13"] <- "k13"
  w[w$gene %in% ADM_WINDOW_GENES, c("gene", "amplicon_start", "amplicon_end")]
}

# Positions of the crt, dhfr, dhps, mdr1 and k13 windows where a non-majority base holds
# >= second_frac of the reads on BOTH strands. Positions with fewer than min_strand reads on
# a strand are not assessed. Returns data.frame(gene, pos, assessed, second) for the window
# positions the donor has reads at.
adm_window_second_bases <- function(x, windows, second_frac = 0.02, min_strand = 100) {
  w <- merge(x, windows, by = "gene")
  w <- w[w$pos >= w$amplicon_start & w$pos <= w$amplicon_end, ]
  f <- as.matrix(w[, ADM_FWD]); r <- as.matrix(w[, ADM_REV])
  nf <- rowSums(f); nr <- rowSums(r)
  sec <- (f / pmax(nf, 1) >= second_frac) & (r / pmax(nr, 1) >= second_frac)
  sec[cbind(seq_len(nrow(w)), max.col(f + r, ties.method = "first"))] <- FALSE
  assessed <- nf >= min_strand & nr >= min_strand
  data.frame(key = paste(w$gene, w$pos), gene = w$gene, pos = w$pos, assessed = assessed,
             second = assessed & rowSums(sec) > 0, stringsAsFactors = FALSE)
}

# Positions where the platform, not the donor, puts a second base on both strands: the
# position is flagged in >= share of the >= min_runs assessed runs of a flowcell. In
# R10.4.1 blood spots a few dhfr positions (homopolymer and GC context, e.g. dhfr 27, 133,
# 175) do it in every run, so a rule read literally at every position would exclude every
# donor. `seconds` is a list of adm_window_second_bases tables, one per run of ONE flowcell.
adm_systematic_positions <- function(seconds, share = 0.5, min_runs = 5) {
  if (length(seconds) < min_runs) return(character())
  all <- do.call(rbind, seconds)
  n_ass <- tapply(all$assessed, all$key, sum); n_sec <- tapply(all$second, all$key, sum)
  names(n_ass)[n_ass >= min_runs & n_sec / pmax(n_ass, 1) >= share]
}

# Single-clone rule for one donor. `x` holds the donor's base-count rows (columns gene,
# pos, A C G T a c g t). A donor passes when
#   * every panel position has >= min_reads reads, and
#   * (unless it is a lab line, single by label) no position in the crt, dhfr, dhps, mdr1
#     and k13 amplicon windows has a non-majority base at >= second_frac of the reads on
#     BOTH strands (adm_window_second_bases), except the flowcell's systematic positions
#     named in `ignore` (adm_systematic_positions), which say nothing about the donor.
adm_donor_rule <- function(x, markers, windows, lab_line = FALSE, min_reads = 1000,
                           second_frac = 0.02, min_strand = 100, ignore = character()) {
  out <- function(ok, reason, depth = NA_real_, noisy = 0L)
    data.frame(ok = ok, reason = reason, min_panel_depth = depth, noisy_positions = noisy,
               stringsAsFactors = FALSE)
  if (is.null(x) || nrow(x) == 0) return(out(FALSE, "no base counts"))
  mk_i  <- match(paste(markers$gene, markers$pos), paste(x$gene, x$pos))
  depth <- ifelse(is.na(mk_i), 0, rowSums(x[mk_i, c(ADM_FWD, ADM_REV)]))
  dmin  <- min(depth)
  if (any(depth < min_reads)) {
    low <- markers$snp_id[depth < min_reads]
    return(out(FALSE, sprintf("fewer than %d reads at %d panel position(s), e.g. %s",
                              min_reads, length(low), paste(utils::head(low, 3), collapse = ", ")), dmin))
  }
  if (lab_line) return(out(TRUE, "lab line (single clone by label)", dmin))
  s <- adm_window_second_bases(x, windows, second_frac, min_strand)
  bad <- s$second & !s$key %in% ignore
  if (any(bad)) {
    ex <- utils::head(s$key[bad], 3)
    return(out(FALSE, sprintf("a second base at >= %g%% of the reads on both strands at %d window position(s), e.g. %s",
                              100 * second_frac, sum(bad), paste(ex, collapse = ", ")), dmin, sum(bad)))
  }
  out(TRUE, "single clone", dmin, 0L)
}

# Draw n multinomial vectors with per-row sizes, by sequential binomials, so one call
# covers every (share, depth, draw) of a pair at a marker. p has k cells summing to 1.
adm_rmultinom <- function(size, p) {
  k <- length(p); out <- matrix(0, length(size), k); left <- size; rem <- 1
  for (j in seq_len(k - 1)) {
    pj <- if (rem <= 1e-12) 0 else min(1, max(0, p[j] / rem))
    out[, j] <- stats::rbinom(length(size), left, pj)
    left <- left - out[, j]; rem <- rem - p[j]
  }
  out[, k] <- left
  out
}

# Mixtures at one position. a, b: the donors' 8 counts (A C G T a c g t). Every row of the
# design has a minor share and a depth: the minor reads are drawn from b's base-by-strand
# distribution, the rest from a's. Returns a matrix with the 8 counts of each mixture.
adm_mix_position <- function(a, b, share, depth) {
  n_minor <- stats::rbinom(length(depth), depth, share)
  adm_rmultinom(depth - n_minor, a / sum(a)) + adm_rmultinom(n_minor, b / sum(b))
}

adm_design <- function(shares, depths, draws)
  expand.grid(draw = seq_len(draws), depth = depths, share = shares, KEEP.OUT.ATTRS = FALSE)

adm_seed <- function(seed, key) {
  # polynomial rolling hash: names that differ anywhere, in any order, get different seeds
  h <- 5381
  for (u in utf8ToInt(key)) h <- (h * 131 + u) %% 2147483629
  as.integer((h + seed) %% 2147483629)
}

# Base-count rows of the donors: one row per donor per panel position, as nr_panel_calls reads them.
adm_panel_profiles <- function(counts, markers) {
  key <- paste(counts$run, counts$ont_barcode, counts$gene, counts$pos)
  donors <- unique(paste(counts$run, counts$ont_barcode))
  prof <- lapply(donors, function(d) {
    i <- match(paste(d, markers$gene, markers$pos), key)
    m <- as.matrix(counts[i, c(ADM_FWD, ADM_REV)]); m[is.na(m)] <- 0
    rownames(m) <- markers$snp_id; m
  })
  names(prof) <- donors
  prof
}

# Calls of one marker for a table of mixtures (each row of `cnt8` is one mixture's 8 counts)
# by the pipeline's own nr_panel_calls. Returns nr_panel_calls' rows, in the order of cnt8.
adm_call_marker <- function(marker, cnt8, min_depth, mixed_min_frac) {
  id <- as.character(seq_len(nrow(cnt8)))
  counts <- data.frame(run = "mix", ont_barcode = id, gene = marker$gene, pos = marker$pos,
                       cnt8, stringsAsFactors = FALSE)
  names(counts)[5:12] <- c(ADM_FWD, ADM_REV)
  x <- nr_panel_calls(counts, marker[, c("snp_id", "ref_is_mutant")],
                      data.frame(run = "mix", ont_barcode = id, stringsAsFactors = FALSE),
                      min_depth = min_depth, mixed_min_frac = mixed_min_frac)
  x[match(id, x$ont_barcode), ]
}

# Score the mixtures of one ordered pair at every marker both donors can be scored at.
# Returns one row per (marker, direction, share, depth) with the sums the bootstrap needs.
adm_score_pair <- function(profA, profB, callsA, callsB, markers, design, seed_key, seed,
                           min_depth, mixed_min_frac) {
  set.seed(adm_seed(seed, seed_key))
  rows <- list()
  for (m in seq_len(nrow(markers))) {
    mk <- markers[m, ]
    gA <- callsA$genotype[m]; gB <- callsB$genotype[m]
    # A donor that is itself mixed or has no majority allele here is no clean truth.
    if (is.na(gA) || is.na(gB) || isTRUE(callsA$mixed[m]) || isTRUE(callsB$mixed[m])) next
    cnt8 <- adm_mix_position(profA[m, ], profB[m, ], design$share, design$depth)
    x <- adm_call_marker(mk, cnt8, min_depth, mixed_min_frac)
    res_a <- if (mk$ref_is_mutant) 1L - gA else gA
    res_b <- if (mk$ref_is_mutant) 1L - gB else gB
    direction <- if (gA == gB) "none" else if (res_b == 1L) "resistant_minor" else "sensitive_minor"
    scored <- !is.na(x$mixed)
    flag   <- scored & x$mixed %in% TRUE
    maj    <- !is.na(x$resistant) & (design$share < 0.5 | direction == "none")
    maj_ok <- maj & x$resistant == res_a
    has_obs <- direction != "none" & design$share > 0 & x$depth > 0
    minor_n <- if (gB == 1L) x$alt_count else x$ref_count
    obs <- ifelse(has_obs, minor_n / x$depth, 0)
    g <- paste(design$share, design$depth)
    agg <- function(v) as.numeric(rowsum(as.numeric(v), g, reorder = FALSE)[, 1])
    first <- !duplicated(g)
    rows[[length(rows) + 1]] <- data.frame(
      marker = mk$snp_id, direction = direction, share = design$share[first],
      depth = design$depth[first], n_draws = agg(rep(1, nrow(design))),
      n_scored = agg(scored), n_flag = agg(flag), n_maj = agg(maj), n_maj_ok = agg(maj_ok),
      obs_sum = agg(obs), n_obs = agg(has_obs), stringsAsFactors = FALSE)
  }
  if (length(rows)) do.call(rbind, rows) else NULL
}

# Percentile interval of a ratio of sums, resampling donors with replacement: each
# replicate gives donor d a multiplicity m_d; a pair (A, B) then weighs m_A * m_B.
# num, den: pairs x cells matrices of sums; W: reps x pairs weights.
adm_boot_ratio <- function(num, den, W) {
  est <- colSums(num) / colSums(den)
  N <- W %*% num; D <- W %*% den
  R <- N / D; R[!is.finite(R)] <- NA
  ci <- apply(R, 2, function(v) if (sum(!is.na(v)) < 20) c(NA_real_, NA_real_)
                               else stats::quantile(v, c(0.025, 0.975), names = FALSE, na.rm = TRUE))
  list(est = est, lo = ci[1, ], hi = ci[2, ])
}

adm_boot_weights <- function(pairs, reps, seed) {
  set.seed(adm_seed(seed, "bootstrap"))
  donors <- sort(unique(c(pairs$a, pairs$b)))
  ia <- match(pairs$a, donors); ib <- match(pairs$b, donors)
  t(matrix(vapply(seq_len(reps), function(i) {
    m <- tabulate(sample.int(length(donors), replace = TRUE), length(donors))
    as.numeric(m[ia] * m[ib])
  }, numeric(nrow(pairs))), nrow = nrow(pairs)))
}

# cells: rows from adm_score_pair plus columns a, b (donor ids). Returns one table per
# (marker or ALL, direction, share, depth) with rates and 95% intervals over donors.
adm_summarise <- function(cells, reps = 500, seed = 1) {
  pairs <- unique(cells[, c("a", "b")]); pairs$i <- seq_len(nrow(pairs))
  cells$p <- pairs$i[match(paste(cells$a, cells$b), paste(pairs$a, pairs$b))]
  W <- adm_boot_weights(pairs, reps, seed)
  one <- function(level) {
    key <- if (level == "marker") paste(cells$marker, cells$direction, cells$share, cells$depth, sep = "\t")
           else paste("ALL", cells$direction, cells$share, cells$depth, sep = "\t")
    ukey <- unique(key); ci <- match(key, ukey)
    # a pair can hold several markers under ALL, so add rather than assign
    mat <- function(col) {
      m <- matrix(0, nrow(pairs), length(ukey))
      s <- rowsum(cells[[col]], paste(cells$p, ci), reorder = FALSE)
      sp <- strsplit(rownames(s), " ", fixed = TRUE)
      m[cbind(as.integer(vapply(sp, `[`, "", 1)), as.integer(vapply(sp, `[`, "", 2)))] <- s[, 1]
      m
    }
    flag <- adm_boot_ratio(mat("n_flag"), mat("n_scored"), W)
    acc  <- adm_boot_ratio(mat("n_maj_ok"), mat("n_maj"), W)
    obs  <- adm_boot_ratio(mat("obs_sum"), mat("n_obs"), W)
    f <- do.call(rbind, strsplit(ukey, "\t", fixed = TRUE))
    share <- as.numeric(f[, 3]); direction <- f[, 2]
    tot <- function(col) as.numeric(rowsum(cells[[col]], ci, reorder = TRUE)[, 1])
    data.frame(marker = f[, 1], direction = direction, set_share = share, depth = as.integer(f[, 4]),
               kind = ifelse(direction != "none" & share > 0, "detection", "false_flag"),
               n_pairs = as.integer(tabulate(ci[!duplicated(paste(cells$p, ci))], length(ukey))),
               n_draws = tot("n_draws"), n_scored = tot("n_scored"),
               flag_rate = flag$est, flag_lo = flag$lo, flag_hi = flag$hi,
               majority_accuracy = acc$est, accuracy_lo = acc$lo, accuracy_hi = acc$hi,
               observed_minor = obs$est, observed_lo = obs$lo, observed_hi = obs$hi,
               not_scored = 1 - tot("n_scored") / tot("n_draws"), stringsAsFactors = FALSE)
  }
  out <- rbind(one("marker"), one("all"))
  out[order(out$marker != "ALL", out$marker, out$direction, out$set_share, out$depth), ]
}
