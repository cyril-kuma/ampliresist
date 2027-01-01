# ============================================================================
# _k13_phasing.R  —  which kelch13 WHO markers may be reported, and their haplotypes.
#
# Not an entrypoint; sourced by 02_genotype_calls.R and tests/test_k13_phasing.R.
# Base R only. Input is the read-level output of bin/phase_k13_markers.py (stage 12c).
#
# A kelch13 marker is held to the same rules as the rest of the panel
# (docs/k13_who_framework_note.md): not below the depth threshold, not at a similar
# fraction in most samples of the run, not in the negative control.
#
#   above_threshold  callable reads >= min_depth, marker reads >= min_alt_reads and a
#                    marker share >= min_frac (the panel's --mixed_min_frac)
#   carries          a barcode carries a marker when both the reference and the marker
#                    amino acid hold >= floor of its callable reads (a fixed marker is not
#                    "similar in most samples": both alleles must be present)
#   run_background   a marker carried by >= share of >= min_barcodes eligible field
#                    barcodes of a run (callable reads >= min_depth) is run background
#   nc_carries       the run's negative control holds >= nc_min_reads of the marker and
#                    >= nc_min_frac of the median callable reads of the run's eligible field
#                    barcodes at that codon (the panel's negative-control cutoff, relative to
#                    the run's own depth: a fixed count is crossed by a deep run's cross-talk)
#   excluded         run_background or nc_carries: dropped from phasing, its rows labelled
#
# Haplotypes: the markers that are above_threshold and not excluded in a barcode are
# its phased markers. A read is phased when at every phased codon it shows the reference
# amino acid or any phased marker's amino acid (two markers at one codon count as one
# codon); its haplotype lists the phased markers it carries ("WT" for none). Other reads
# are counted as unphased, never given a haplotype. Rows of a run that failed the
# run-level check (stage 13's *_run_qc.csv) carry its status in run_background.
# ============================================================================

nr_k13_parse <- function(aa_change) {
  data.frame(aa_change = aa_change, ref_aa = substr(aa_change, 1, 1),
             codon = as.integer(substr(aa_change, 2, nchar(aa_change) - 1)),
             mut_aa = substr(aa_change, nchar(aa_change), nchar(aa_change)),
             stringsAsFactors = FALSE)
}

# support: run, ont_barcode, aa_change, classification, callable_reads, ref_reads, mut_reads,
#          mut_fraction ...   codons: named list "run|barcode" -> data.frame(c441 = "P", ...)
# samples: run, ont_barcode, sample_id, role.   run_qc: run, status (or NULL).
nr_k13_phasing <- function(support, codons, samples, run_qc = NULL, min_depth = 50,
                           min_frac = 0.10, min_alt_reads = 5, floor = 0.05, share = 0.80,
                           min_barcodes = 5, nc_min_reads = 10, nc_min_frac = 0.05) {
  x <- merge(support, samples[, c("run", "ont_barcode", "sample_id", "role")],
             by = c("run", "ont_barcode"))
  x$mut_fraction <- ifelse(x$callable_reads > 0, x$mut_reads / x$callable_reads, NA_real_)
  x$above_threshold <- x$callable_reads >= min_depth & x$mut_reads >= min_alt_reads &
    !is.na(x$mut_fraction) & x$mut_fraction >= min_frac
  x$carries <- x$callable_reads >= min_depth & !is.na(x$mut_fraction) &
    x$mut_fraction >= floor & x$ref_reads / pmax(x$callable_reads, 1) >= floor
  x$run_background_marker <- FALSE
  x$nc_carries <- FALSE
  for (r in unique(x$run)) {
    for (m in unique(x$aa_change[x$run == r])) {
      i <- x$run == r & x$aa_change == m
      f <- x[i & x$role == "field" & x$callable_reads >= min_depth, ]
      if (nrow(f) >= min_barcodes && mean(f$carries) >= share) x$run_background_marker[i] <- TRUE
      nc <- x[i & x$role == "negative", ]
      if (nrow(nc)) {
        nc_reads <- sum(nc$mut_reads)
        field_depth <- if (nrow(f)) median(f$callable_reads) else 0   # no eligible field barcode: the fixed count alone
        if (nc_reads >= nc_min_reads && nc_reads >= nc_min_frac * field_depth) x$nc_carries[i] <- TRUE
      }
    }
  }
  x$excluded <- x$run_background_marker | x$nc_carries
  x$phased_marker <- x$above_threshold & !x$excluded
  x$run_background <- if (!is.null(run_qc)) run_qc$status[match(x$run, run_qc$run)] else NA_character_

  hap_rows <- list()
  for (k in unique(paste(x$run, x$ont_barcode, sep = "|"))) {
    xs <- x[paste(x$run, x$ont_barcode, sep = "|") == k, ]
    ph <- nr_k13_parse(xs$aa_change[xs$phased_marker])
    ph <- ph[order(ph$codon, ph$aa_change), ]     # haplotype names list markers by codon
    rd <- codons[[k]]
    n_reads <- if (is.null(rd)) 0L else nrow(rd)
    id <- xs[1, c("run", "ont_barcode", "sample_id", "role", "run_background")]; rownames(id) <- NULL
    names_ph <- if (nrow(ph)) paste(ph$aa_change, collapse = "+") else "none"
    if (nrow(ph) == 0 || n_reads == 0) {
      hap_rows[[k]] <- cbind(id, phased_markers = names_ph,
                             haplotype = "none_detected", reads = 0L, fraction_of_phased = NA_real_,
                             cis_combination = FALSE, phased_reads = 0L, unphased_reads = 0L,
                             reads_total = n_reads, stringsAsFactors = FALSE)
      next
    }
    carried <- rep("", n_reads); ok <- rep(TRUE, n_reads)
    for (cd in unique(ph$codon)) {
      col <- rd[[paste0("c", cd)]]
      at <- ph[ph$codon == cd, ]
      ref_aa <- at$ref_aa[1]
      hit <- match(col, at$mut_aa)
      ok <- ok & (col == ref_aa | !is.na(hit))
      carried <- ifelse(!is.na(hit), ifelse(nzchar(carried), paste0(carried, "+", at$aa_change[hit]),
                                            at$aa_change[hit]), carried)
    }
    carried[carried == ""] <- "WT"
    tab <- sort(table(carried[ok]), decreasing = TRUE)
    n_ph <- sum(ok)
    hap_rows[[k]] <- if (n_ph == 0) {
      cbind(id, phased_markers = names_ph, haplotype = "none_phased", reads = 0L,
            fraction_of_phased = NA_real_, cis_combination = FALSE, phased_reads = 0L,
            unphased_reads = n_reads, reads_total = n_reads, stringsAsFactors = FALSE)
    } else {
      cbind(id, phased_markers = names_ph, haplotype = names(tab), reads = as.integer(tab),
            fraction_of_phased = round(as.integer(tab) / n_ph, 4),
            cis_combination = grepl("+", names(tab), fixed = TRUE), phased_reads = n_ph,
            unphased_reads = n_reads - n_ph, reads_total = n_reads, stringsAsFactors = FALSE)
    }
  }
  haps <- do.call(rbind, hap_rows); rownames(haps) <- NULL
  x <- x[order(x$run, x$ont_barcode), ]; rownames(x) <- NULL
  list(support = x, haplotypes = haps)
}

# Read every <stem>.k13_marker_support.tsv and .k13_read_codons.tsv.gz in a directory.
# Stems are <run>_<barcode>_k13, as for the base counts.
nr_k13_read_dir <- function(dir) {
  files <- list.files(dir, pattern = "\\.k13_marker_support\\.tsv$", full.names = TRUE)
  if (length(files) == 0) return(NULL)
  stem <- sub("\\.k13_marker_support\\.tsv$", "", basename(files))
  key <- paste(sub("_barcode\\d+_.*$", "", stem), sub("^.*_(barcode\\d+)_.*$", "\\1", stem), sep = "|")
  support <- do.call(rbind, lapply(seq_along(files), function(i) {
    s <- utils::read.delim(files[i], stringsAsFactors = FALSE)
    s$run <- sub("\\|.*$", "", key[i]); s$ont_barcode <- sub("^.*\\|", "", key[i]); s
  }))
  codons <- lapply(seq_along(files), function(i) {
    f <- file.path(dir, paste0(stem[i], ".k13_read_codons.tsv.gz"))
    utils::read.delim(f, stringsAsFactors = FALSE, colClasses = "character")
  })
  names(codons) <- key
  list(support = support, codons = codons)
}
