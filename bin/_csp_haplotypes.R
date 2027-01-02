# ============================================================================
# _csp_haplotypes.R  -  csp C-terminal amino-acid changes and haplotypes.
#
# Not an entrypoint; sourced by 02_genotype_calls.R and by tests/test_csp_haplotypes.R.
# Base R only.
#
# The csp amplicon covers codons 57-381 of the 397-residue 3D7 protein. The
# C-terminal window here is codons 272-381 (CDS 814-1143: the end of the central
# repeat to the amplicon end). Girgis et al. 2023 report every Ghanaian variant
# between residues 288 and 362, inside that window.
#
# Rules, per sample and codon (read counts from bin/pileup_base_counts.sh, strands
# summed, as for the panel markers in _panel_calls.R):
#   base     = the most frequent of A/C/G/T at the position, if depth >= min_depth
#              and it holds >= 50% of the reads; otherwise NA
#   codon    = the three bases; NA if any is NA (the codon is "uncalled")
#   mixed    = any of the three positions has a second base >= mixed_min_frac
#   aa       = the codon translated with the genetic code table (stop = "*")
# A sample's C-terminal haplotype is the list of amino-acid changes from 3D7 in
# residue order (e.g. "K299N+D327E"), "3D7" when there are none. It is NA, status
# "incomplete", when any codon of the window is uncalled or the csp amplicon was
# below the coverage threshold: a missing codon is never read as 3D7. Synonymous
# changes are listed apart and are not part of the haplotype.
# ============================================================================

NR_CSP_CTD_FIRST <- 272L
NR_CSP_CTD_LAST  <- 381L
NR_CSP_PUBLISHED_RANGE <- c(288L, 362L)   # Girgis et al. 2023: no variant outside

nr_read_cds <- function(path) {
  x <- readLines(path, warn = FALSE)
  toupper(paste(x[!startsWith(x, ">")], collapse = ""))
}

nr_translate_codon <- function(codon, genetic_code) {
  aa <- genetic_code$aa_letter[match(codon, genetic_code$codon)]
  ifelse(aa %in% "Stop", "*", aa)
}

# counts: run, ont_barcode, gene, pos, A C G T a c g t. samples: run, ont_barcode, sample_id.
# Returns one row per sample x codon of the window.
nr_csp_codon_calls <- function(counts, samples, ref_cds, genetic_code, min_depth,
                               mixed_min_frac, first = NR_CSP_CTD_FIRST, last = NR_CSP_CTD_LAST) {
  codons <- first:last
  pos <- as.vector(rbind(3L * (codons - 1L) + 1L, 3L * (codons - 1L) + 2L, 3L * (codons - 1L) + 3L))
  grid <- merge(samples[, c("run", "ont_barcode", "sample_id")], data.frame(pos = pos), by = NULL)
  cs <- counts[counts$gene == "csp" & counts$pos %in% pos, ]
  for (b in c("A", "C", "G", "T")) cs[[b]] <- cs[[b]] + cs[[tolower(b)]]
  grid <- merge(grid, cs[, c("run", "ont_barcode", "pos", "A", "C", "G", "T")],
                by = c("run", "ont_barcode", "pos"), all.x = TRUE)
  bases <- as.matrix(grid[, c("A", "C", "G", "T")])
  bases[is.na(bases)] <- 0
  depth <- rowSums(bases)
  top   <- max.col(bases, ties.method = "first")
  topn  <- bases[cbind(seq_len(nrow(bases)), top)]
  second <- if (nrow(bases)) apply(bases, 1, function(r) sort(r, decreasing = TRUE)[2]) else numeric()
  called <- depth >= min_depth & depth > 0 & topn / pmax(depth, 1) >= 0.5
  grid$base  <- ifelse(called, c("A", "C", "G", "T")[top], NA_character_)
  grid$depth <- depth
  grid$minor <- ifelse(depth > 0, second / pmax(depth, 1), 0)
  grid$codon_no <- (grid$pos - 1L) %/% 3L + 1L
  grid$cpos <- (grid$pos - 1L) %% 3L + 1L
  grid <- grid[order(grid$sample_id, grid$pos), ]
  key <- paste(grid$sample_id, grid$codon_no)
  out <- do.call(rbind, lapply(split(seq_len(nrow(grid)), factor(key, unique(key))), function(i) {
    data.frame(run = grid$run[i[1]], ont_barcode = grid$ont_barcode[i[1]],
               sample_id = grid$sample_id[i[1]], codon_no = grid$codon_no[i[1]],
               codon = if (anyNA(grid$base[i])) NA_character_ else paste(grid$base[i], collapse = ""),
               min_depth = min(grid$depth[i]), mixed = any(grid$minor[i] >= mixed_min_frac),
               stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  out$ref_codon <- substring(ref_cds, 3L * (out$codon_no - 1L) + 1L, 3L * out$codon_no)
  out$ref_aa <- nr_translate_codon(out$ref_codon, genetic_code)
  out$aa <- nr_translate_codon(out$codon, genetic_code)
  out$change <- ifelse(is.na(out$aa), NA_character_,
                       ifelse(out$aa == out$ref_aa, ifelse(out$codon == out$ref_codon, "ref", "synonymous"),
                              paste0(out$ref_aa, out$codon_no, out$aa)))
  out
}

# One row per sample. `csp_ok` is a named logical (sample_id -> csp amplicon above
# the coverage threshold); a sample absent from it counts as ok.
nr_csp_haplotypes <- function(codon_calls, csp_ok = logical()) {
  do.call(rbind, lapply(split(codon_calls, factor(codon_calls$sample_id, unique(codon_calls$sample_id))), function(d) {
    d <- d[order(d$codon_no), ]
    ok <- if (d$sample_id[1] %in% names(csp_ok)) isTRUE(csp_ok[[d$sample_id[1]]]) else TRUE
    n_unc <- sum(is.na(d$aa))
    complete <- ok && n_unc == 0
    aa_ch <- d$change[!is.na(d$change) & !(d$change %in% c("ref", "synonymous"))]
    data.frame(run = d$run[1], ont_barcode = d$ont_barcode[1], sample_id = d$sample_id[1],
               status = if (!ok) "amplicon below coverage threshold" else if (n_unc) "incomplete" else "called",
               codons_uncalled = n_unc,
               haplotype = if (!complete) NA_character_ else if (length(aa_ch)) paste(aa_ch, collapse = "+") else "3D7",
               n_aa_changes = if (complete) length(aa_ch) else NA_integer_,
               n_synonymous = sum(d$change %in% "synonymous"),
               mixed_codons = paste(d$codon_no[d$mixed & !is.na(d$aa)], collapse = "+"),
               stringsAsFactors = FALSE)
  }))
}

# Long table of non-reference codons (amino-acid and synonymous) for every sample
# whose window was read completely or not: each row is one observed codon.
nr_csp_changes <- function(codon_calls, range = NR_CSP_PUBLISHED_RANGE) {
  x <- codon_calls[!is.na(codon_calls$change) & !(codon_calls$change %in% "ref"),
                   c("run", "ont_barcode", "sample_id", "codon_no", "ref_codon", "codon",
                     "ref_aa", "aa", "change", "min_depth", "mixed")]
  x$in_published_range <- x$codon_no >= range[1] & x$codon_no <= range[2]
  rownames(x) <- NULL
  x
}

# Frequency of each haplotype among the samples that were read completely, overall
# and within each run.
nr_csp_haplotype_frequencies <- function(haps) {
  h <- haps[haps$status == "called", ]
  tab <- function(d, label) {
    if (!nrow(d)) return(NULL)
    t <- sort(table(d$haplotype), decreasing = TRUE)
    data.frame(run = label, haplotype = names(t), n = as.integer(t),
               n_called = nrow(d), frequency = round(as.integer(t) / nrow(d), 4),
               stringsAsFactors = FALSE)
  }
  out <- rbind(tab(h, "all runs"), do.call(rbind, lapply(split(h, h$run), function(d) tab(d, d$run[1]))))
  if (is.null(out)) out <- data.frame(run = character(), haplotype = character(), n = integer(),
                                      n_called = integer(), frequency = numeric())
  rownames(out) <- NULL
  out
}

# Frequency of each amino-acid change among the samples read completely. A mixed
# call counts by its majority codon, like everywhere else in the pipeline.
nr_csp_residue_frequencies <- function(codon_calls, haps) {
  called <- haps$sample_id[haps$status == "called"]
  d <- codon_calls[codon_calls$sample_id %in% called & !is.na(codon_calls$change) &
                     !(codon_calls$change %in% c("ref", "synonymous")), ]
  n <- length(called)
  if (!nrow(d)) return(data.frame(change = character(), codon_no = integer(), n = integer(),
                                  n_called = integer(), frequency = numeric()))
  t <- table(d$change)
  out <- data.frame(change = names(t), n = as.integer(t), stringsAsFactors = FALSE)
  out$codon_no <- as.integer(gsub("[^0-9]", "", out$change))
  out$n_called <- n
  out$frequency <- round(out$n / n, 4)
  out <- out[order(out$codon_no, -out$n), c("change", "codon_no", "n", "n_called", "frequency")]
  rownames(out) <- NULL
  out
}

# The csp C-terminal Clair3 records (sample_id, snp_id, genotype) as one row per
# position, in snp_id order, and one column per sample, in order of first
# appearance: the sample's genotype there, 0 where it has no record and 0 where its
# record's genotype is NA (a recurrent_het record, see nr_class_genotype). With no
# record (nothing passed the depth filter) it is the snp_id column alone, with no rows.
nr_csp_sample_calls <- function(records) {
  out <- data.frame(snp_id = sort(unique(as.character(records$snp_id)), method = "radix"),
                    stringsAsFactors = FALSE)
  for (id in unique(as.character(records$sample_id))) {
    r <- records[records$sample_id == id, ]
    out[[id]] <- r$genotype[match(out$snp_id, r$snp_id)]
  }
  out[is.na(out)] <- 0
  out
}
