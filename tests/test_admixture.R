#!/usr/bin/env Rscript
# Unit test for the computational admixture benchmark (tests/admixture/_admixture.R) on REAL
# base-count rows: per-strand counts of published blood spots (Girgis et al. 2023, ENA
# PRJEB60231), made by stage 07's minimap2 command and bin/pileup_base_counts.sh, restricted
# to the crt, dhfr, dhps, mdr1 and k13 amplicon windows. No download, no container.
# Run from the repo root: Rscript tests/test_admixture.R
source("bin/_panel_calls.R")
source("tests/admixture/_admixture.R")
ROOT <- "."

fails <- 0
check <- function(what, ok) {
  if (!isTRUE(ok)) { fails <<- fails + 1; cat("FAIL:", what, "\n") } else cat("ok:  ", what, "\n")
}

fx <- utils::read.delim(gzfile("tests/admixture/fixtures/real_base_counts.tsv.gz"), stringsAsFactors = FALSE)
markers <- adm_markers(ROOT); windows <- adm_windows(ROOT)
dflt <- adm_pipeline_defaults(ROOT)
donor_key <- paste(fx$run, fx$ont_barcode, sep = "_")
donors <- split(fx, donor_key)

check("the pipeline defaults are read from nextflow.config",
      dflt$min_cov == 50 && dflt$mixed_min_frac == 0.10)
check("17 key markers, sorted, with polarity (dhps_1310_GC reference carries the mutant)",
      nrow(markers) == 17 && !is.unsorted(markers$snp_id) &&
        markers$ref_is_mutant[markers$snp_id == "dhps_1310_GC"] && sum(markers$ref_is_mutant) == 1)
check("five amplicon windows, kelch13 named k13", setequal(windows$gene, c("crt", "dhfr", "dhps", "mdr1", "k13")))

# -- the single-clone rule on real donors -------------------------------------------------
seconds <- lapply(donors, adm_window_second_bases, windows = windows)
check("8 real runs: the literal rule (every window position) passes no donor: dhfr context noise",
      sum(vapply(donors, function(x) adm_donor_rule(x, markers, windows)$ok, NA)) == 0)
check("fewer than 5 runs: no position is called systematic",
      length(adm_systematic_positions(seconds[1:4])) == 0)
sysp <- adm_systematic_positions(seconds, share = 0.25)
check("systematic positions at >= 25% of 8 runs include dhfr 27, 133, 175 (context noise)",
      all(c("dhfr 27", "dhfr 133", "dhfr 175") %in% sysp))
check("no systematic position at the default 50% other than the dhfr context sites",
      all(grepl("^dhfr", adm_systematic_positions(seconds))))
verdict <- do.call(rbind, lapply(donors, function(x) adm_donor_rule(x, markers, windows, ignore = sysp)))
check("with them ignored, 5 of 8 real runs are single-clone donors", sum(verdict$ok) == 5)
check("a failing donor names a window position", all(grepl("window position", verdict$reason[!verdict$ok])))
good <- donors[[rownames(verdict)[verdict$ok][1]]]
thin <- good; thin[, c(ADM_FWD, ADM_REV)] <- floor(thin[, c(ADM_FWD, ADM_REV)] / 50)
v <- adm_donor_rule(thin, markers, windows)
check("the same donor thinned 50-fold fails on depth, naming the markers", !v$ok && grepl("fewer than 1000 reads", v$reason))
v <- adm_donor_rule(thin, markers, windows, lab_line = TRUE)
check("depth applies to a lab line too", !v$ok)
bad <- donors[[rownames(verdict)[!verdict$ok][1]]]
check("a lab line skips the strand test (single by label) once its depth is enough",
      adm_donor_rule(bad, markers, windows, lab_line = TRUE)$ok == (verdict$min_panel_depth[!verdict$ok][1] >= 1000))
j <- which(good$gene == "crt" & good$pos == 200)
check("the real donor has reads at crt 200, inside the crt window", length(j) == 1)
both <- good
both[j, ADM_FWD] <- c(200, 0, 0, 100); both[j, ADM_REV] <- c(200, 0, 0, 100)
check("a second base at 33% on each strand fails a donor",
      !adm_donor_rule(both, markers, windows, ignore = sysp)$ok)
fwd_only <- good
fwd_only[j, ADM_FWD] <- c(300, 0, 0, 30); fwd_only[j, ADM_REV] <- c(300, 0, 0, 0)
check("a second base on the forward strand only (context noise) does not fail a donor",
      adm_donor_rule(fwd_only, markers, windows, ignore = sysp)$ok)

# -- mixtures of real donors ---------------------------------------------------------------
ids <- rownames(verdict)[verdict$ok]
cnt <- fx[donor_key %in% ids, ]
prof <- adm_panel_profiles(cnt, markers); names(prof) <- sub(" ", "_", names(prof))
dc <- nr_panel_calls(cnt, markers, unique(cnt[, c("run", "ont_barcode")]),
                     min_depth = 50, mixed_min_frac = 0.10)
dc$donor <- paste(dc$run, dc$ont_barcode, sep = "_")
calls <- split(dc, dc$donor)
design <- adm_design(c(0, 1, 2, 3, 5, 7.5, 10, 15, 20, 30, 50) / 100, c(50, 100, 250, 500, 1000, 2000, 5000), 20)
check("the design is 11 shares x 7 depths x 20 draws", nrow(design) == 1540)

pair <- NULL
for (a in ids) for (b in ids) if (a != b && is.null(pair)) {
  ga <- calls[[a]]$genotype; gb <- calls[[b]]$genotype
  if (any(!is.na(ga) & !is.na(gb) & ga != gb & !calls[[a]]$mixed %in% TRUE & !calls[[b]]$mixed %in% TRUE))
    pair <- c(a, b)
}
check("two real donors carry different alleles at a panel marker", !is.null(pair))
sc <- function(seed) adm_score_pair(prof[[pair[1]]], prof[[pair[2]]], calls[[pair[1]]], calls[[pair[2]]],
                                    markers, design, paste(pair, collapse = " "), seed, 50, 0.10)
r1 <- sc(7); r2 <- sc(7); r3 <- sc(8)
check("the same seed gives identical tables", identical(r1, r2))
check("another seed gives another table", !identical(r1, r3))
check("every row counts 20 draws", all(r1$n_draws == 20))
disc <- r1[r1$direction != "none", ]
check("a discordant marker appears as resistant_minor or sensitive_minor", nrow(disc) > 0)
hi <- disc[disc$share == 0.5 & disc$depth == 5000, ]
check("a 50% minor at 5,000 reads is flagged mixed in every scored draw", all(hi$n_flag == hi$n_scored) && all(hi$n_scored > 0))
lo <- disc[disc$share == 0.2 & disc$depth == 5000, ]
check("the observed minor share at a 20% set share, 5,000 reads, is within 3 points",
      all(abs(lo$obs_sum / lo$n_obs - 0.2) < 0.03))
check("majority accuracy is perfect below 50% where the donors are clean",
      all(disc$n_maj_ok[disc$share <= 0.3 & disc$depth >= 1000] == disc$n_maj[disc$share <= 0.3 & disc$depth >= 1000]))
same <- r1[r1$direction == "none", ]
check("donors carrying the same allele give rows", nrow(same) > 0)
sm <- adm_summarise(cbind(a = pair[1], b = pair[2], r1, stringsAsFactors = FALSE), reps = 50, seed = 3)
sm <- sm[sm$marker != "ALL", ]
check("no mixture is true where donors carry the same allele: false_flag kind and no observed minor",
      all(sm$kind[sm$direction == "none"] == "false_flag") && all(is.na(sm$observed_minor[sm$direction == "none"])))
check("0% minor of a discordant pair is never a true minor: false_flag kind and no observed minor",
      all(sm$kind[sm$set_share == 0] == "false_flag") && all(is.na(sm$observed_minor[sm$set_share == 0])) &&
        all(sm$kind[sm$direction != "none" & sm$set_share > 0] == "detection"))
check("distinct pair names give distinct seeds, in either order",
      adm_seed(1, "F_barcode01 F_barcode02") != adm_seed(1, "F_barcode02 F_barcode01") &&
        length(unique(vapply(sprintf("F_barcode%02d F_barcode%02d", rep(1:22, each = 22), rep(1:22, 22)),
                             function(k) adm_seed(1, k), 1))) == 484)

# -- the call is the pipeline's own ------------------------------------------------------
m <- markers[markers$snp_id == "mdr1_551_AT", ]
y <- adm_call_marker(m, matrix(c(0, 0, 0, 0, 0, 0, 0, 0,
                                 450, 0, 0, 0, 450, 0, 0, 0,
                                 400, 0, 0, 50, 400, 0, 0, 50), 3, byrow = TRUE), 50, 0.10)
check("adm_call_marker returns nr_panel_calls rows in order: not callable, sensitive, mixed",
      identical(y$call, c("not callable", "sensitive", "mixed, sensitive majority")))

# -- the donor-resampled interval -----------------------------------------------------------
cells <- data.frame(a = rep(c("d1", "d2", "d3", "d4"), each = 1), b = c("d2", "d3", "d4", "d1"),
                    marker = "mdr1_551_AT", direction = "resistant_minor", share = 0.1, depth = 500L,
                    n_draws = 20, n_scored = 20, n_flag = c(20, 20, 10, 0), n_maj = 20, n_maj_ok = 20,
                    obs_sum = c(2, 2, 2, 2), n_obs = 20, stringsAsFactors = FALSE)
s <- adm_summarise(cells, reps = 200, seed = 3)
all_row <- s[s$marker == "ALL", ]
check("point estimate = 50 / 80 flags", abs(all_row$flag_rate - 50 / 80) < 1e-12)
check("the interval holds the estimate and is not degenerate",
      all_row$flag_lo <= all_row$flag_rate && all_row$flag_rate <= all_row$flag_hi && all_row$flag_lo < all_row$flag_hi)
check("the marker row and the pooled row agree for one marker", abs(s$flag_rate[s$marker == "mdr1_551_AT"] - all_row$flag_rate) < 1e-12)
check("the observed minor share is 0.1", abs(all_row$observed_minor - 0.1) < 1e-12)
check("summary is reproducible", identical(s, adm_summarise(cells, reps = 200, seed = 3)))

if (fails > 0) { cat(fails, "check(s) failed\n"); quit(status = 1) }
cat("all checks passed\n")
