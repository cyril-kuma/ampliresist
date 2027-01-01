#!/usr/bin/env Rscript
# Unit test for bin/_run_background.R (run-level background / contamination check).
# Run from the repo root: Rscript tests/test_run_background.R
#
# Fixtures are synthetic cells shaped on published DRAG1 data (22 dried blood spots,
# ONT R10.4.1): clean clonal sites, the dhfr C59R reverse-strand context noise
# (~1% forward / ~14% reverse), a real polymorphism at mdr1 551 (clonal either way
# in most samples, mixed in about one in five), csp repeat noise, and a shared
# allele injected into every sample at a known fraction, as synthetic contamination.
source("bin/_controls.R")
NR_CONTROL_IDS <- nr_read_control_ids("assets/resources/control_ids.txt")
source("bin/_run_background.R")

fails <- 0
check <- function(what, got, want) {
  ok <- identical(got, want)
  if (!ok) { fails <<- fails + 1; cat("FAIL:", what, "got", deparse(got), "want", deparse(want), "\n") }
  else cat("ok:  ", what, "\n")
}

win <- nr_amplicon_windows("assets/resources/amplicon_gene_positions.csv")
check("windows: kelch13 is read as k13", "k13" %in% win$gene && !"kelch13" %in% win$gene, TRUE)

# One cell: `major` holds the reads except `minor`'s fraction on each strand.
cell <- function(run, bc, gene, pos, major, minor = NA, depth_f = 500, depth_r = 500,
                 f_fwd = 0, f_rev = f_fwd) {
  v <- function(n, f) {
    z <- c(A = 0, C = 0, G = 0, T = 0); m <- round(n * f)
    z[major] <- n - m; if (!is.na(minor)) z[minor] <- z[minor] + m; z
  }
  a <- v(depth_f, f_fwd); b <- v(depth_r, f_rev)
  data.frame(run = run, ont_barcode = bc, gene = gene, pos = pos,
             A = a[["A"]], C = a[["C"]], G = a[["G"]], T = a[["T"]],
             a = b[["A"]], c = b[["C"]], g = b[["G"]], t = b[["T"]])
}
bcs <- sprintf("barcode%02d", 1:22)
clean_run <- function(run, n = 22) {
  out <- list()
  for (i in seq_len(n)) {
    b <- bcs[i]
    out[[length(out) + 1]] <- cell(run, b, "crt", 227, "A", "C", f_fwd = 0.002)            # clean, clonal
    out[[length(out) + 1]] <- cell(run, b, "mdr1", 256, "A", "T", f_fwd = 0.001)           # clean, clonal
    out[[length(out) + 1]] <- cell(run, b, "dhfr", 175, "C", "T", f_fwd = 0.013, f_rev = 0.136)  # reverse-strand noise
    out[[length(out) + 1]] <- cell(run, b, "csp", 573, "A", "T", f_fwd = 0.18)             # repeat noise, not scanned
    # mdr1 551: 13 clonal T, 5 clonal A, 4 mixed (published: Y184F varies like a polymorphism)
    out[[length(out) + 1]] <- if (i <= 13) cell(run, b, "mdr1", 551, "T", "A", f_fwd = 0.003)
                              else if (i <= 18) cell(run, b, "mdr1", 551, "A", "T", f_fwd = 0.003)
                              else cell(run, b, "mdr1", 551, "T", "A", f_fwd = c(0.2, 0.35, 0.5, 0.06)[i - 18])
    out[[length(out) + 1]] <- cell(run, b, "mdr1", 225, "A", "G", f_fwd = 0.4)             # primer edge, outside window
  }
  do.call(rbind, out)
}
field <- function(run, n = 22) data.frame(run = run, ont_barcode = bcs[seq_len(n)],
                                          sample_id = paste0(run, "_S", seq_len(n)), role = "field")
# Replace the mdr1 256 cells of the first `n_carry` barcodes with a shared T at fraction f.
contaminate <- function(cnt, run, f, n_carry = 22, gene = "mdr1", pos = 256, major = "A", minor = "T") {
  for (i in seq_len(n_carry)) {
    k <- cnt$run == run & cnt$ont_barcode == bcs[i] & cnt$gene == gene & cnt$pos == pos
    cnt[k, ] <- cell(run, bcs[i], gene, pos, major, minor, f_fwd = f)
  }
  cnt
}
status <- function(cnt, s) nr_run_background(cnt, s, win)$runs$status

# --- the clean published-like run passes ---------------------------------------
cl <- clean_run("R1"); s1 <- field("R1")
r <- nr_run_background(cl, s1, win)
check("clean run: PASS",                         r$runs$status, "PASS")
check("clean run: real mdr1 551 mixtures stay below the share", r$runs$max_share < 0.8, TRUE)
check("clean run: C59R reverse-strand noise is not shared on both strands",
      any(r$positions$gene == "dhfr" & r$positions$pos == 175), FALSE)
check("clean run: csp is not scanned",           any(r$positions$gene == "csp"), FALSE)
check("clean run: primer-edge position outside the window is not scanned",
      any(r$positions$gene == "mdr1" & r$positions$pos == 225), FALSE)
check("clean run: no NC is a reason, not a failure", grepl("no negative control", r$runs$reasons), TRUE)
check("clean run: nc columns NA without an NC",  list(r$runs$nc_over_cutoff, r$runs$nc_max_frac_of_field), list(NA, NA_real_))

# --- synthetic shared contamination --------------------------------------------
check("shared T at 8% in every sample: FAIL",   status(contaminate(cl, "R1", 0.08), s1), "FAIL")
check("shared T at 3%: below the 5% floor, PASS", status(contaminate(cl, "R1", 0.03), s1), "PASS")
check("shared T at 66% (now the majority): FAIL, both bases are evaluated",
      status(contaminate(cl, "R1", 0.66), s1), "FAIL")
rf <- nr_run_background(contaminate(cl, "R1", 0.15), s1, win)
fl <- rf$positions[rf$positions$flagged, ]
check("flagged position named",                  paste(fl$gene, fl$pos), "mdr1 256")
check("flagged bases",                           c(fl$base_1, fl$base_2), c("A", "T"))
check("flagged share",                           fl$share, 1)
check("median minor fraction",                   fl$median_minor_frac, 0.15)
check("run row names it",                        grepl("mdr1:256 A/T share 1", rf$runs$flagged_positions), TRUE)
check("share 18/22 (82%) carries: FAIL",         status(contaminate(cl, "R1", 0.15, n_carry = 18), s1), "FAIL")
check("share 17/22 (77%) carries: PASS",         status(contaminate(cl, "R1", 0.15, n_carry = 17), s1), "PASS")
# reverse-strand-only shared signal in every sample is sequencing noise, not shared DNA
rev_only <- cl
for (i in 1:22) rev_only[rev_only$ont_barcode == bcs[i] & rev_only$gene == "mdr1" & rev_only$pos == 256, ] <-
  cell("R1", bcs[i], "mdr1", 256, "A", "T", f_fwd = 0.004, f_rev = 0.14)
check("reverse-strand-only shared signal: PASS", status(rev_only, s1), "PASS")
# depth: barcodes below min_depth or with < 20 reads on a strand are not eligible
thin <- contaminate(cl, "R1", 0.15)
for (i in 1:5) thin[thin$ont_barcode == bcs[i] & thin$gene == "mdr1" & thin$pos == 256, ] <-
  cell("R1", bcs[i], "mdr1", 256, "A", "T", depth_f = 15, depth_r = 400, f_fwd = 0)
rt <- nr_run_background(thin, s1, win)
check("one-strand-thin barcodes are not eligible", rt$positions$n_eligible[rt$positions$gene == "mdr1" & rt$positions$pos == 256], 17L)
check("... and the run still fails on the eligible ones", rt$runs$status, "FAIL")

# --- assessability ----------------------------------------------------------------
small <- clean_run("R2", n = 4)
rs <- nr_run_background(contaminate(small, "R2", 0.3, n_carry = 4), field("R2", 4), win)
check("4 field barcodes: NOT_ASSESSABLE, never a silent pass", rs$runs$status, "NOT_ASSESSABLE")
check("... with the reason",                     grepl("eligible field barcodes", rs$runs$reasons), TRUE)
check("no counts at all: NOT_ASSESSABLE",        status(NULL, field("R3", 5)), "NOT_ASSESSABLE")

# --- controls -------------------------------------------------------------------------
check("roles", nr_control_role(c("NC", "NC__RUN2", "PC ", "KH2", "S1")),
      c("negative", "negative", "positive", "positive", "field"))
cc <- contaminate(cl, "R1", 0.15)
nc <- function(depth, f) cell("R1", "barcode23", "mdr1", 256, "A", "T", depth_f = depth %/% 2,
                              depth_r = depth - depth %/% 2, f_fwd = f)
pc <- cell("R1", "barcode24", "mdr1", 256, "A", "T", depth_f = 2500, depth_r = 2500, f_fwd = 0.001)
s_ctrl <- rbind(s1, data.frame(run = "R1", ont_barcode = c("barcode23", "barcode24"),
                               sample_id = c("NC", "PC"), role = c("negative", "positive")))
# Field depth is 1000 reads per cell, so the NC's fraction of the field median is depth / 1000.
rn <- nr_run_background(rbind(cc, nc(24, 0.7), pc), s_ctrl, win)
pn <- rn$positions[rn$positions$flagged, ]
check("NC at a flagged position: its reads of each base", c(pn$nc_reads_base_1, pn$nc_reads_base_2), c(8, 16))
check("... 2.4% of the field median is background, not named", grepl("negative control", rn$runs$reasons), FALSE)
check("NC does not count as a field barcode",    pn$n_eligible, 22L)
check("NC fraction of field",                    pn$nc_frac_of_field, 0.024)
check("PC evidence: its fraction of base 1",     pn$pc_frac_base_1, 0.9992)
check("a clean PC does not clear the run",       rn$runs$status, "FAIL")
check("NC max depth is kept",                    rn$runs$nc_max_depth, 24)

# NC at 1% of the field median: background
r1 <- nr_run_background(rbind(cl, nc(10, 0.7)), s_ctrl, win)
check("NC at 1% (10 reads): not over the cutoff", r1$runs$nc_over_cutoff, FALSE)
check("... run passes",                          r1$runs$status, "PASS")
check("... max fraction reported",               r1$runs$nc_max_frac_of_field, 0.01)
# NC at 10%: over the cutoff, fails a run with no flagged position
r10 <- nr_run_background(rbind(cl, nc(100, 0.7)), s_ctrl, win)
check("NC at 10%: over the cutoff",              r10$runs$nc_over_cutoff, TRUE)
check("... fails a run with no flagged position", r10$runs$status, "FAIL")
check("... reason names gene:pos and the percentage",
      grepl("negative control over the cutoff.*mdr1:256 \\(10\\.0%, 100 reads\\)", r10$runs$reasons), TRUE)
check("... the position is a row of the check table even with no field barcode carrying it",
      any(r10$positions$gene == "mdr1" & r10$positions$pos == 256 & r10$positions$nc_over), TRUE)
check("... the reason gives the count and the highest position",
      grepl("at 1 position, highest mdr1:256 \\(10\\.0%, 100 reads\\)", r10$runs$reasons), TRUE)
# NC over at several positions: one short reason, every position in the table
rm <- nr_run_background(rbind(cl, nc(100, 0.7), cell("R1", "barcode23", "mdr1", 551, "T", "A", depth_f = 120, depth_r = 120)), s_ctrl, win)
check("NC over at two positions: reason counts them and names the highest",
      grepl("at 2 positions, highest mdr1:551 \\(24\\.0%, 240 reads\\)", rm$runs$reasons), TRUE)
check("... and only the highest position is named in the reason", grepl("mdr1:256", rm$runs$reasons, fixed = TRUE), FALSE)
check("... both positions are rows", sum(rm$positions$nc_over %in% TRUE), 2L)
# 9 reads of a run whose depth is so low that they are 18%: under the 10-read floor
thin_run <- do.call(rbind, lapply(bcs[1:22], function(b) cell("R1", b, "mdr1", 256, "A", "T",
                                                               depth_f = 25, depth_r = 25, f_fwd = 0)))
r9 <- nr_run_background(rbind(thin_run, cell("R1", "barcode23", "mdr1", 256, "A", "T", depth_f = 5, depth_r = 4)),
                        s_ctrl[s_ctrl$sample_id != "PC", ], win)
check("NC with 9 reads at 18% of the field median: under the floor", r9$runs$nc_over_cutoff, FALSE)
check("... fraction is 18%",                     r9$runs$nc_max_frac_of_field, 0.18)
check("... run passes",                          r9$runs$status, "PASS")
# no assessed position: nc_over_cutoff is NA
rna <- nr_run_background(rbind(clean_run("R1", n = 4), nc(100, 0.7)), rbind(field("R1", 4), s_ctrl[23, ]), win)
check("no assessed position: nc_over_cutoff NA", rna$runs$nc_over_cutoff, NA)
check("... NOT_ASSESSABLE",                      rna$runs$status, "NOT_ASSESSABLE")

# --- runs are judged separately in a pooled cohort --------------------------------------
pooled <- rbind(contaminate(cl, "R1", 0.15), clean_run("R4"))
rp <- nr_run_background(pooled, rbind(s1, field("R4")), win)
check("pooled cohort: one run fails, the other passes", setNames(rp$runs$status, rp$runs$run),
      c(R1 = "FAIL", R4 = "PASS"))

# --- applying the verdict to panel calls ----------------------------------------------------
calls <- data.frame(run = c("R1", "R1", "R4"), genotype = c(1L, 0L, 1L), resistant = c(1L, 0L, 1L),
                    mixed = c(TRUE, FALSE, FALSE), call = c("mixed, resistant majority", "sensitive", "resistant"))
m <- nr_apply_run_background(calls, rp$runs, "mask")
check("mask: FAIL run genotypes NA",             m$genotype, c(NA, NA, 1L))
check("mask: FAIL run resistant NA",             m$resistant, c(NA, NA, 1L))
check("mask: FAIL run mixed NA",                 m$mixed, c(NA, NA, FALSE))
check("mask: call label",                        m$call[1:2], rep("run failed background check", 2))
check("mask: PASS run untouched",                m$call[3], "resistant")
check("run_background column",                   m$run_background, c("FAIL", "FAIL", "PASS"))
rp2 <- nr_apply_run_background(calls, rp$runs, "report")
check("report: calls kept, labelled",            c(rp2$genotype, rp2$run_background), c("1", "0", "1", "FAIL", "FAIL", "PASS"))
err <- tryCatch(nr_apply_run_background(calls, rp$runs, "ignore"), error = function(e) conditionMessage(e))
check("unknown action stops",                    is.character(err) && grepl("run_background_action", err), TRUE)

# --- stage 14: failed runs that were not masked ----------------------------------------
qc <- data.frame(run = c("R1", "R2", "R3", "R4"),
                 status = c("FAIL", "FAIL", "PASS", "NOT_ASSESSABLE"),
                 action = c("report", "mask", "", ""), stringsAsFactors = FALSE)
check("unmasked failed runs: FAIL under report only", nr_unmasked_failed_runs(qc), "R1")
check("all FAIL runs masked: none",                   nr_unmasked_failed_runs(qc[2:4, ]), character())
check("run_qc.csv round trip (empty actions read as NA)",
      nr_unmasked_failed_runs(data.frame(run = c("R1", "R3"), status = c("FAIL", "PASS"),
                                         action = c("report", NA))), "R1")
check("no run_qc: none",                              nr_unmasked_failed_runs(NULL), character())
check("empty run_qc: none",                           nr_unmasked_failed_runs(qc[0, ]), character())

if (fails > 0) { cat(fails, "check(s) failed\n"); quit(status = 1) }
cat("all checks passed\n")
