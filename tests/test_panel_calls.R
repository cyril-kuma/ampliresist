#!/usr/bin/env Rscript
# Unit test for bin/_panel_calls.R (read-count genotyping of panel markers).
# Run from the repo root: Rscript tests/test_panel_calls.R
# In the pipeline image:
#   docker run --rm -v "$PWD":/w -w /w ghcr.io/cyril-kuma/ampliresist-r-analysis:4.5.3 Rscript tests/test_panel_calls.R
source("bin/_panel_calls.R")

markers <- data.frame(
  snp_id        = c("mdr1_551_AT", "dhps_1310_GC", "crt_227_AC"),
  aa_mut_name   = c("MDR1_Y184F", "DHPS_A437G", "CRT_K76T"),
  ref_is_mutant = c(FALSE, TRUE, FALSE)
)
row <- function(bc, gene, pos, A = 0, C = 0, G = 0, T = 0) {
  # split each base evenly-ish across strands to check strand summing
  data.frame(run = "R1", ont_barcode = bc, gene = gene, pos = pos,
             A = A %/% 2, C = C %/% 2, G = G %/% 2, T = T %/% 2,
             a = A - A %/% 2, c = C - C %/% 2, g = G - G %/% 2, t = T - T %/% 2)
}
counts <- rbind(
  row("barcode01", "mdr1", 551, A = 1000),            # pure ref
  row("barcode02", "mdr1", 551, T = 1000),            # pure alt
  row("barcode03", "mdr1", 551, A = 350, T = 650),    # 65% alt: mixed, alt majority
  row("barcode04", "mdr1", 551, A = 510, T = 490),    # 49% alt: mixed, ref majority
  row("barcode05", "mdr1", 551, A = 4, T = 4),        # below depth threshold
  row("barcode01", "dhps", 1310, G = 1000),           # ref = resistant 437G
  row("barcode02", "dhps", 1310, C = 1000),           # alt = sensitive 437A
  row("barcode03", "dhps", 1310, G = 950, C = 50),    # 5% minor: not mixed at 0.10
  row("barcode01", "crt", 227, A = 960, T = 40),      # third base only, 4%
  row("barcode04", "dhps", 1310, G = 200, A = 400, T = 400),  # ref 20%, two other bases 40% each
  row("barcode02", "crt", 227, A = 200, G = 400, T = 400),    # same on a normal marker
  row("barcode03", "crt", 227, A = 480, C = 480, G = 40)      # ref 48%, alt 48%: neither majority
)
samples <- data.frame(run = "R1", ont_barcode = sprintf("barcode%02d", 1:6))  # 06 has no counts

x <- nr_panel_calls(counts, markers, samples, min_depth = 10, mixed_min_frac = 0.10)
get <- function(bc, id) x[x$ont_barcode == bc & x$snp_id == id, ]

fails <- 0
check <- function(what, got, want) {
  ok <- identical(got, want)
  if (!ok) { fails <<- fails + 1; cat("FAIL:", what, "got", deparse(got), "want", deparse(want), "\n") }
  else cat("ok:  ", what, "\n")
}

check("one row per sample x marker", nrow(x), 18L)
check("pure ref -> 0",            get("barcode01", "mdr1_551_AT")$genotype, 0L)
check("pure ref not mixed",       get("barcode01", "mdr1_551_AT")$mixed, FALSE)
check("pure alt -> 1",            get("barcode02", "mdr1_551_AT")$genotype, 1L)
check("strands summed",           get("barcode03", "mdr1_551_AT")$alt_count, 650)
check("65% alt -> 1",             get("barcode03", "mdr1_551_AT")$genotype, 1L)
check("65% alt mixed",            get("barcode03", "mdr1_551_AT")$mixed, TRUE)
check("65% alt label",            get("barcode03", "mdr1_551_AT")$call, "mixed, resistant majority")
check("49% alt -> 0",             get("barcode04", "mdr1_551_AT")$genotype, 0L)
check("49% alt mixed",            get("barcode04", "mdr1_551_AT")$call, "mixed, sensitive majority")
check("low depth -> NA",          get("barcode05", "mdr1_551_AT")$genotype, NA_integer_)
check("low depth label",          get("barcode05", "mdr1_551_AT")$call, "not callable")
check("no counts -> NA",          get("barcode06", "mdr1_551_AT")$genotype, NA_integer_)
check("no counts depth 0",        get("barcode06", "mdr1_551_AT")$depth, 0)
check("437: ref call is resistant", get("barcode01", "dhps_1310_GC")$resistant, 1L)
check("437: ref call label",      get("barcode01", "dhps_1310_GC")$call, "resistant")
check("437: alt call sensitive",  get("barcode02", "dhps_1310_GC")$call, "sensitive")
check("5% minor not mixed",       get("barcode03", "dhps_1310_GC")$mixed, FALSE)
check("other base is not alt",    get("barcode01", "crt_227_AC")$alt_count, 0)
check("other base not mixed at 4%", get("barcode01", "crt_227_AC")$mixed, FALSE)
check("third-base majority -> NA (ref_is_mutant)", get("barcode04", "dhps_1310_GC")$genotype, NA_integer_)
check("third-base majority is not resistant",      get("barcode04", "dhps_1310_GC")$resistant, NA_integer_)
check("third-base majority label (ref_is_mutant)", get("barcode04", "dhps_1310_GC")$call, "no majority allele")
check("third-base majority mixed is NA",           get("barcode04", "dhps_1310_GC")$mixed, NA)
check("third-base majority -> NA (normal)",        get("barcode02", "crt_227_AC")$genotype, NA_integer_)
check("third-base majority label (normal)",        get("barcode02", "crt_227_AC")$call, "no majority allele")
check("48/48 split with neither majority -> NA",   get("barcode03", "crt_227_AC")$genotype, NA_integer_)

# --- sample sheet matching: an unmatched barcode stops the run and is named --------
bams <- data.frame(run = c("R1", "R1", "R2"), ont_barcode = c("barcode01", "barcode02", "barcode01"))
meta <- data.frame(ont_multiplex_group = c("R1", "R1", "R2"),
                   ont_barcode = c("barcode01", "barcode02", "barcode01"),
                   sample_id = c("S1", "S2", "S3"))
ps <- nr_match_panel_samples(bams, meta)
check("match: all barcodes paired", nrow(ps), 3L)
check("match: sample ids",          ps$sample_id, c("S1", "S2", "S3"))
err <- tryCatch(nr_match_panel_samples(rbind(bams, data.frame(run = "R1", ont_barcode = "barcode07")), meta),
                error = function(e) conditionMessage(e))
check("unmatched barcode stops",    is.character(err) && grepl("R1/barcode07", err, fixed = TRUE), TRUE)
meta_dup <- meta; meta_dup$sample_id[2] <- "S1"
err <- tryCatch(nr_match_panel_samples(bams, meta_dup), error = function(e) conditionMessage(e))
check("duplicate sample_id stops",  is.character(err) && grepl("S1", err, fixed = TRUE), TRUE)

if (fails > 0) { cat(fails, "check(s) failed\n"); quit(status = 1) }
cat("all checks passed\n")
