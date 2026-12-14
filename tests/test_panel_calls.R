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
  row("barcode01", "crt", 227, A = 960, T = 40)       # third base only, 4%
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

if (fails > 0) { cat(fails, "check(s) failed\n"); quit(status = 1) }
cat("all checks passed\n")
