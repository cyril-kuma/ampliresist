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

# --- default rule: unchanged output, no strand columns -----------------------------
check("default rule is the pooled rule",
      identical(nr_panel_calls(counts, markers, samples, min_depth = 10, mixed_min_frac = 0.10), x), TRUE)
check("default output has no strand columns",
      names(x), c("run", "ont_barcode", "snp_id", "aa_mut_name", "gene", "pos", "ref", "alt",
                  "ref_is_mutant", "depth", "ref_count", "alt_count", "alt_frac", "minor_frac",
                  "genotype", "mixed", "resistant", "call"))
err <- tryCatch(nr_panel_calls(counts, markers, samples, min_depth = 10, mixed_min_frac = 0.10,
                               mixed_rule = "strands"), error = function(e) conditionMessage(e))
check("unknown mixed_rule stops", is.character(err) && grepl("mixed_rule", err, fixed = TRUE), TRUE)

# --- pooled vs strand-resolved rule on strand-resolved fixtures ---------------------
# Cells named after the mixed-call research (22 published DBS, ONT R10.4.1). Forward
# reads are upper-case A/C/G/T, reverse reads lower-case.
mk2 <- data.frame(
  snp_id = c("dhfr_175_TC", "dhps_1306_TG", "dhps_1310_GC", "dhfr_323_GA", "mdr1_551_AT",
             "crt_227_AC", "mdr1_256_AT", "dhps_1620_AG",
             "dhps_1306_TG", "dhps_1307_CA", "dhps_1307_CT", "dhps_1307_CG"),
  aa_mut_name = c("DHFR_C59R", "DHPS_S436A", "DHPS_A437G", "DHFR_S108N", "MDR1_Y184F",
                  "CRT_K76T", "MDR1_N86Y", "DHPS_A581G",
                  "DHPS_S436A", "DHPS_S436Y", "DHPS_S436F", "DHPS_S436C"),
  ref_is_mutant = c(FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE),
  stringsAsFactors = FALSE)
mk2 <- mk2[!duplicated(mk2$snp_id), ]
# one cell: `major` base with `minor` base on the given number of reads per strand
sc <- function(run, bc, gene, pos, major, minor, depth_f, depth_r, mf, mr) {
  v <- function(n_major, n_minor) { z <- c(A = 0, C = 0, G = 0, T = 0); z[major] <- n_major; z[minor] <- n_minor; z }
  f <- v(depth_f - mf, mf); r <- v(depth_r - mr, mr)
  data.frame(run = run, ont_barcode = bc, gene = gene, pos = pos,
             A = f[["A"]], C = f[["C"]], G = f[["G"]], T = f[["T"]],
             a = r[["A"]], c = r[["C"]], g = r[["G"]], t = r[["T"]])
}
bcs <- sprintf("barcode%02d", 1:12)
cells <- list()
add <- function(...) cells[[length(cells) + 1]] <<- sc(...)
# dhfr C59R (175 T>C): the whole run carries reverse-strand context noise, 1.4% fwd / 13.6% rev.
# barcode12 is a little noisier: pooled 10.7%, which the 10% pooled rule flags.
for (b in bcs[1:11]) add("R2", b, "dhfr", 175, "T", "C", 500, 500, 7, 68)
add("R2", "barcode12", "dhfr", 175, "T", "C", 500, 500, 7, 100)
# dhps S436A (1306 T>G): clean run background (0.2%), but barcode11 has 0.6% fwd / 20% rev, pooled 10.3%
for (b in bcs[c(1:10, 12)]) add("R2", b, "dhps", 1306, "T", "G", 500, 500, 1, 1)
add("R2", "barcode11", "dhps", 1306, "T", "G", 500, 500, 3, 100)
# dhps S436F (1307 C>T): reverse-strand noise again, 0.2% fwd / 13.6% rev in the run. barcode12 is
# pooled 10.1% (pooled rule flags it); barcode11 models the 5.1% S436F cell with 1 forward vs ~20
# reverse minor reads, at a depth where it is assessable.
for (b in bcs[1:10]) add("R2", b, "dhps", 1307, "C", "T", 500, 500, 1, 68)
add("R2", "barcode11", "dhps", 1307, "C", "T", 225, 225, 1, 22)
add("R2", "barcode12", "dhps", 1307, "C", "T", 500, 500, 1, 100)
# dhps A437G (1310 G>C, 3D7 carries the mutant G): barcode12 has a strand-balanced 5.2% sensitive minor
for (b in bcs[1:11]) add("R2", b, "dhps", 1310, "G", "C", 500, 500, 1, 1)
add("R2", "barcode12", "dhps", 1310, "G", "C", 500, 500, 26, 26)
# dhfr S108N (323 G>A): 93.5% mutant majority with a strand-balanced 5.8% minor (reference G)
for (b in bcs[1:11]) add("R2", b, "dhfr", 323, "A", "G", 500, 500, 1, 1)
add("R2", "barcode12", "dhfr", 323, "A", "G", 500, 500, 29, 29)
# mdr1 Y184F (551 A>T): 4.8% fwd / 5.0% rev -> f_min 4.8% stays below the 5% line
for (b in bcs[1:11]) add("R2", b, "mdr1", 551, "A", "T", 500, 500, 1, 1)
add("R2", "barcode12", "mdr1", 551, "A", "T", 500, 500, 24, 25)
# background guard, 3% floor: barcodes 01-08 sit at 3%; a 5.6% minor does not clear bg + 3 pp
for (b in bcs[1:8]) add("R2", b, "crt", 227, "A", "T", 500, 500, 15, 15)
add("R2", "barcode09", "crt", 227, "A", "T", 500, 500, 28, 28)   # 5.6%: 2.6 pp above bg -> not mixed
add("R2", "barcode10", "crt", 227, "A", "T", 500, 500, 33, 33)   # 6.6%: 3.6 pp above bg -> mixed
# background guard, 8% floor: the margin is 1x the background, so 12% fails and 17% passes
for (b in bcs[1:8]) add("R2", b, "mdr1", 256, "A", "T", 500, 500, 40, 40)
add("R2", "barcode09", "mdr1", 256, "A", "T", 500, 500, 60, 60)  # 12%: 4 pp above bg 8% -> not mixed
add("R2", "barcode10", "mdr1", 256, "A", "T", 500, 500, 85, 85)  # 17%: 9 pp above bg 8% -> mixed
# assessability and the no-background case: only three samples at this site
add("R2", "barcode01", "dhps", 1620, "A", "G", 150, 150, 9, 9)   # depth 300: not assessable at 5%
add("R2", "barcode02", "dhps", 1620, "A", "G", 30, 500, 2, 30)   # 30 forward reads: not assessable
add("R2", "barcode03", "dhps", 1620, "A", "G", 500, 500, 26, 26) # 5.2% balanced, < 8 peers
# sibling markers at one position (codon 436, position 1307): eight samples = seven peers per
# position, so there is no run background; double-counting the three markers would give it one
for (b in bcs[1:7]) add("R3", b, "dhps", 1307, "C", "A", 500, 500, 1, 1)
add("R3", "barcode08", "dhps", 1307, "C", "A", 500, 500, 26, 26)
counts2 <- do.call(rbind, cells)
samples2 <- rbind(data.frame(run = "R2", ont_barcode = bcs),
                  data.frame(run = "R3", ont_barcode = bcs[1:8]))
pooled <- nr_panel_calls(counts2, mk2, samples2, min_depth = 10, mixed_min_frac = 0.10)
strand <- nr_panel_calls(counts2, mk2, samples2, min_depth = 10, mixed_min_frac = 0.10,
                         mixed_rule = "strand")
g2 <- function(tab, run, bc, id) tab[tab$run == run & tab$ont_barcode == bc & tab$snp_id == id, ]

check("strand rule: one row per sample x marker", nrow(strand), nrow(pooled))
check("both rules: same majority calls",
      identical(strand[, c("run", "ont_barcode", "snp_id", "genotype", "resistant")],
                pooled[, c("run", "ont_barcode", "snp_id", "genotype", "resistant")]), TRUE)
check("pooled columns are a prefix of the strand columns",
      identical(names(strand)[seq_along(names(pooled))], names(pooled)), TRUE)

# named false flags: reverse-strand noise
check("C59R noise: pooled rule flags 10.7%",  g2(pooled, "R2", "barcode12", "dhfr_175_TC")$mixed, TRUE)
check("C59R noise: strand rule does not",     g2(strand, "R2", "barcode12", "dhfr_175_TC")$mixed, FALSE)
check("C59R noise: f_fwd",                    g2(strand, "R2", "barcode12", "dhfr_175_TC")$f_fwd, 0.014)
check("C59R noise: f_rev",                    g2(strand, "R2", "barcode12", "dhfr_175_TC")$f_rev, 0.2)
check("C59R noise: f_min",                    g2(strand, "R2", "barcode12", "dhfr_175_TC")$f_min, 0.014)
check("C59R typical cell not flagged (pooled 7.5%)", g2(pooled, "R2", "barcode01", "dhfr_175_TC")$mixed, FALSE)
check("S436A noise: pooled rule flags 10.3%", g2(pooled, "R2", "barcode11", "dhps_1306_TG")$mixed, TRUE)
check("S436A noise: strand rule does not",    g2(strand, "R2", "barcode11", "dhps_1306_TG")$mixed, FALSE)
check("S436A noise: call stays sensitive",    g2(strand, "R2", "barcode11", "dhps_1306_TG")$call, "sensitive")
check("S436A noise: strand-resolved reads",
      unlist(g2(strand, "R2", "barcode11", "dhps_1306_TG")[c("minor_fwd", "minor_rev", "minor_reads")]),
      c(minor_fwd = 3, minor_rev = 100, minor_reads = 103))

check("S436F noise: pooled rule flags 10.1%", g2(pooled, "R2", "barcode12", "dhps_1307_CT")$mixed, TRUE)
check("S436F noise: strand rule does not",    g2(strand, "R2", "barcode12", "dhps_1307_CT")$mixed, FALSE)
check("S436F noise: minor label",             g2(strand, "R2", "barcode12", "dhps_1307_CT")$minor_label, "resistant allele")
check("S436F noise: f_min",                   g2(strand, "R2", "barcode12", "dhps_1307_CT")$f_min, 0.002)
check("S436F 5.1% (1 fwd / 22 rev): assessable, not mixed",
      c(g2(strand, "R2", "barcode11", "dhps_1307_CT")$assessable, g2(strand, "R2", "barcode11", "dhps_1307_CT")$mixed),
      c(TRUE, FALSE))
check("S436F typical cell not flagged (pooled 6.9%)", g2(pooled, "R2", "barcode01", "dhps_1307_CT")$mixed, FALSE)

# named missed minors: real, strand-balanced ~5%
a437 <- g2(strand, "R2", "barcode12", "dhps_1310_GC")
check("A437G 5.2%: pooled rule misses it",    g2(pooled, "R2", "barcode12", "dhps_1310_GC")$mixed, FALSE)
check("A437G 5.2%: strand rule flags it",     a437$mixed, TRUE)
check("A437G 5.2%: label (3D7 G is resistant)", a437$call, "mixed, resistant majority")
check("A437G 5.2%: minor base and label",     c(a437$minor_base, a437$minor_label), c("C", "sensitive allele"))
check("A437G 5.2%: run background",           a437$bg_f_min, 0.002)
check("A437G 5.2%: assessable",               a437$assessable, TRUE)
s108 <- g2(strand, "R2", "barcode12", "dhfr_323_GA")
check("S108N 5.8%: pooled rule misses it",    g2(pooled, "R2", "barcode12", "dhfr_323_GA")$mixed, FALSE)
check("S108N 5.8%: strand rule flags it",     s108$mixed, TRUE)
check("S108N 5.8%: label",                    s108$call, "mixed, resistant majority")
check("Y184F 4.8%: below the 5% line",        g2(strand, "R2", "barcode12", "mdr1_551_AT")$mixed, FALSE)
check("Y184F 4.8%: f_min",                    g2(strand, "R2", "barcode12", "mdr1_551_AT")$f_min, 0.048)

# background guard
check("bg 3%: 5.6% does not clear bg + 3 pp", g2(strand, "R2", "barcode09", "crt_227_AC")$mixed, FALSE)
check("bg 3%: 6.6% does", g2(strand, "R2", "barcode10", "crt_227_AC")$mixed, TRUE)
check("bg 3%: leave-one-out background",      g2(strand, "R2", "barcode10", "crt_227_AC")$bg_f_min, 0.03)
check("bg 3%: non-panel minor base label",    g2(strand, "R2", "barcode10", "crt_227_AC")$minor_label, "non-panel base")
check("bg 3%: pooled rule does not flag the 5.6% either", g2(pooled, "R2", "barcode09", "crt_227_AC")$mixed, FALSE)
check("bg 8%: 12% does not clear bg + 1x",    g2(strand, "R2", "barcode09", "mdr1_256_AT")$mixed, FALSE)
check("bg 8%: 17% does",                      g2(strand, "R2", "barcode10", "mdr1_256_AT")$mixed, TRUE)
check("bg 8%: the 8% cells themselves are not mixed", g2(strand, "R2", "barcode01", "mdr1_256_AT")$mixed, FALSE)

# three states
na1 <- g2(strand, "R2", "barcode01", "dhps_1620_AG")
check("depth 300: not assessable",            na1$assessable, FALSE)
check("depth 300: mixed is NA",               na1$mixed, NA)
check("depth 300: majority call still made",  na1$genotype, 0L)
check("depth 300: call says not assessable",  na1$call, "sensitive, mixed not assessable")
check("depth 300: detection limit 20/300",    na1$mixed_detect_limit, round(20 / 300, 4))
check("30 forward reads: not assessable",     g2(strand, "R2", "barcode02", "dhps_1620_AG")$mixed, NA)
nb <- g2(strand, "R2", "barcode03", "dhps_1620_AG")
check("< 8 peers: flagged on the 0.3% default background", nb$mixed, TRUE)
check("< 8 peers: annotated",                 nb$bg_note, "no run background")
check("< 8 peers: background is NA",          nb$bg_f_min, NA_real_)
check("with a run background there is no annotation", a437$bg_note, NA_character_)
check("no counts: not assessable, not callable",
      c(g2(strand, "R2", "barcode05", "dhps_1620_AG")$mixed, g2(strand, "R2", "barcode05", "dhps_1620_AG")$call),
      c(NA, "not callable"))
check("not callable cell keeps mixed NA under the pooled rule too",
      g2(pooled, "R2", "barcode05", "dhps_1620_AG")$mixed, NA)

# sibling markers share the position's statistics and are not double-counted in the background
sib <- lapply(c("dhps_1307_CA", "dhps_1307_CT", "dhps_1307_CG"),
              function(id) g2(strand, "R3", "barcode08", id))
check("siblings: same f_min",         unique(vapply(sib, function(r) r$f_min, 0)), 0.052)
check("siblings: same flag",          unique(vapply(sib, function(r) r$mixed, TRUE)), TRUE)
check("siblings: seven peers per position is not enough for a background",
      unique(vapply(sib, function(r) r$bg_note, "")), "no run background")
check("siblings: minor base A labelled per marker",
      vapply(sib, function(r) r$minor_label, ""), c("resistant allele", "non-panel base", "non-panel base"))

# ambiguous majority band
amb <- nr_panel_calls(rbind(row("barcode01", "mdr1", 551, A = 500, T = 500), row("barcode02", "mdr1", 551, A = 540, T = 460),
                            row("barcode03", "mdr1", 551, A = 700, T = 300)),
                      markers[1, ], data.frame(run = "R1", ont_barcode = sprintf("barcode%02d", 1:3)),
                      min_depth = 10, mixed_min_frac = 0.10, mixed_rule = "strand")
check("ambiguous majority flagged at 50% and 46%, not at 30%", amb$ambiguous_majority, c(TRUE, TRUE, FALSE))
check("ambiguous majority leaves the genotype alone", amb$genotype, c(1L, 0L, 0L))

if (fails > 0) { cat(fails, "check(s) failed\n"); quit(status = 1) }
cat("all checks passed\n")
