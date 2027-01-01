# bin/_k13_phasing.R: which kelch13 markers may be reported, and the haplotypes.
#   Rscript tests/test_k13_phasing.R
args <- commandArgs(FALSE)
here <- dirname(gsub("~+~", " ", sub("^--file=", "", args[grepl("^--file=", args)][1]), fixed = TRUE))
source(file.path(here, "..", "bin", "_k13_phasing.R"))

fails <- 0
check <- function(name, ok, detail = "") {
  cat(if (isTRUE(ok)) "PASS  " else "FAIL  ", name, if (!isTRUE(ok)) paste0("  ", detail), "\n", sep = "")
  if (!isTRUE(ok)) fails <<- fails + 1
}

MARK <- c("P553L", "C580Y", "R539T", "C469Y", "C469F")
cod <- c(P553L = 553, C580Y = 580, R539T = 539, C469Y = 469, C469F = 469)
ref <- c(P553L = "P", C580Y = "C", R539T = "R", C469Y = "C", C469F = "C")
mut <- c(P553L = "L", C580Y = "Y", R539T = "T", C469Y = "Y", C469F = "F")

# counts for one barcode: named list marker -> number of mutant reads (of `n` callable)
sup_rows <- function(run, bc, n, muts) {
  do.call(rbind, lapply(MARK, function(m) {
    k <- if (m %in% names(muts)) muts[[m]] else 0
    data.frame(run = run, ont_barcode = bc, aa_change = m, classification = "validated",
               callable_reads = n, ref_reads = n - k, mut_reads = k, stringsAsFactors = FALSE)
  }))
}
# read codon table: reads = list of named character vectors c(c469=, c539=, c553=, c580=)
codon_tab <- function(reads) do.call(rbind, lapply(reads, function(r)
  data.frame(c469 = r[["c469"]], c539 = r[["c539"]], c553 = r[["c553"]], c580 = r[["c580"]],
             stringsAsFactors = FALSE)))
rd <- function(c469 = "C", c539 = "R", c553 = "P", c580 = "C") c(c469 = c469, c539 = c539, c553 = c553, c580 = c580)
rep_reads <- function(r, n) replicate(n, r, simplify = FALSE)

# A run of 6 field barcodes + NC. P553L sits at 12% of every field barcode (a systematic
# background); barcode01 also carries C580Y at 50%, with R539T in cis on half of those.
bcs <- sprintf("barcode%02d", 1:7)
samples <- data.frame(run = "R1", ont_barcode = bcs, sample_id = c(paste0("S", 1:6), "NC"),
                      role = c(rep("field", 6), "negative"), stringsAsFactors = FALSE)
support <- do.call(rbind, c(
  list(sup_rows("R1", "barcode01", 200, list(P553L = 24, C580Y = 100, R539T = 50))),
  lapply(bcs[2:6], function(b) sup_rows("R1", b, 200, list(P553L = 24))),
  list(sup_rows("R1", "barcode07", 5, list()))))
codons <- list()
codons[["R1|barcode01"]] <- codon_tab(c(rep_reads(rd(), 40), rep_reads(rd(c580 = "Y"), 50),
                                        rep_reads(rd(c580 = "Y", c539 = "T"), 50),
                                        rep_reads(rd(c553 = "L"), 24), rep_reads(rd(c580 = "-"), 10)))
for (b in bcs[-1]) codons[[paste0("R1|", b)]] <- codon_tab(rep_reads(rd(), 20))
out <- nr_k13_phasing(support, codons, samples)
s <- out$support; h <- out$haplotypes

check("P553L held at 12% in every field barcode is run background",
      all(s$run_background_marker[s$aa_change == "P553L"]))
check("P553L is not a phased marker anywhere", !any(s$phased_marker[s$aa_change == "P553L"]))
check("a marker in one barcode is not run background", !any(s$run_background_marker[s$aa_change == "C580Y"]))
b1 <- h[h$ont_barcode == "barcode01", ]
check("phased markers of barcode01 are C580Y and R539T, not P553L",
      identical(b1$phased_markers[1], "R539T+C580Y"), b1$phased_markers[1])
hv <- setNames(b1$reads, b1$haplotype)
check("cis double is its own haplotype; WT and single mutant counted",
      hv[["WT"]] == 40 + 24 && hv[["C580Y"]] == 50 && hv[["R539T+C580Y"]] == 50, paste(names(hv), hv))
check("the P553L reads are WT, not a haplotype (P553L masked as background)", !any(grepl("P553L", b1$haplotype)))
check("reads uncallable at a phased codon are unphased, not WT", b1$unphased_reads[1] == 10 && b1$phased_reads[1] == 164, b1[1, ])
check("clean barcodes: none_detected", all(h$haplotype[h$ont_barcode == "barcode03"] == "none_detected"))

# Below the depth threshold: 40 callable reads, 20 carrying C580Y (50%) clears the read and
# fraction thresholds, so only the depth rule can keep it out
support_d <- rbind(support[support$ont_barcode != "barcode06", ],
                   sup_rows("R1", "barcode06", 40, list(C580Y = 20)))
od <- nr_k13_phasing(support_d, codons, samples)
check("40 callable reads with 50% C580Y are below min_depth 50: not above threshold",
      !any(od$support$above_threshold[od$support$ont_barcode == "barcode06" & od$support$aa_change == "C580Y"]))
od2 <- nr_k13_phasing(support_d, codons, samples, min_depth = 30)
check("the same barcode is above threshold at min_depth 30 (the depth rule is what excluded it)",
      any(od2$support$above_threshold[od2$support$ont_barcode == "barcode06" & od2$support$aa_change == "C580Y"]))

# Negative control carrying C580Y: the marker is excluded in the run
support2 <- rbind(support[support$ont_barcode != "barcode07", ],
                  sup_rows("R1", "barcode07", 5, list(C580Y = 3)), sup_rows("R1", "barcode07", 5, list(C580Y = 12))[0, ])
support2$callable_reads[support2$ont_barcode == "barcode07"] <- 50
support2$mut_reads[support2$ont_barcode == "barcode07" & support2$aa_change == "C580Y"] <- 12
support2$ref_reads <- support2$callable_reads - support2$mut_reads
o2 <- nr_k13_phasing(support2, codons, samples)
check("negative control with >= 10 C580Y reads: marker excluded in the run",
      all(o2$support$nc_carries[o2$support$aa_change == "C580Y"]) &&
      !any(o2$support$phased_marker[o2$support$aa_change == "C580Y"]))

# NC cross-talk under the relative cutoff (12 reads is 0.4% of a 3,000-read field barcode):
# the marker stays phased; the same 12 reads against 200-read barcodes exclude it (above)
support4 <- rbind(sup_rows("R1", "barcode01", 3000, list(C580Y = 1500)),
                  do.call(rbind, lapply(bcs[2:6], function(b) sup_rows("R1", b, 3000, list()))),
                  sup_rows("R1", "barcode07", 3000, list(C580Y = 12)))
o4 <- nr_k13_phasing(support4, codons, samples)
check("NC cross-talk of 12 reads under 5% of the run's depth does not exclude the marker",
      !any(o4$support$nc_carries[o4$support$aa_change == "C580Y"]) &&
      o4$support$phased_marker[o4$support$ont_barcode == "barcode01" & o4$support$aa_change == "C580Y"])

# Two markers at one codon (C469Y, C469F) both phased: mutant reads are phased, not dropped
support3 <- rbind(sup_rows("R1", "barcode01", 100, list(C469Y = 30, C469F = 30)),
                  do.call(rbind, lapply(bcs[2:7], function(b) sup_rows("R1", b, 100, list()))))
codons3 <- list("R1|barcode01" = codon_tab(c(rep_reads(rd(), 40), rep_reads(rd(c469 = "Y"), 30), rep_reads(rd(c469 = "F"), 30))))
for (b in bcs[-1]) codons3[[paste0("R1|", b)]] <- codon_tab(rep_reads(rd(), 20))
o3 <- nr_k13_phasing(support3, codons3, samples)
h3 <- o3$haplotypes[o3$haplotypes$ont_barcode == "barcode01", ]
check("shared codon: C469Y and C469F reads are phased",
      identical(sort(h3$haplotype), sort(c("WT", "C469Y", "C469F"))) && h3$phased_reads[1] == 100, paste(h3$haplotype, h3$reads))

# Candidates exist but no read is callable at all of them: one row with the counts (no empty table)
codons4 <- codons3; codons4[["R1|barcode01"]] <- codon_tab(rep_reads(rd(c469 = "-"), 100))
o4 <- nr_k13_phasing(support3, codons4, samples)
h4 <- o4$haplotypes[o4$haplotypes$ont_barcode == "barcode01", ]
check("no phased read: a none_phased row keeps unphased_reads and reads_total",
      nrow(h4) == 1 && h4$haplotype == "none_phased" && h4$unphased_reads == 100 && h4$reads_total == 100, h4)

# Run status is carried to every row
o5 <- nr_k13_phasing(support, codons, samples, run_qc = data.frame(run = "R1", status = "FAIL"))
check("run_background status labels every row", all(o5$support$run_background == "FAIL") && all(o5$haplotypes$run_background == "FAIL"))

cat(sprintf("k13 phasing (R): %d failed\n", fails))
quit(status = if (fails) 1 else 0)
