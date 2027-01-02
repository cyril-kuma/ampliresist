#!/usr/bin/env Rscript
# Unit test for bin/_csp_haplotypes.R (csp C-terminal amino-acid haplotypes).
# Run from the repo root: Rscript tests/test_csp_haplotypes.R
source("bin/_csp_haplotypes.R")
gc  <- read.csv("assets/resources/genetic_code.csv", stringsAsFactors = FALSE)
cds <- nr_read_cds("assets/resources/csp_cds_3d7.fasta")

fails <- 0
check <- function(what, got, want) {
  ok <- identical(got, want)
  if (!ok) { fails <<- fails + 1; cat("FAIL:", what, "got", deparse(got), "want", deparse(want), "\n") }
  else cat("ok:  ", what, "\n")
}

check("the bundled csp CDS is the pipeline's csp reference",
      cds, nr_read_cds("assets/references/ref_genomes/target_gene_cds_seqs/ref_target_gene_cds_seq_csp.fasta"))
check("the window edges are whole codons of the amplicon (CDS 814-1143)",
      c(3L * (NR_CSP_CTD_FIRST - 1L) + 1L, 3L * NR_CSP_CTD_LAST), c(814L, 1143L))

# Synthetic base counts. `mut` maps CDS position -> base to put at 100 reads;
# `mix` maps position -> c(ref, alt) split 60/40 ref/alt; `skip` drops a codon's reads.
window <- (3L * (NR_CSP_CTD_FIRST - 1L) + 1L):(3L * NR_CSP_CTD_LAST)
sample_counts <- function(bc, mut = list(), mix = list(), skip = integer(), depth = 100) {
  rows <- lapply(window, function(p) {
    b <- substr(cds, p, p)
    v <- c(A = 0, C = 0, G = 0, T = 0)
    if (!is.null(mut[[as.character(p)]])) b <- mut[[as.character(p)]]
    v[b] <- depth
    if (!is.null(mix[[as.character(p)]])) { v[b] <- depth * 0.6; v[mix[[as.character(p)]]] <- depth * 0.4 }
    if (((p - 1L) %/% 3L + 1L) %in% skip) v[] <- 0
    data.frame(run = "R1", ont_barcode = bc, gene = "csp", pos = p,
               A = v[["A"]] %/% 2, C = v[["C"]] %/% 2, G = v[["G"]] %/% 2, T = v[["T"]] %/% 2,
               a = v[["A"]] - v[["A"]] %/% 2, c = v[["C"]] - v[["C"]] %/% 2,
               g = v[["G"]] - v[["G"]] %/% 2, t = v[["T"]] - v[["T"]] %/% 2)
  })
  do.call(rbind, rows)
}
codon_at <- function(n) substr(cds, 3L * (n - 1L) + 1L, 3L * n)
# a base change at the first position of codon n that changes the amino acid / not
nonsyn <- function(n) { b <- substr(codon_at(n), 1, 1); list(pos = 3L * (n - 1L) + 1L, base = if (b == "A") "G" else "A") }
syn3   <- function(n) { # third-position change that keeps the amino acid
  for (b in c("A", "C", "G", "T")) {
    cod <- paste0(substr(codon_at(n), 1, 2), b)
    if (cod != codon_at(n) && nr_translate_codon(cod, gc) == nr_translate_codon(codon_at(n), gc)) return(list(pos = 3L * n, base = b))
  }
}
n1 <- nonsyn(299); n2 <- nonsyn(327); s1 <- syn3(300)
mk <- function(p) setNames(list(p$base), as.character(p$pos))

counts <- rbind(
  sample_counts("barcode01"),                                                        # 3D7
  sample_counts("barcode02", mut = c(mk(n1), mk(n2))),                                # two changes
  sample_counts("barcode03", mut = mk(s1)),                                           # synonymous only
  sample_counts("barcode04", skip = 310L),                                            # a codon with no reads
  sample_counts("barcode05", mut = mk(n1)),                                           # one change
  sample_counts("barcode06", mix = setNames(list(n1$base), as.character(n1$pos)))     # 60/40 mixed at n1
)
samples <- data.frame(run = "R1", ont_barcode = sprintf("barcode%02d", 1:7),
                      sample_id = sprintf("S%d", 1:7), stringsAsFactors = FALSE)  # 7 has no reads at all
cc <- nr_csp_codon_calls(counts, samples, cds, gc, min_depth = 50, mixed_min_frac = 0.10)
hp <- nr_csp_haplotypes(cc, csp_ok = c(S5 = FALSE))
get <- function(id) hp[hp$sample_id == id, ]

# literals, so a wrong translation cannot pass on both sides (3D7 GCC -> ACC, CTT -> ATT)
aa1 <- "A299T"
aa2 <- "L327I"
check("one row per sample x codon of the window", nrow(cc), 7L * 110L)
check("3D7 reads give the 3D7 haplotype", get("S1")$haplotype, "3D7")
check("two amino-acid changes are listed in residue order", get("S2")$haplotype, paste(aa1, aa2, sep = "+"))
check("a synonymous change is not part of the haplotype", get("S3")$haplotype, "3D7")
check("... and is counted apart", get("S3")$n_synonymous, 1L)
check("a codon with no reads makes the haplotype NA, never 3D7", get("S4")$haplotype, NA_character_)
check("... with status incomplete and the count of uncalled codons", c(get("S4")$status, get("S4")$codons_uncalled), c("incomplete", "1"))
check("an amplicon below the coverage threshold gives no haplotype",
      list(get("S5")$status, get("S5")$haplotype), list("amplicon below coverage threshold", NA_character_))
check("a 60/40 mixed codon is called by its majority (3D7) and flagged",
      c(get("S6")$haplotype, get("S6")$mixed_codons), c("3D7", "299"))
check("a sample with no reads is incomplete", get("S7")$status, "incomplete")

ch <- nr_csp_changes(cc)
check("changes table lists both amino-acid changes of S2 inside the published range",
      ch$change[ch$sample_id == "S2" & ch$change != "synonymous"], c(aa1, aa2))
check("... flagged as inside residues 288-362", ch$in_published_range[ch$sample_id == "S2"], c(TRUE, TRUE))

fr <- nr_csp_haplotype_frequencies(hp)
check("frequencies count only completely read samples (S1, S2, S3, S6)",
      fr$n_called[fr$run == "all runs"][1], 4L)
check("3D7 is 3 of 4", fr$n[fr$run == "all runs" & fr$haplotype == "3D7"], 3L)
rf <- nr_csp_residue_frequencies(cc, hp)
check("residue frequency of the change at 299: 1 of 4 completely read samples",
      c(rf$n[rf$change == aa1], rf$n_called[rf$change == aa1]), c(1L, 4L))

# Clair3 records as a sample-column table. A run where no record passed the depth
# filter stopped stage 13 with "Error in 1:maxn: result would be too long a vector".
rec <- data.frame(sample_id = character(), snp_id = character(), genotype = numeric())
check("no csp record gives an empty table with the snp_id column only",
      nr_csp_sample_calls(rec), data.frame(snp_id = character()))
rec <- data.frame(sample_id = c("S2", "S2", "S1"), snp_id = c("csp_950_GA", "csp_1001_AG", "csp_950_GA"),
                  genotype = c(1, 0, 1))
check("one column per sample, 0 where it has no record, rows in snp_id order",
      nr_csp_sample_calls(rec),
      data.frame(snp_id = c("csp_1001_AG", "csp_950_GA"), S2 = c(0, 1), S1 = c(0, 1)))

if (fails) { cat(fails, "failure(s)\n"); quit(status = 1) }
cat("all csp haplotype checks passed\n")
