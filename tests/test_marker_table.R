#!/usr/bin/env Rscript
# Internal consistency of assets/resources/DR_variant_info_v2.xlsx: every marker's
# name must follow from its own nucleotide change. Run from the repo root:
#   Rscript tests/test_marker_table.R
suppressPackageStartupMessages(library(readxl))
d  <- as.data.frame(read_xlsx("assets/resources/DR_variant_info_v2.xlsx"))
gc <- read.csv("assets/resources/genetic_code.csv", stringsAsFactors = FALSE)
aa <- setNames(gc$aa_letter, gc$codon)
fails <- 0
check <- function(ok, msg) { if (!ok) { cat("  FAIL  ", msg, "\n", sep = ""); fails <<- fails + 1 } }

# Markers where the 3D7 reference already carries the mutant (dhps A437G): the
# name and aa_ref/aa_alt read wild-type -> mutant, i.e. the OPPOSITE way round to
# codon_ref -> codon_alt, which always follows the genome.
ref_is_mutant <- grepl("3D7 reference", d$notes, fixed = TRUE)

for (i in seq_len(nrow(d))) {
  r <- d[i, ]; id <- r$snp_id
  pos <- as.integer(r$pos_in_codon)
  want_id <- paste0(r$gene_short_name, "_", r$pos_in_gene_coding, "_", r$snp_ref, r$snp_alt)
  check(id == want_id, sprintf("%s: snp_id should be %s", id, want_id))
  check(r$codon_pos_in_gene == ceiling(r$pos_in_gene_coding / 3), sprintf("%s: codon number", id))
  check(r$pos_in_codon == (r$pos_in_gene_coding - 1) %% 3 + 1, sprintf("%s: position in codon", id))
  check(substr(r$codon_ref, pos, pos) == r$snp_ref, sprintf("%s: snp_ref not at codon position %d of %s", id, pos, r$codon_ref))
  cod <- strsplit(r$codon_ref, "")[[1]]; cod[pos] <- r$snp_alt; cod <- paste(cod, collapse = "")
  check(cod == r$codon_alt, sprintf("%s: codon_alt is %s, this SNP alone gives %s", id, r$codon_alt, cod))
  wt_aa <- if (ref_is_mutant[i]) r$aa_alt else r$aa_ref   # amino acid coded by codon_ref
  mt_aa <- if (ref_is_mutant[i]) r$aa_ref else r$aa_alt   # amino acid coded by codon_alt
  check(unname(aa[r$codon_ref]) == wt_aa, sprintf("%s: %s codes %s, table says %s", id, r$codon_ref, aa[r$codon_ref], wt_aa))
  check(unname(aa[r$codon_alt]) == mt_aa, sprintf("%s: %s codes %s, table says %s", id, r$codon_alt, aa[r$codon_alt], mt_aa))
  a <- c(r$aa_ref, r$aa_alt)
  want_name <- toupper(paste0(r$gene_short_name, "_", a[1], r$codon_pos_in_gene, a[2]))
  check(r$aa_mut_name == want_name, sprintf("%s: aa_mut_name is %s, should be %s", id, r$aa_mut_name, want_name))
}

# chrom_pos must run in the same direction as the coding position, within a gene.
for (g in unique(d$gene_short_name)) {
  x <- d[d$gene_short_name == g, ]
  off <- x$chrom_pos - x$pos_in_gene_coding
  check(length(unique(off)) == 1, sprintf("%s: chrom_pos - coding position is not constant (%s)", g,
        paste(unique(off), collapse = ",")))
}
check(!anyDuplicated(d$snp_id), "snp_id is unique")
if (fails) { cat(fails, "check(s) failed\n"); quit(status = 1) }
cat("marker table: all", nrow(d), "rows consistent\n")
