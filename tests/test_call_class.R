#!/usr/bin/env Rscript
# Unit test for bin/_call_class.R (Clair3 record classes for k13 / csp / msp1).
# Run from the repo root: Rscript tests/test_call_class.R
# Synthetic cells: a position the field samples are heterozygous at (AF ~0.5),
# where a clonal positive control calls GT 1 at AF ~1.
source("bin/_call_class.R")

fails <- 0
check <- function(what, got, want) {
  ok <- identical(got, want)
  if (!ok) { fails <<- fails + 1; cat("FAIL:", what, "got", deparse(got), "want", deparse(want), "\n") }
  else cat("ok:  ", what, "\n")
}

recurrent <- c("k13_1739_GA", "mdr1_551_AT")
cls <- function(gt, af, id) nr_call_class(gt, af, id, recurrent, hom_af_min = 0.8)

check("positive control clonal call at a recurrent position stays clonal",
      cls("1", 0.985, "k13_1739_GA"), "clonal")
check("... and keeps genotype 1", nr_class_genotype(cls("1", 0.985, "k13_1739_GA")), 1)
check("1/1 and 1|1 count as hom-alt",
      cls(c("1/1", "1|1"), c(0.9, 0.9), "k13_1739_GA"), c("clonal", "clonal"))
check("field het at a recurrent position is recurrent_het",
      cls("0/1", 0.53, "k13_1739_GA"), "recurrent_het")
check("... and its genotype is NA, not wild type",
      nr_class_genotype(cls("0/1", 0.53, "k13_1739_GA")), NA_real_)
check("0|1 at intermediate AF at a recurrent position is recurrent_het",
      cls("0|1", 0.6, "mdr1_551_AT"), "recurrent_het")
check("het at the mix_lo / mix_hi bounds is recurrent_het",
      cls(c("0/1", "0/1"), c(0.25, 0.75), "mdr1_551_AT"), c("recurrent_het", "recurrent_het"))
check("hom-alt below hom_af_min at a recurrent position is ref, not NA",
      cls("1", 0.66, "mdr1_551_AT"), "ref")
check("... and scores 0", nr_class_genotype(cls("1", 0.66, "mdr1_551_AT")), 0)
check("low-AF het at a recurrent position is ref",
      cls("0/1", 0.1, "k13_1739_GA"), "ref")
check("high-AF het at a recurrent position is ref",
      cls("0/1", 0.9, "k13_1739_GA"), "ref")
check("... and scores 0", nr_class_genotype(cls("0/1", 0.1, "k13_1739_GA")), 0)
check("clonal elsewhere", cls("1", 0.99, "dhfr_323_GA"), "clonal")
check("het at intermediate AF elsewhere is mixed", cls("0/1", 0.4, "dhfr_323_GA"), "mixed")
check("mixed scores 0", nr_class_genotype("mixed"), 0)
check("low-AF het elsewhere is ref", cls("0/1", 0.1, "dhfr_323_GA"), "ref")
check("RefCall is ref", cls("0/0", 0.02, "dhfr_323_GA"), "ref")
check("missing AF is never clonal", cls("1", NA, "dhfr_323_GA"), "ref")
check("character AF is coerced", cls("1", "0.95", "dhfr_323_GA"), "clonal")
check("missing snp_id is not recurrent", cls("0/1", 0.5, NA), "mixed")
check("vectorised", cls(c("1", "0/1", "0/0"), c(0.99, 0.5, 0), c("k13_1739_GA", "k13_1739_GA", "x")),
      c("clonal", "recurrent_het", "ref"))
check("vectorised, extreme-AF hets at a recurrent position",
      cls(c("0/1", "0/1"), c(0.1, 0.9), "k13_1739_GA"), c("ref", "ref"))

if (fails > 0) { cat(fails, "check(s) failed\n"); quit(status = 1) }
cat("all checks passed\n")
