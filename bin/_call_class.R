# ============================================================================
# _call_class.R  —  classify one Clair3 record for the k13 / csp / msp1 tables.
#
# Not an entrypoint; sourced by 02_genotype_calls.R and by tests/test_call_class.R.
# Base R only. Panel markers do not use this: they are called from read counts
# (bin/_panel_calls.R).
#
# Classes, in order of precedence:
#   clonal         GT hom-alt (1, 1/1, 1|1) and AF >= hom_af_min     -> genotype 1
#   recurrent_het  GT 0/1 with mix_lo <= AF <= mix_hi at a recurrent-heterozygous
#                  position (the catalogue in 02_genotype_calls.R)   -> genotype NA
#   mixed          GT 0/1 with mix_lo <= AF <= mix_hi, elsewhere     -> genotype 0
#   ref            anything else, including any other record at a
#                  catalogued position                               -> genotype 0
#
# A clonal call comes first on purpose. A position is catalogued as recurrent
# because the FIELD samples are heterozygous there at a similar AF; that says
# nothing about a control or a sample that is clonal at it. Before this order was
# fixed, a positive control's clonal k13 C580Y (GT 1, AF ~1) was masked together
# with the field samples' heterozygous calls and vanished from the k13 table.
# ============================================================================

NR_HOM_ALT_GT <- c("1", "1/1", "1|1")

nr_call_class <- function(gt, af, snp_id, recurrent_ids, hom_af_min = 0.8,
                          mix_lo = 0.25, mix_hi = 0.75) {
  af <- suppressWarnings(as.numeric(af))
  clonal    <- gt %in% NR_HOM_ALT_GT & !is.na(af) & af >= hom_af_min
  mixed     <- gt %in% c("0/1", "0|1") & !is.na(af) & af >= mix_lo & af <= mix_hi
  recurrent <- mixed & !is.na(snp_id) & snp_id %in% recurrent_ids
  ifelse(clonal, "clonal",
  ifelse(recurrent, "recurrent_het",
  ifelse(mixed, "mixed", "ref")))
}

# 1 for a clonal call, NA at a recurrent-heterozygous position (not callable, never
# scored as wild type), 0 otherwise.
nr_class_genotype <- function(call_class) {
  ifelse(call_class == "clonal", 1,
  ifelse(call_class == "recurrent_het", NA_real_, 0))
}
