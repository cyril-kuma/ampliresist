# Apply stage 13's kelch13 run-level rules (bin/_k13_phasing.R) to a directory of
# per-barcode read calls from bin/phase_k13_markers.py.
#   Rscript tests/k13_phasing_public/run_level.R <dir> <samples.csv> <out_prefix>
# samples.csv: run, ont_barcode, sample_id, role. Writes <out_prefix>_support.csv and
# <out_prefix>_haplotypes.csv.
args <- commandArgs(FALSE)
here <- dirname(gsub("~+~", " ", sub("^--file=", "", args[grepl("^--file=", args)][1]), fixed = TRUE))
source(file.path(here, "..", "..", "bin", "_k13_phasing.R"))
a <- commandArgs(TRUE)
d <- nr_k13_read_dir(a[1])
samples <- read.csv(a[2], stringsAsFactors = FALSE)
o <- nr_k13_phasing(d$support, d$codons, samples)
write.csv(o$support, paste0(a[3], "_support.csv"), row.names = FALSE)
write.csv(o$haplotypes, paste0(a[3], "_haplotypes.csv"), row.names = FALSE)
