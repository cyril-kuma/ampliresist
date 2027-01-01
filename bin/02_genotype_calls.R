#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Nextflow stages bin/ onto PATH inside the task, so resolve our own location to
# source the shared preamble (_setup.R -> _pipeline_paths.R) that sits alongside.
# ---------------------------------------------------------------------------
local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  assign("NR_BIN", dirname(normalizePath(f[1])), envir = .GlobalEnv)
})
source(file.path(NR_BIN, "_setup.R"))
source(file.path(NR_BIN, "_panel_calls.R"))
source(file.path(NR_BIN, "_call_class.R"))
source(file.path(NR_BIN, "_run_background.R"))
source(file.path(NR_BIN, "_csp_haplotypes.R"))

source(file.path(NR_BIN, "_k13_phasing.R"))

########### R script: per-sample genotype/haplotype calls.
### Panel markers are genotyped from read counts at each position (stage 12b,
### bin/_panel_calls.R): majority allele, a mixed flag, NA below the depth
### threshold. The Clair3 VCFs are still read for k13 discovery, csp/msp1 and the
### recurrent-heterozygous catalogue used by stage 17. The run-level background
### check (bin/_run_background.R) says whether a run's calls can be read per sample.

##################### R script to read in BED files to check coverage

##### Load packages
library("tidyverse")
library("vcfR")
library("readxl")

out_variant_info_fn <- file.path(analysis_dr_2, paste0(MinION_run_name, "_variants_linked_to_metadata_intermediate_file.csv")) # for vcf_varcount_df4
out_variant_info2_fn <- file.path(analysis_dr_2, paste0(MinION_run_name, "_variants_linked_to_metadata_intermediate_file2.csv")) # for vcf_tbl_all_varinfo2
out_keysnp_allsamp_genotypes_fn <- file.path(analysis_dr_2, paste0(MinION_run_name, "_genotype_calls_samplecols.csv")) # for keysnps_allsamps_gt
out_panel_calls_fn <- file.path(analysis_dr_2, paste0(MinION_run_name, "_panel_read_calls.csv")) # for panel_calls
out_k13_support_fn <- file.path(analysis_dr_2, paste0(MinION_run_name, "_k13_marker_support.csv")) # kelch13 read support, per barcode x marker
out_k13_haplotypes_fn <- file.path(analysis_dr_2, paste0(MinION_run_name, "_k13_read_haplotypes.csv")) # kelch13 markers phased on single reads
out_run_bg_positions_fn <- file.path(analysis_dr_2, paste0(MinION_run_name, "_run_background_check.csv")) # run check, per position
out_run_qc_fn <- file.path(analysis_dr_2, paste0(MinION_run_name, "_run_qc.csv")) # run check, per run
out_keysnp_allsamp_genotypes_samprows_fn <- file.path(analysis_dr_2, paste0(MinION_run_name, "_genotype_calls_haplotypes_samplerows_v2.csv")) # for snp_calls_t3
out_k13_calls_info_fn <- file.path(analysis_dr_2, paste0(MinION_run_name, "_k13_variant_info.csv")) # for k13_snps_allsamps_df
out_csp_genotypes_long_fn <- file.path(analysis_dr_2, paste0(MinION_run_name, "_csp_nref_genotype_calls_long.csv")) # for vcf_tbl_all_csp
out_csp_genotypes_samps_fn <- file.path(analysis_dr_2, paste0(MinION_run_name, "_csp_genotype_calls_samplecols.csv")) # for csp_samp_calls
out_csp_aa_changes_fn <- file.path(analysis_dr_2, paste0(MinION_run_name, "_csp_ctd_aa_changes_long.csv")) # csp_changes
out_csp_haplotypes_fn <- file.path(analysis_dr_2, paste0(MinION_run_name, "_csp_ctd_haplotypes_samplerows.csv")) # csp_haps
out_csp_hap_freq_fn <- file.path(analysis_dr_2, paste0(MinION_run_name, "_csp_ctd_haplotype_frequencies.csv")) # csp_hap_freq
out_csp_residue_freq_fn <- file.path(analysis_dr_2, paste0(MinION_run_name, "_csp_ctd_residue_frequencies.csv")) # csp_residue_freq
out_msp1_genotypes_long_fn <- file.path(analysis_dr_2, paste0(MinION_run_name, "_msp1_nref_genotype_calls_long.csv")) # for vcf_tbl_all_msp1
out_plot_msp1_genetic_distance_fn <- file.path(analysis_dr_2, paste0(MinION_run_name, "_plot_msp1_genetic_distance_NJT.png")) # for msp1 NJT


##### Import data

## list of variants to call
snp_data <- read_excel(file.path(resource_dir, "DR_variant_info_v2.xlsx"), sheet = 1)

## kelch13 info
k13_annotated <- read.csv(file.path(resource_dir, "k13_seq_annotated.csv"))
genetic_code <- read.csv(file.path(resource_dir, "genetic_code.csv"))
k13_who_catalog_path <- file.path(resource_dir, "k13_who_artemisinin_partial_resistance_markers.csv")
k13_who_catalog <- if (file.exists(k13_who_catalog_path)) {
  read.csv(k13_who_catalog_path, stringsAsFactors = FALSE)
} else {
  warning("WHO K13 marker catalogue not found: ", k13_who_catalog_path)
  data.frame(aa_change = character(), classification = character())
}

### Import the vcf files
# construct directory for importing vcf files
nflow_results_dir <- file.path(input_run_dir, "variant_calling_unzip")

if (!dir.exists(nflow_results_dir)) {
  stop("VCF directory not found: ", nflow_results_dir)
}


## Extract the file names
dataFiles <- list() # creates a list
listvcf <- list.files(nflow_results_dir, pattern = "\\.vcf$", full.names = FALSE) # all vcf files
if (length(listvcf) == 0) {
  stop("No VCF files found in: ", nflow_results_dir)
}
for (k in 1:length(listvcf)){
  dataFiles[[k]] <- read.vcfR(file.path(nflow_results_dir, listvcf[k]))
}

# Alternative method for getting all the files
#dataFiles <- lapply(Sys.glob(paste(nflow_results_dir,MinION_run_name,"_barcode*",".vcf",sep="")), read.vcfR)

## Check it out
length(dataFiles)
#dataFiles[[12]]
#dataFiles[[2]]



### Check whether any vcf files don't have any variants

n <- length(dataFiles)

for (i in 1:n) {
  
  kn <- nrow(extract.gt(dataFiles[[i]]))
  
  result <- ifelse(kn>0,
                   print(paste("PASS! Vcf file no. ", i, " contains >=1 variant", sep="")),
                   print(paste("** FAIL! Vcf file no. ", i, " contains zero variants! **", sep="")))
}



######## Create dataframe of variant counts

mylist <- list()

n <- length(dataFiles)

for (i in 1:n) {
  
  # Count number of variants in the vcf file
  kn <- nrow(extract.gt(dataFiles[[i]]))

  mylist[[i]] <- kn
  
}

vcf_varcount_df <- data.frame(do.call("rbind", mylist)) %>%
  rename("variant_count" = "do.call..rbind...mylist.")
vcf_varcount_df$vcf_fn <- listvcf
vcf_varcount_df

vcf_varcount_df$zero_variants <- ifelse(vcf_varcount_df$variant_count<1, TRUE, FALSE)



## amplicon sequence names
vcf_varcount_df2 <- within(vcf_varcount_df, {
  
  # Convert to character
  vcf_fn <- as.character(vcf_fn)
  
  # Convert to integer for the numerical value of unique ID
  amplicon_id <- as.character(as.integer(factor(vcf_fn, levels = unique(vcf_fn))))
  
  # Rename with study format
  amplicon_id <- ifelse(nchar(amplicon_id) == 1, paste0('GH22', multiplex_run, '_SEQ', '00', amplicon_id),
                        ifelse(nchar(amplicon_id) == 2, paste0('GH22', multiplex_run, '_SEQ', '0', amplicon_id),
                               ifelse(nchar(amplicon_id) == 3, paste0('GH22', multiplex_run, '_SEQ', amplicon_id), NA)
                        )
  )
})


### Barcodes
## Extract the barcodes
vcf_varcount_df2$ont_barcode <- vcf_varcount_df2$vcf_fn
vcf_varcount_df2$ont_barcode <- gsub(".*_barcode","barcode", vcf_varcount_df2$vcf_fn, perl = TRUE); head(vcf_varcount_df2)
vcf_varcount_df2$ont_barcode <- gsub("_.*","", vcf_varcount_df2$ont_barcode, perl = TRUE); head(vcf_varcount_df2)



#vcf_varcount_df2$ont_multiplex_run <- multiplex_run ### This will get imported with the metadata
#vcf_varcount_df2$ont_seq_date <- multiplex_seq_date

## Extract amplicon gene names
vcf_varcount_df2$amplicon_gene_target <- vcf_varcount_df2$vcf_fn
vcf_varcount_df2$amplicon_gene_target <- vcf_varcount_df2$amplicon_gene_target %>%
  gsub("^.*_barcode[0-9]+_", "", ., perl = TRUE) %>%
  gsub("\\\\.vcf$", "", ., perl = TRUE)
vcf_varcount_df2$amplicon_gene_target

head(vcf_varcount_df2)


## Add in the sample IDs from metadata file
colnames(metadata)
meta_ed <- metadata %>%
  select(-notes, -patient_id)

# Key on (run, barcode): barcode01 exists on every flowcell, so joining on
# ont_barcode alone would mis-assign samples once runs are pooled.
vcf_varcount_df2$ont_multiplex_group <- nr_run_from_file(vcf_varcount_df2$vcf_fn)

vcf_varcount_df3 <- merge(vcf_varcount_df2, meta_ed,
                          by=c("ont_multiplex_group","ont_barcode"),
                          all.x=T, all.y=F)

# merge() re-sorts by the join key, but `dataFiles` is in list.files() order and
# is indexed by row position below (dataFiles[-empty_vcfs]). Those two orderings
# happened to agree before; restore it explicitly rather than depend on that.
vcf_varcount_df3 <- vcf_varcount_df3[match(listvcf, vcf_varcount_df3$vcf_fn), ]
stopifnot(identical(as.character(vcf_varcount_df3$vcf_fn), as.character(listvcf)))

col_ord1 <- c("sample_id",
              "collection_site",
              "ont_seq_date",
              "ont_multiplex_group",
              "ont_barcode",
              "amplicon_id",
              "amplicon_gene_target",
              "vcf_fn",
              "variant_count",
              "zero_variants")

vcf_varcount_df3 <- vcf_varcount_df3 %>% select(all_of(col_ord1))

head(vcf_varcount_df3,7)
nrow(vcf_varcount_df3)



######## Remove vcf files from list if they have zero variants

empty_vcfs <- which(vcf_varcount_df3$zero_variants == TRUE)

dataFiles_noempty <- dataFiles[-c(empty_vcfs)];

length(dataFiles)
length(dataFiles_noempty)

# keep track of sample order
vcf_varcount_df4 <- vcf_varcount_df3 %>%
  filter(zero_variants==FALSE) %>%
  arrange(vcf_fn)

head(vcf_varcount_df4,7)
nrow(vcf_varcount_df4)



###############
list_length <- length(dataFiles_noempty)
### Testing with 1 sample
dataFiles_noempty[3]
# Extract genotypes + variant info
temp  <- vcfR2tidy(dataFiles_noempty[[list_length]], format_fields = c("GT", "DP", "AF"))
fix   <- temp$fix %>% select(-ChromKey)
gt    <- temp$gt  %>% select(-ChromKey)
# (temp$meta is VCF format metadata, not sample metadata — not needed)
# Combine into 1 table
fixgt <- left_join(fix, gt, by = "POS")



############## loooooooooooop

n2 <- length(dataFiles_noempty)

mylist2 <- list()

for (j in 1:n2) {
  
  ##### Turning vcf into formatted tibble for each gene amplicon
  # Extract genotypes + variant info
  temp <- vcfR2tidy(dataFiles_noempty[[j]], format_fields = c("GT", "DP", "AF"))
  fix <- temp$fix %>% select(-ChromKey)
  gt  <- temp$gt  %>% select(-ChromKey)
  # Combine into 1 table (temp$meta is VCF format metadata, not sample metadata — not needed here)
  fixgt <- left_join(fix, gt, by = "POS")
  # Select columns with anticipated new names
  gtcols <- c("Gene", "Pos", "Ref", "Alt", "DP", "Qual", "Filter", "Pileup_call", "Alignment_call", "GT", "AF")
  # Fiddle with formatting
  ampx_tbl_fix_sampx <- fixgt %>%
    rename(Gene=CHROM,
           Pos=POS,
           Ref=REF,
           Alt=ALT,
           Qual=QUAL,
           Filter=FILTER,
           Pileup_call=P,
           Alignment_call="F",
           GT=gt_GT,
           DP=gt_DP,
           AF=gt_AF) %>%  # rename things
    select(all_of(gtcols))  # select desired vcf components

  ampx_tbl_fix_sampx$seq_count_temp = j
  
  mylist2[[j]] <- ampx_tbl_fix_sampx
  
}

# This may have emptied some tibbles of any content, if there were no variants that make it through filtering
xtemp <- length(dataFiles_noempty)
ytemp <- length(mylist2)

ifelse(xtemp==ytemp,
       "No change in number of vcfs included in the list - all good :-D",
       "Number of vcfs has changed! Danger!")

vcf_tbl_all <- data.frame(do.call("rbind", mylist2)) %>%
  arrange(seq_count_temp) %>%
  mutate(Gene = str_replace(Gene, "ref_target_gene_cds_3D7_DR1_crt", "crt")) %>%
  mutate(Gene = str_replace(Gene, "ref_target_gene_cds_3D7_AG1_csp", "csp")) %>%
  mutate(Gene = str_replace(Gene, "ref_target_gene_cds_3D7_DR1_dhfr", "dhfr")) %>%
  mutate(Gene = str_replace(Gene, "ref_target_gene_cds_3D7_DR1_dhps", "dhps")) %>%
  mutate(Gene = str_replace(Gene, "ref_target_gene_cds_3D7_DR1_k13", "k13")) %>%
  mutate(Gene = str_replace(Gene, "ref_target_gene_cds_3D7_DR1_mdr1", "mdr1")) %>%
  mutate(Gene = str_replace(Gene, "ref_target_gene_cds_3D7_AG1_msp1", "msp1"))

# Add SNP names
vcf_tbl_all2 <- within(vcf_tbl_all, {
  snp_id = paste0(Gene,"_",Pos,"_",Ref,Alt)
})
  


###### Merge with sample metadata

### key step - need to ensure order matches ###

xtemp = n_distinct(vcf_tbl_all2$seq_count_temp)
ytemp = nrow(vcf_varcount_df4)

ifelse(xtemp==ytemp,
       "Unique seq counts matches variant count - all good :-D",
       "Number of variants has changed! Danger!")

vcf_varcount_df4$seq_count_temp <- row.names(vcf_varcount_df4)
vcf_varcount_df4$seq_count_temp <- as.numeric(vcf_varcount_df4$seq_count_temp)

vcf_tbl_all2$seq_count_temp <- as.numeric(vcf_tbl_all2$seq_count_temp)

vcf_tbl_all_varinfo <- merge(vcf_tbl_all2, vcf_varcount_df4,
                             by="seq_count_temp",
                             all.x=T, all.y=T) %>%
  arrange(seq_count_temp)

head(vcf_tbl_all_varinfo,15)

nrow(vcf_tbl_all2)
nrow(vcf_tbl_all_varinfo)

xtemp = nrow(vcf_tbl_all2)
ytemp = nrow(vcf_tbl_all_varinfo)

ifelse(xtemp==ytemp,
       "Number of variants is the same as before merging with metadata - all good :-D",
       "Number of variants has changed! Danger!")


# Check the variant gene matches the vcf call gene names - should be identical
vcf_tbl_all_varinfo$gene_check_temp <- ifelse(vcf_tbl_all_varinfo$Gene==vcf_tbl_all_varinfo$amplicon_gene_target,
       0, 1)
ifelse(sum(vcf_tbl_all_varinfo$gene_check_temp)==0,
       "Gene names from vcf calls and variant metadata all match up - all good :-D",
       "Gene names don't match! Danger!")

### Now filter SNPs by quality score, biallelic PASS status, and configured DP threshold

# Per-SNP depth filter, matching the amplicon coverage threshold in stage 1 (50x
# default, user-set with --min_cov). The pipeline
# always passes it. Override with env var NANORAVE_MIN_DP.
min_snp_dp <- as.numeric(Sys.getenv("NANORAVE_MIN_DP", unset = "50"))
vcf_tbl_all_varinfo2 <- vcf_tbl_all_varinfo %>%
  filter(Filter=="PASS" & # quality pass
           Qual >= 1 & # Quality score >=1 (NOTE: Clair3 QUAL here maxes ~27, so this is effectively no quality filter)
           nchar(Ref) < 2 & # single SNP ref
           nchar(Alt) < 2 & # single SNP alt (ie biallelic)
           DP >= min_snp_dp) # per-SNP read depth

dim(vcf_tbl_all_varinfo)
dim(vcf_tbl_all_varinfo2)


## Clean up columns
col_ord2 <- c("sample_id",
              "collection_site",
              "ont_seq_date",
              "ont_multiplex_group",
              "ont_barcode",
              "amplicon_id",
              "vcf_fn",
              "Gene",
              "Pos",
              "Ref",
              "Alt",
              "Qual",
              "Filter",
              "Pileup_call",
              "Alignment_call",
              "DP",
              "AF",
              "GT",
              "snp_id")
              
vcf_tbl_all_varinfo2 <- vcf_tbl_all_varinfo2 %>% select(all_of(col_ord2))

# ---------------------------------------------------------------------------
# COERCE THE NUMERIC FIELDS. vcfR returns the FORMAT fields as CHARACTER, and R
# then does the wrong thing quietly:
#
#   mean(c("0.65","0.66"))  -> NA        (silently!)
#   sd(c("0.65","0.66"))    -> 0.007     (works - it coerces internally)
#   "0.9091" >= 0.8         -> STRING comparison, not numeric
#
# The string comparison happens to give the right answer for AF in [0,1] purely
# because lexicographic order coincides with numeric order for same-format
# decimals - but it is wrong in principle, and it silently defeated the artefact
# rule (af_mean came out NA for every position, so nothing was ever flagged).
# ---------------------------------------------------------------------------
vcf_tbl_all_varinfo2 <- vcf_tbl_all_varinfo2 %>%
  mutate(across(any_of(c("AF", "DP", "Qual", "Pos")), ~ suppressWarnings(as.numeric(.x))))

stopifnot(is.numeric(vcf_tbl_all_varinfo2$AF), is.numeric(vcf_tbl_all_varinfo2$DP))

head(vcf_tbl_all_varinfo2,15)
dim(vcf_tbl_all_varinfo2)


### Classify each Clair3 record (k13 discovery, csp, msp1; NOT the panel markers)
# Pf blood-stage is haploid; Clair3 was run with --haploid_precise. A clonal
# variant is emitted as homozygous-alt (GT "1" or "1/1") at AF ~1.0, so only a
# confident hom-alt call counts as a variant here; a 0/1 call is kept as "mixed"
# and scored 0. Override the hom-alt AF floor with env NANORAVE_HOM_AF.
# Panel markers are NOT classified this way: they are called from read counts
# (see "PANEL GENOTYPES FROM READ COUNTS" below).
hom_af_min <- as.numeric(Sys.getenv("NANORAVE_HOM_AF", unset = "0.8"))

# ===========================================================================
# RECURRENT-HETEROZYGOUS CATALOGUE  (formerly "artefact catalogue")
#
# A position is catalogued when the field samples are called heterozygous there
# in nearly every sample, at a similar AF, and homozygous in none. Haploid
# parasites in independent infections do not share a clone ratio, so such a
# position is not read as a per-sample genotype. What produces the pattern is NOT
# decided here: DNA shared across the run (contamination or carry-over, which the
# negative control should show) and a site-specific assay effect both can. Whether
# a run carries shared DNA is the job of the run-level background check, and
# docs/CALLABILITY.md says what each output means. The catalogue makes no claim
# about any marker.
#
# Uses of the catalogue:
#   * stage 17 leaves these positions out of its heterozygosity count;
#   * a k13 / csp / msp1 record at these positions gets class "recurrent_het" and
#     genotype NA only when it is a heterozygous call at intermediate AF (the
#     recurrent pattern). Any other record there is called as anywhere else: a
#     clonal hom-alt call is kept (a positive control's clonal k13 C580Y, GT 1,
#     AF ~1, stays in the k13 table), a low- or high-AF record is ref.
#   * it never masks panel markers.
#
# Criteria (all required), over the field samples' Clair3 records:
#   frac_het       >= NANORAVE_ARTEFACT_MIN_HET  (0.90)  heterozygous in nearly every call
#   frac_specimens >= NANORAVE_ARTEFACT_MIN_FRAC (0.40)  called in many specimens
#   AF mean within [NANORAVE_ARTEFACT_AF_LO, _AF_HI] (0.35-0.75), sd < _MAX_SD (0.10)
#   at least NANORAVE_ARTEFACT_MIN_N (5) field specimens in the cohort
# frac_het carries the decision: a position with homozygous calls in a real share
# of the samples (csp 950 at mean AF 0.74, for example) is never catalogued.
# ===========================================================================
art_min_het  <- as.numeric(Sys.getenv("NANORAVE_ARTEFACT_MIN_HET",  unset = "0.90"))
art_min_frac <- as.numeric(Sys.getenv("NANORAVE_ARTEFACT_MIN_FRAC", unset = "0.40"))
art_af_lo    <- as.numeric(Sys.getenv("NANORAVE_ARTEFACT_AF_LO",   unset = "0.35"))
art_af_hi    <- as.numeric(Sys.getenv("NANORAVE_ARTEFACT_AF_HI",   unset = "0.75"))
art_max_sd   <- as.numeric(Sys.getenv("NANORAVE_ARTEFACT_MAX_SD",  unset = "0.10"))
art_min_n    <- as.numeric(Sys.getenv("NANORAVE_ARTEFACT_MIN_N",   unset = "5"))
mix_lo <- 0.25; mix_hi <- 0.75

# Controls are left out of the statistics: a clonal control would pull the mean
# and sd of a position it carries.
# Rows with a missing snp_id come from the outer join upstream and are not real
# positions; grouping them would create a phantom "NA" position.
field_calls <- vcf_tbl_all_varinfo2 %>%
  filter(!nr_is_control(sample_id), !is.na(snp_id), !is.na(AF))
n_field_specimens <- dplyr::n_distinct(field_calls$sample_id)

artefact_stats <- field_calls %>%
  group_by(snp_id) %>%
  summarise(n_called  = dplyr::n(),
            af_mean   = mean(AF, na.rm = TRUE),
            af_sd     = stats::sd(AF, na.rm = TRUE),
            frac_het  = mean(GT %in% c("0/1", "0|1"), na.rm = TRUE),
            .groups   = "drop") %>%
  mutate(
    frac_specimens = n_called / max(n_field_specimens, 1),
    af_sd          = ifelse(is.na(af_sd), 0, af_sd),
    # Column name kept for stage 17; it means "catalogued as recurrent-heterozygous".
    is_artefact    = n_field_specimens >= art_min_n &
                     frac_het       >= art_min_het  &
                     frac_specimens >= art_min_frac &
                     af_mean >= art_af_lo & af_mean <= art_af_hi &
                     af_sd   <  art_max_sd
  )

recurrent_ids <- artefact_stats$snp_id[artefact_stats$is_artefact]
recurrent_ids <- recurrent_ids[!is.na(recurrent_ids)]

if (length(recurrent_ids) > 0) {
  message("[stage2] recurrent-heterozygous positions (Clair3 records; left out of stage 17, ",
          "NA for non-clonal k13/csp/msp1 records; panel calls come from read counts): ",
          paste(recurrent_ids, collapse = ", "))
} else {
  message("[stage2] no recurrent-heterozygous positions (cohort n=", n_field_specimens, ").")
}

# Written under its historical name: stage 17 looks for *_artefact_catalogue.csv.
write.csv(artefact_stats %>% arrange(desc(frac_specimens)),
          file = file.path(analysis_dr_2, paste0(MinION_run_name, "_artefact_catalogue.csv")),
          row.names = FALSE)

vcf_tbl_all_varinfo2 <- vcf_tbl_all_varinfo2 %>%
  mutate(
    call_class  = nr_call_class(GT, AF, snp_id, recurrent_ids, hom_af_min = hom_af_min,
                                mix_lo = mix_lo, mix_hi = mix_hi),
    GT_majority = nr_class_genotype(call_class)
  )

message("[stage2] call classes: ",
        paste(names(table(vcf_tbl_all_varinfo2$call_class)),
              table(vcf_tbl_all_varinfo2$call_class), sep = "=", collapse = "  "))

## Add a column whether likely het, defined by a cutoff
het_cutoff = 0.9 # e.g. if using 90%, then non-ref AF >90%==hom-nref or <10%==hom-ref; in between == het
vcf_tbl_all_varinfo2$is_het <- ifelse( (vcf_tbl_all_varinfo2$AF < het_cutoff) &
                                         (vcf_tbl_all_varinfo2$AF > (1-het_cutoff) ),
                                       TRUE, FALSE)

summary(vcf_tbl_all_varinfo2$is_het) # Tells you how many hets

vcf_tbl_all_varinfo2 <- vcf_tbl_all_varinfo2 %>% # Rename GT_majority to genotype
  rename(genotype=GT_majority)

# Note - The AF (allelic frequency) is the percentage of the alternative allele.
# 1-AF is the reference allele. If 1-AF >0.5, the reference allele is the majority.



### Add in SNP data for the samples - note this is ignoring kelch13 which we deal with separately (below)
colnames(snp_data)

snp_data_cols <- c("snp_id",
                   "chrom",
                   "chrom_pos",
                   "pos_in_gene_coding",
                   "pos_in_codon",
                   "snp_ref",
                   "snp_alt",
                   "codon_pos_in_gene",
                   "codon_ref",
                   "codon_alt",
                   "aa_ref",
                   "aa_alt",
                   "aa_mut_name",
                   "key_snp")

snp_data_v2 <- snp_data %>%
  select(all_of(snp_data_cols)) %>%
  filter(key_snp == TRUE) %>%
  select(-key_snp)

# ---------------------------------------------------------------------------
# REFERENCE-POLARITY CORRECTION
#
# For most markers the 3D7 reference carries the WILD-TYPE allele, so
# "non-reference call" == "mutation present". That is NOT universally true.
#
# The 3D7 reference genuinely carries the RESISTANT allele at dhps codon 437
# (reference codon GGT = Gly = 437G; the marker table's own note says "present in
# 3D7 reference strain"). For that marker, a specimen matching the reference IS
# the mutant, and a non-reference call is the WILD TYPE. Scoring it like the
# others reported A437G = 0% when 437G is in fact at ~100% -- the exact opposite.
# (Girgis 2023 likewise notes the 3D7 dhps haplotype is SGKAA, i.e. 437G.)
#
# Rather than hard-code dhps 437, DERIVE the polarity: translate the reference
# codon from the marker table and compare it with the amino acid the table claims
# is the reference. Where they disagree, the reference carries the mutant and the
# genotype must be inverted. This self-corrects for any marker added later.
# ---------------------------------------------------------------------------
nr_codon_table <- c(
  TTT="F",TTC="F",TTA="L",TTG="L",CTT="L",CTC="L",CTA="L",CTG="L",
  ATT="I",ATC="I",ATA="I",ATG="M",GTT="V",GTC="V",GTA="V",GTG="V",
  TCT="S",TCC="S",TCA="S",TCG="S",CCT="P",CCC="P",CCA="P",CCG="P",
  ACT="T",ACC="T",ACA="T",ACG="T",GCT="A",GCC="A",GCA="A",GCG="A",
  TAT="Y",TAC="Y",CAT="H",CAC="H",CAA="Q",CAG="Q",AAT="N",AAC="N",
  AAA="K",AAG="K",GAT="D",GAC="D",GAA="E",GAG="E",TGT="C",TGC="C",
  TGG="W",CGT="R",CGC="R",CGA="R",CGG="R",AGT="S",AGC="S",AGA="R",
  AGG="R",GGT="G",GGC="G",GGA="G",GGG="G")

snp_data_v2 <- snp_data_v2 %>%
  mutate(
    codon_ref_aa   = unname(nr_codon_table[toupper(codon_ref)]),
    ref_is_mutant  = !is.na(codon_ref_aa) & (codon_ref_aa != aa_ref)
  )

inverted <- snp_data_v2 %>% filter(ref_is_mutant)
if (nrow(inverted) > 0) {
  message("[stage2] reference carries the MUTANT allele at ", nrow(inverted),
          " marker(s): ", paste(inverted$aa_mut_name, collapse = ", "),
          ". Raw genotypes are LEFT AS-IS here (the dhps haplotype builder below ",
          "depends on 'non-reference' semantics); the polarity is corrected when ",
          "prevalence is reported, in 03_resistance_frequencies.R.")
} else {
  warning("[stage2] no reference-carries-mutant marker detected. dhps A437G is ",
          "expected to be one (3D7 = SGKAA). Check the marker table.")
}

# IMPORTANT: `genotype` stays as "non-reference call" and is NOT inverted here.
# The dhps haplotype builder further down already encodes the correct polarity by
# hand (dhps_1310_GC == 0 -> "SGKAA" i.e. 437G; == 1 -> "SAKAA" i.e. 437A), so
# inverting the raw genotype would corrupt the haplotype -- the one output that is
# currently right. The polarity correction is applied at the REPORTING layer, in
# 03_resistance_frequencies.R, where the per-marker "A437G" prevalence is computed.
# `ref_is_mutant` is exported below so that stage 3 can do it.
write.csv(snp_data_v2 %>% select(snp_id, aa_mut_name, aa_ref, aa_alt,
                                 codon_ref, codon_ref_aa, ref_is_mutant),
          file = file.path(analysis_dr_2, paste0(MinION_run_name, "_marker_polarity.csv")),
          row.names = FALSE)

# ---------------------------------------------------------------------------
# PANEL GENOTYPES FROM READ COUNTS (2026-12)
#
# Each panel marker is called from the bases the reads carry at that position
# (stage 12b base counts), not from whether Clair3 wrote a record there. The old
# record-based fill reported mixed infections as wild type: on published DRAG1
# data 19/374 cells, 5 with a mutant majority (reanalysis report 4). Rules are in
# bin/_panel_calls.R. The Clair3 records above are still used for k13 discovery,
# csp/msp1 and the recurrent-heterozygous catalogue (stage 17); that catalogue
# never masks panel cells.
#
# `genotype` keeps its meaning, 1 = non-reference majority: the haplotype builder
# below and stage 14's polarity correction both rely on it.
# ---------------------------------------------------------------------------
mixed_min_frac <- as.numeric(Sys.getenv("NANORAVE_MIXED_MIN_FRAC", unset = "0.10"))
base_counts <- nr_read_base_counts(nr_env("NANORAVE_BASE_COUNTS_DIR",
                                          file.path(input_run_dir, "base_counts")))

panel_samples <- nr_match_panel_samples(base_counts$bams, meta_ed)

panel_calls <- nr_panel_calls(base_counts$counts, snp_data_v2, panel_samples,
                              min_depth = min_snp_dp, mixed_min_frac = mixed_min_frac)
panel_calls <- merge(panel_samples, panel_calls, by = c("run", "ont_barcode"))

## Mask (specimen, gene) cells whose amplicon never reached the coverage threshold.
# Stage 14 uses the same amplicon-level callability for its denominators, so a
# marker must not be callable here when its amplicon is not callable there.
cov_file <- Sys.getenv("NANORAVE_COVERAGE_TABLE", unset = "")
if (!(nzchar(cov_file) && file.exists(cov_file))) {
  stop("[stage2] NANORAVE_COVERAGE_TABLE is not set or missing (", cov_file, ").\n",
       "  Without per-specimen callability, low-coverage specimens would be filled\n",
       "  in as WILD TYPE, which deflates every resistance estimate. Refusing to guess.")
}
cov_tbl  <- readr::read_csv(cov_file, show_col_types = FALSE)
cov_cols <- grep("_coverage_above_threshold$", names(cov_tbl), value = TRUE)
amplicon_ok <- cov_tbl %>%
  select(sample_id, all_of(cov_cols)) %>%
  mutate(across(all_of(cov_cols), ~ as.character(.x) %in% c("TRUE", "true", "1", "yes"))) %>%
  pivot_longer(-sample_id, names_to = "gene", values_to = "amplicon_ok") %>%
  mutate(gene = sub("_coverage_above_threshold$", "", gene),
         sample_id = as.character(sample_id)) %>%
  distinct()
panel_calls <- panel_calls %>%
  left_join(amplicon_ok, by = c("sample_id", "gene")) %>%
  mutate(amplicon_ok = dplyr::coalesce(amplicon_ok, TRUE),
         masked      = !amplicon_ok & !is.na(genotype),
         genotype    = ifelse(amplicon_ok, genotype, NA_integer_),
         mixed       = ifelse(amplicon_ok, mixed, NA),
         resistant   = ifelse(amplicon_ok, resistant, NA_integer_),
         call        = ifelse(amplicon_ok, call, "not callable")) %>%
  arrange(run, ont_barcode, snp_id)
message("[stage2] panel calls: ", nrow(panel_calls), " sample x marker cells; ",
        paste(names(table(panel_calls$call)), table(panel_calls$call), sep = "=", collapse = "  "),
        "; ", sum(panel_calls$masked), " masked for amplicon coverage below ",
        min_cov_threshold, "x")
panel_calls$masked <- NULL

# ---------------------------------------------------------------------------
# RUN-LEVEL BACKGROUND / CONTAMINATION CHECK (bin/_run_background.R)
#
# DNA shared by every library of a run is read as each sample's own genotype, so
# each run is checked across its field samples before any per-sample table is
# written. A FAIL run is masked by default (every panel cell NA, call "run failed
# background check", counts kept); --run_background_action report keeps the calls
# and labels them, stop ends the stage after writing the check.
# ---------------------------------------------------------------------------
run_bg_action <- Sys.getenv("NANORAVE_RUN_BACKGROUND_ACTION", unset = "mask")
bg_samples <- panel_samples
bg_samples$role <- nr_control_role(bg_samples$sample_id)
run_bg <- nr_run_background(base_counts$counts, bg_samples,
                            nr_amplicon_windows(file.path(resource_dir, "amplicon_gene_positions.csv")),
                            min_depth = min_snp_dp)
write.csv(run_bg$positions, file = out_run_bg_positions_fn, row.names = FALSE)
write.csv(transform(run_bg$runs, action = ifelse(status == "FAIL", run_bg_action, "")),
          file = out_run_qc_fn, row.names = FALSE)
for (i in seq_len(nrow(run_bg$runs))) {
  rq <- run_bg$runs[i, ]
  msg <- sprintf("[stage2] run background check: %s %s (%d positions assessed, max share %s)%s",
                 rq$run, rq$status, rq$n_positions_assessed, format(rq$max_share),
                 if (nzchar(rq$reasons)) paste0(": ", rq$reasons) else "")
  if (rq$status == "PASS") message(msg) else warning(msg, call. = FALSE, immediate. = TRUE)
}
failed_runs <- run_bg$runs$run[run_bg$runs$status == "FAIL"]
if (length(failed_runs) > 0 && run_bg_action == "stop") {
  stop("[stage2] run(s) failed the run-level background check: ",
       paste(failed_runs, collapse = ", "), ". Their per-sample genotypes are not safe to read. ",
       "See ", basename(out_run_qc_fn), " and ", basename(out_run_bg_positions_fn),
       " in this task's work directory, or rerun with --run_background_action mask|report.")
}
panel_calls <- nr_apply_run_background(panel_calls, run_bg$runs, action = run_bg_action)
if (length(failed_runs) > 0 && run_bg_action == "mask") {
  message("[stage2] masked every panel call of ", paste(failed_runs, collapse = ", "),
          " (run failed background check)")
}

# ---------------------------------------------------------------------------
# kelch13 WHO markers phased on single reads (stage 12c reads, bin/_k13_phasing.R).
# The same rules as the panel: depth threshold, the mixed-call fraction, not in the
# negative control, not a marker most field samples of the run carry. A failing run's
# rows are labelled by run_background, not masked (as for the other k13 tables).
# ---------------------------------------------------------------------------
k13_phase <- nr_k13_read_dir(Sys.getenv("NANORAVE_K13_PHASING_DIR", unset = file.path(input_run_dir, "k13_phasing")))
if (!is.null(k13_phase)) {
  k13_out <- nr_k13_phasing(k13_phase$support, k13_phase$codons, bg_samples, run_bg$runs,
                            min_depth = min_snp_dp, min_frac = mixed_min_frac)
  write.csv(k13_out$support, file = out_k13_support_fn, row.names = FALSE)
  write.csv(k13_out$haplotypes, file = out_k13_haplotypes_fn, row.names = FALSE)
  message("[stage2] kelch13 phasing: ", length(k13_phase$codons), " barcodes; run-background markers: ",
          paste(unique(paste0(k13_out$support$run, ":", k13_out$support$aa_change)[k13_out$support$run_background_marker]),
                collapse = ", "))
}

# Wide table: one row per marker, one column per sample (sample-sheet order of run, barcode).
snp_list <- snp_data_v2 %>% select(snp_id) %>% arrange(snp_id)
keysnps_allsamps_gt <- panel_calls %>%
  select(sample_id, snp_id, genotype) %>%
  pivot_wider(names_from = sample_id, values_from = genotype)
keysnps_allsamps_gt <- left_join(snp_list, keysnps_allsamps_gt, by = "snp_id") %>%
  as.data.frame()
keysnps_allsamps_gt <- keysnps_allsamps_gt[, c("snp_id", panel_samples$sample_id), drop = FALSE]
sample_cols <- setdiff(names(keysnps_allsamps_gt), "snp_id")


############ Check out the drug resistance (minus kelch13) genotype data!
keysnps_allsamps_gt





########### Deal with kelch13, csp and msp1
#thing <- rep(1:1000, each=3)
#write.csv(thing, file="codon_num_blank.csv", row.names=F)

#### Get the k13 variants

colnames(vcf_tbl_all_varinfo2)
col_ord3 <- c("sample_id",
              "collection_site",
              "amplicon_id",
              "snp_id",
              "Gene",
              "Pos",
              "Ref",
              "Alt",
              "Qual",
              "DP",
              "genotype")

# k13
# Only confident hom-alt (genotype==1, class "clonal") k13 variants are eligible to
# flag artemisinin resistance. Heterozygous records are left out, and so are records
# at recurrent-heterozygous positions only when they are intermediate-AF heterozygous
# calls, so a positive control's clonal C580Y is kept (see _call_class.R).
vcf_tbl_all_k13 <- vcf_tbl_all_varinfo2 %>%
  filter(Gene=="k13") %>%
  filter(genotype==1) %>%
  select(all_of(col_ord3)) %>%
  arrange(sample_id, snp_id)

# csp
vcf_tbl_all_csp <- vcf_tbl_all_varinfo2 %>%
  filter(Gene=="csp") %>%
  select(all_of(col_ord3)) %>%
  arrange(sample_id, snp_id)

# msp1
vcf_tbl_all_msp1 <- vcf_tbl_all_varinfo2 %>%
  filter(Gene=="msp1") %>%
  select(all_of(col_ord3)) %>%
  arrange(sample_id, snp_id)


##### Remove variants that are before or after my actual primers - unlikely to be real!!

vcf_tbl_all_k13$Pos <- as.numeric(vcf_tbl_all_k13$Pos)
vcf_tbl_all_csp$Pos <- as.numeric(vcf_tbl_all_csp$Pos)
vcf_tbl_all_msp1$Pos <- as.numeric(vcf_tbl_all_msp1$Pos)

vcf_tbl_all_k13 <- vcf_tbl_all_k13 %>%
  filter((Pos >= 1277) & (Pos <= 2145))

vcf_tbl_all_csp <- vcf_tbl_all_csp %>%
  filter((Pos >= 168) & (Pos <= 1143))  # Actual end in 3D7 is 1143

vcf_tbl_all_msp1 <- vcf_tbl_all_msp1 %>%
  filter((Pos >= 105) & (Pos <= 5099)) # Actual end in 3D7 is 5099




########### kelch13 - special analysis
### Is anything left?? Otherwise, will get errors:
ifelse(nrow(vcf_tbl_all_k13)==0,
       "No kelch13 mutations detected, no need to continue analysis",
       "At least 1 kelch13 mutation - proceed with analysis")

######### Check whether there are multiple kelch mutations affecting the same codon
# script I've written deals with each variant individually, would struggle with 2 SNPs in same codon

## Check whether there are 2 SNPs in same codon across whole dataset
k13_pos_subs <- vcf_tbl_all_k13 %>%
  select(snp_id, Pos) %>%
  rename(pos = Pos)
k13_pos_subs

# Add to the k13 seq data
k13_seq_var <- left_join(k13_annotated, k13_pos_subs, "pos") %>%
  arrange(snp_id) %>%
  drop_na %>%
  distinct(snp_id, .keep_all=TRUE)

temptest <- n_distinct(k13_seq_var$codon_num)

ifelse(temptest==nrow(k13_seq_var),
       "All of the SNPs in this dataset occur in unique codons, so it's fine",
       "Danger! Multiple SNPs within same codon")



###### If there are any kelch13 variants then proceed with this bit
if(nrow(vcf_tbl_all_k13)>0) {
  
  # Create integer for each sample
  vcf_tbl_all_k13 <- vcf_tbl_all_k13 %>%
    mutate(sample_integer = cumsum(!duplicated(sample_id)))
  
  
  k13nmax <- max(vcf_tbl_all_k13$sample_integer)
  
  mylist_k13_samps <- list()
  
  for (q in 1:k13nmax) {
    
    # subset for each sample
    vcf_tbl_k13_q <- vcf_tbl_all_k13 %>% filter(sample_integer==q)
    
    # Create integer for each SNP
    vcf_tbl_k13_q <- vcf_tbl_k13_q %>%
      mutate(snp_integer = cumsum(!duplicated(snp_id)))
    
    # start nested loop for each SNP
    k13nmaxsub <- max(vcf_tbl_k13_q$snp_integer)
    
    mylist_k13_snps <- list()
    
    for (r in 1:k13nmaxsub) {
      
      vcf_tbl_k13_q$Pos <- as.numeric(vcf_tbl_k13_q$Pos)
      vcf_tbl_k13_q$Ref <- as.character(vcf_tbl_k13_q$Ref)
      vcf_tbl_k13_q$Alt <- as.character(vcf_tbl_k13_q$Alt)
      
      ## Define position and nucleotide of each SNP in the loop
      query_pos = vcf_tbl_k13_q[r,'Pos']
      query_alt_nt = vcf_tbl_k13_q[r,'Alt']
      
      ## Extract original codon and mutant codon
      nt_ref <- k13_annotated[query_pos,3]
      nt_codon_pos <- k13_annotated[query_pos,4]
      
      ## Define the ref codon
      ref_codon <- ifelse(nt_codon_pos==1, paste(nt_ref,k13_annotated[query_pos+1,3],k13_annotated[query_pos+2,3],sep=""),
                          ifelse(nt_codon_pos==2, paste(k13_annotated[query_pos-1,3],nt_ref,k13_annotated[query_pos+1,3],sep=""),
                                 ifelse(nt_codon_pos==3, paste(k13_annotated[query_pos-2,3],k13_annotated[query_pos-1,3],nt_ref,sep=""),
                                        paste("Something is wrong")
                                 )
                          )
      )
      ## Define the alt codon
      alt_codon <- ifelse(nt_codon_pos==1, paste(query_alt_nt,k13_annotated[query_pos+1,3],k13_annotated[query_pos+2,3],sep=""),
                          ifelse(nt_codon_pos==2, paste(k13_annotated[query_pos-1,3],query_alt_nt,k13_annotated[query_pos+1,3],sep=""),
                                 ifelse(nt_codon_pos==3, paste(k13_annotated[query_pos-2,3],k13_annotated[query_pos-1,3],query_alt_nt,sep=""),
                                        paste("Something is wrong")
                                 )
                          )
      )
      
      ## Translate codons into amino acids
      ref_codon_translation_info <- genetic_code %>%
        filter(codon==ref_codon) %>%
        rename(ref_codon = codon, ref_aa_letter = aa_letter, ref_aa_code = aa_code, ref_aa_name = aa_name)
      
      alt_codon_translation_info <- genetic_code %>%
        filter(codon==alt_codon) %>%
        rename(alt_codon = codon, alt_aa_letter = aa_letter, alt_aa_code = aa_code, alt_aa_name = aa_name)
      
      ## combine codon info
      aa_change_info <- cbind(ref_codon_translation_info,alt_codon_translation_info)
      
      ## Define mutation type
      aa_change_info$mut_type <-
        ifelse(aa_change_info$ref_aa_letter==aa_change_info$alt_aa_letter, "Synonymous",
               ifelse( ((aa_change_info$ref_aa_letter!=aa_change_info$alt_aa_letter) &
                          (aa_change_info$alt_aa_letter!="Stop")), "Missense",
                       ifelse( ((aa_change_info$ref_aa_letter!=aa_change_info$alt_aa_letter) &
                                  (aa_change_info$alt_aa_letter=="Stop")), "Nonsense",
                               "Something has gone wrong")
               )
        )
      
      ## Define the codon number 
      aa_change_info$codon_count <- ifelse(query_pos %% 3 == 0, query_pos/3, round((query_pos/3)+0.5,0) )
      
      ## Populate other variant fields
      aa_change_info$gene <- "k13"
      aa_change_info$pos <- query_pos
      aa_change_info$ref_nt <- nt_ref
      aa_change_info$alt_nt <- query_alt_nt
      aa_change_info$pos_in_codon <- nt_codon_pos
      
      aa_change_info$snp_id <- paste(aa_change_info$gene, "_", aa_change_info$pos, "_", aa_change_info$ref_nt, aa_change_info$alt_nt, sep="")
      
      aa_change_info$aa_mut <- paste(aa_change_info$ref_aa_letter, aa_change_info$codon_count, aa_change_info$alt_aa_letter, sep="")
      aa_change_info$aa_mut_id <- paste(aa_change_info$gene, "_", aa_change_info$ref_aa_letter, aa_change_info$codon_count, aa_change_info$alt_aa_letter, sep="")
      
      aa_change_info$codon_count <- as.numeric(aa_change_info$codon_count)
      
      ## Is the mutation within the propeller domain/ WHO region to worry about?
      aa_change_info$WHO_ARTR_region <- ifelse(aa_change_info$codon_count >= 349, TRUE, FALSE)
      
      ## Classify against the WHO K13 marker catalogue.
      aa_change_info$k13_marker_classification <- k13_who_catalog$classification[
        match(aa_change_info$aa_mut, k13_who_catalog$aa_change)
      ]
      aa_change_info$k13_marker_classification <- ifelse(
        is.na(aa_change_info$k13_marker_classification),
        "not_listed",
        aa_change_info$k13_marker_classification
      )
      aa_change_info$mut_ARTR_phenotype <- aa_change_info$k13_marker_classification %in%
        c("validated", "candidate_or_associated")
      
      ## Keep track of the sample
      aa_change_info$sample_id <- vcf_tbl_k13_q[1,"sample_id"]
      
      ## Keep track of SNP quality and DP
      aa_change_info$Qual <- vcf_tbl_k13_q[r,"Qual"]
      aa_change_info$DP <- vcf_tbl_k13_q[r,"DP"]
      
      ## Organise the columns
      cols_order <- c("sample_id",
                      "snp_id",
                      "Qual",
                      "DP",
                      "gene",
                      "pos",
                      "ref_nt",
                      "alt_nt",
                      "pos_in_codon",
                      "ref_codon",
                      "alt_codon",
                      "codon_count",
                      "WHO_ARTR_region",
                      "mut_type",
                      "ref_aa_letter",
                      "alt_aa_letter",
                      "ref_aa_code",
                      "alt_aa_code",
	                      "ref_aa_name",
	                      "alt_aa_name",
	                      "aa_mut",
	                      "aa_mut_id",
	                      "k13_marker_classification",
	                      "mut_ARTR_phenotype")
      
      mutation_info <- aa_change_info %>% select(all_of(cols_order))
      
      mylist_k13_snps[[r]] <- mutation_info # Populate the list
      
    }
    
    k13_snps_df <- data.frame(do.call("rbind", mylist_k13_snps)) # Bind the list into a dataframe of SNPs for each sample
    
    mylist_k13_samps[[q]] <- k13_snps_df
    
  }
  
  k13_snps_allsamps_df <- data.frame(do.call("rbind", mylist_k13_samps)) # Bind the list into a df of samples

  k13_snps_allsamps_df

}

# A run can legitimately contain zero kelch13 variants (no ART-R sample, and no
# KH2 control on the flowcell). k13_snps_allsamps_df is only ever created inside
# the block above, but it is consumed unconditionally further down
# (k13_snps_who_artr), which crashed the stage with "object not found". Define an
# empty frame with the expected schema so the no-variant case flows through.
if (!exists("k13_snps_allsamps_df")) {
  k13_snps_allsamps_df <- data.frame(
    sample_id = character(), snp_id = character(), Qual = numeric(), DP = numeric(),
    gene = character(), pos = numeric(), ref_nt = character(), alt_nt = character(),
    pos_in_codon = numeric(), ref_codon = character(), alt_codon = character(),
    codon_count = numeric(), WHO_ARTR_region = logical(), mut_type = character(),
    ref_aa_letter = character(), alt_aa_letter = character(),
    ref_aa_code = character(), alt_aa_code = character(),
    ref_aa_name = character(), alt_aa_name = character(),
    aa_mut = character(), aa_mut_id = character(),
    k13_marker_classification = character(), mut_ARTR_phenotype = logical(),
    stringsAsFactors = FALSE
  )
  message("[stage2] No kelch13 variants in this run - continuing with an empty k13 table.")
}




########################## High level interpretations: data manipulations

####### Check out the data to be used
keysnps_allsamps_gt

####### transposed version
snp_calls <- keysnps_allsamps_gt[2:ncol(keysnps_allsamps_gt)]
var_cols <- c(keysnps_allsamps_gt$snp_id)
snp_calls_t <- snp_calls %>%
  tibble::rownames_to_column() %>%  
  pivot_longer(-rowname) %>% 
  pivot_wider(names_from=rowname, values_from=value) 
names(snp_calls_t) <- c('sample_id', var_cols)


####### Create composite haplotype calls

## dhfr
# Options = IRNI (51I*-59R*-108N*-164I); or NRNI (51N-59R*-108N*-164I) or ICNI (51I*-59C-108N*-164I), or Other
# WT = NCSI
snp_calls_t2 <- within(snp_calls_t, {
  dhfr_haplotype <-
    ifelse( (dhfr_152_AT==1 &
               dhfr_175_TC==1 & 
               dhfr_323_GA==1 &
               dhfr_490_AT==0), "IRNI", 
            ifelse((dhfr_152_AT==0 &
                      dhfr_175_TC==1 & 
                      dhfr_323_GA==1 &
                      dhfr_490_AT==0 ), "NRNI",
                   ifelse((dhfr_152_AT==1 &
                             dhfr_175_TC==0 & 
                             dhfr_323_GA==1 &
                             dhfr_490_AT==0 ), "ICNI",
                          ifelse((dhfr_152_AT==0 &
                                    dhfr_175_TC==0 & 
                                    dhfr_323_GA==1 &
                                    dhfr_490_AT==0 ), "NCNI",
                                 ifelse((dhfr_152_AT==1 &
                                           dhfr_175_TC==1 & 
                                           dhfr_323_GA==0 &
                                           dhfr_490_AT==0 ), "IRSI",
                                        ifelse((dhfr_152_AT==0 &
                                                  dhfr_175_TC==1 & 
                                                  dhfr_323_GA==0 &
                                                  dhfr_490_AT==0 ), "NRSI",
                                               ifelse((dhfr_152_AT==1 &
                                                         dhfr_175_TC==0 & 
                                                         dhfr_323_GA==1 &
                                                         dhfr_490_AT==0 ), "ICRI",
                                                      ifelse((dhfr_152_AT==0 &
                                                                dhfr_175_TC==0 & 
                                                                dhfr_323_GA==1 &
                                                                dhfr_490_AT==0 ), "NCRI",
                                                             ifelse((dhfr_152_AT==0 &
                                                                       dhfr_175_TC==0 & 
                                                                       dhfr_323_GA==0 &
                                                                       dhfr_490_AT==0 ), "NCSI",
                                                                    ifelse((dhfr_152_AT==1 &
                                                                              dhfr_175_TC==1 & 
                                                                              dhfr_323_GA==1 &
                                                                              dhfr_490_AT==1 ), "IRNL", "Other")
                                                             )
                                                      )
                                               )
                                        )
                                 )
                          )
                   )
            )
    )
})

snp_calls_t2 %>% print(n=5, width=Inf)
snp_calls_t2 %>% count(dhfr_haplotype)
snp_calls_t2 %>% filter(dhfr_haplotype=="Other")


## dhps
# Options = AGKAA (436A*, 437G*, 540K, 581A, 613A); or AAKAA (436A*, 437A, 540K, 581A, 613A); or SGKAA (436S, 437G*, 540K, 581A, 613A); or SGEAA (436S, 437G*, 540E*, 581A, 613A)
# WT = SAKAA; 3D7 = SGKAA
#
# ---------------------------------------------------------------------------
# dhps codon 581 (dhps_1742_CG), like every other panel marker, is genotyped from
# read counts (see "PANEL GENOTYPES FROM READ COUNTS" above) and the
# recurrent-heterozygous catalogue does not mask it. The haplotype below therefore uses the observed 581 call.
# A specimen with no call at any of the five codons (below the depth threshold)
# gets NA for that codon and so an NA haplotype; nothing is assumed to be reference.
# (Before the read-count change this codon was masked and taken as 581A for
# haplotype construction only; that substitution is gone.)
# ---------------------------------------------------------------------------
snp_calls_t2 <- within(snp_calls_t2, {
  dhps_haplotype <-
    ifelse( (dhps_1306_TG==1 &
               dhps_1310_GC==0 & 
               dhps_1618_AG==0 &
               dhps_1742_CG==0 &
               dhps_1837_GT==0), "AGKAA", 
            ifelse( (dhps_1306_TG==1 &
                       dhps_1310_GC==1 & 
                       dhps_1618_AG==0 &
                       dhps_1742_CG==0 &
                       dhps_1837_GT==0), "AAKAA",
                    ifelse( (dhps_1306_TG==0 &
                               dhps_1310_GC==0 & 
                               dhps_1618_AG==0 &
                               dhps_1742_CG==0 &
                               dhps_1837_GT==0), "SGKAA", 
                            ifelse( (dhps_1306_TG==0 &
                                       dhps_1310_GC==1 & 
                                       dhps_1618_AG==0 &
                                       dhps_1742_CG==0 &
                                       dhps_1837_GT==0), "SAKAA",
                                    ifelse( (dhps_1306_TG==0 &
                                               dhps_1310_GC==1 & 
                                               dhps_1618_AG==0 &
                                               dhps_1742_CG==0 &
                                               dhps_1837_GT==1), "SAKAS",
                                            ifelse( (dhps_1306_TG==0 &
                                                       dhps_1310_GC==0 & 
                                                       dhps_1618_AG==0 &
                                                       dhps_1742_CG==0 &
                                                       dhps_1837_GT==1), "SGKAS",
                                                    ifelse( (dhps_1306_TG==1 &
                                                               dhps_1310_GC==0 & 
                                                               dhps_1618_AG==0 &
                                                               dhps_1742_CG==0 &
                                                               dhps_1837_GT==1), "AGKAS",
                                                            ifelse( (dhps_1306_TG==1 &
                                                                       dhps_1310_GC==1 & 
                                                                       dhps_1618_AG==0 &
                                                                       dhps_1742_CG==0 &
                                                                       dhps_1837_GT==1), "AAKAS",
                                                                    ifelse( (dhps_1306_TG==0 &
                                                                               dhps_1310_GC==0 & 
                                                                               dhps_1618_AG==0 &
                                                                               dhps_1742_CG==1 &
                                                                               dhps_1837_GT==0), "SGKGA", 
                                                                            ifelse( (dhps_1306_TG==1 &
                                                                                       dhps_1310_GC==0 & 
                                                                                       dhps_1618_AG==0 &
                                                                                       dhps_1742_CG==1 &
                                                                                       dhps_1837_GT==1), "AGKGS",   
                                                                            ifelse( (dhps_1306_TG==0 &
                                                                                       dhps_1310_GC==0 & 
                                                                                       dhps_1618_AG==0 &
                                                                                       dhps_1742_CG==1 &
                                                                                       dhps_1837_GT==1), "SGKGS",
                                                                            ifelse( (dhps_1306_TG==0 &
                                                                                       dhps_1310_GC==0 & 
                                                                                       dhps_1618_AG==1 &
                                                                                       dhps_1742_CG==0 &
                                                                                       dhps_1837_GT==0), "SGEAA", "Other")
                                                                    )
                                                            )
                                                    )
                                            )
                                    )
                            )
                    )
            ))
    ) )
})
snp_calls_t2 %>% print(n=5, width=Inf)
snp_calls_t2 %>% count(dhps_haplotype)
snp_calls_t2 %>% filter(dhps_haplotype=="Other")


## dhfr + dhps
# Options = dhfr-IRNI + dhps-AGKAA (436A*, 437G*, 540K, 581A, 613A); or AAKAA (436A*, 437A, 540K, 581A, 613A); or SGKAA (436S, 437G*, 540K, 581A, 613A)
snp_calls_t2 %>% count(dhfr_haplotype, dhps_haplotype)

# paste0() does NOT propagate NA -- it stringifies it. Left alone, a specimen
# where dhfr was not callable becomes the literal haplotype "dhfr-NA, dhps-SGKAA",
# which then gets counted and plotted as though it were a real genotype. The
# combined haplotype is only defined when BOTH components are.
snp_calls_t2 <- within(snp_calls_t2, {
  dhfr_dhps_haplotype <-
    ifelse(is.na(dhfr_haplotype) | is.na(dhps_haplotype), NA_character_,
           paste0("dhfr-", dhfr_haplotype, ", dhps-", dhps_haplotype))
})

snp_calls_t2 %>% print(n=23, width=Inf)
snp_calls_t2 %>% count(dhfr_dhps_haplotype) %>% arrange(desc(n))


########### GENETIC REPORT CARD

# Artemisinin = ART
# Chloroquine = CQ
# Pyrimethamine = PYR
# Sulfadoxine = SX
# https://www.wwarn.org/sites/default/files/drug-abbreviations.pdf

snp_calls_t3 <- within(snp_calls_t2, {
  
  CQ <- ifelse(crt_227_AC==1,"R",
               ifelse(crt_227_AC==0,"S","Undetermined"))
  
  PYR <- ifelse(dhfr_323_GA==1,"R",
                ifelse(dhfr_323_GA==0,"S","Undetermined"))
  
  SX <- ifelse(dhps_1310_GC==0,"R",
               ifelse(dhps_1310_GC==1,"S","Undetermined"))
  
  SP.Rx <- ifelse( ((dhfr_152_AT==1) & (dhfr_175_TC==1) & (dhfr_323_GA==1)) ,"R",
                   ifelse(((dhfr_152_AT==0) | (dhfr_175_TC==0) | (dhfr_323_GA==0)) ,"S",
                          "Undetermined")
  )
  
  SP.IPTp <- ifelse( ((dhfr_152_AT==1) & (dhfr_175_TC==1) & (dhfr_323_GA==1)) &
                       ((dhps_1310_GC==0) & (dhps_1618_AG==1)) &
                       ((dhfr_490_AT==1) | (dhps_1742_CG==1) | (dhps_1837_GT==1) | (dhps_1837_GA==1)), "R",
                     "S")
})

# Sort out ART-R
# Match controls on the BASE id: pooled cohorts disambiguate repeated control
# sample_ids as e.g. KH2__LUC_DRAG1_IMPAVESRUN23_20250920, so an exact-string
# match would no longer recognise them and the C580Y-carrying control would leak
# into the list of ART-R field samples.
k13_snps_who_artr <- k13_snps_allsamps_df %>%
  filter(mut_ARTR_phenotype %in% TRUE) %>%
  filter(!nr_is_control(sample_id))

k13_resistant_samples <- unique(k13_snps_who_artr$sample_id)
snp_calls_t3$ART <- ifelse(snp_calls_t3$sample_id %in% k13_resistant_samples, "R", "S")

# Run background verdict on every per-sample table. Under "mask" a FAIL run's ART
# call is NA too: its k13 records come from the same shared-DNA libraries.
run_bg_of <- function(ids) run_bg$runs$status[match(panel_samples$run[match(ids, panel_samples$sample_id)],
                                                    run_bg$runs$run)]
snp_calls_t3$run_background <- run_bg_of(snp_calls_t3$sample_id)
if (run_bg_action == "mask") snp_calls_t3$ART[snp_calls_t3$run_background %in% "FAIL"] <- NA
k13_snps_allsamps_df$run_background <- run_bg_of(k13_snps_allsamps_df$sample_id)



# Check it out
snp_calls_t3 %>% print(n=5, width=Inf)


############### create genotype format for csp

### Limit to CTD
vcf_tbl_csp_ctd <- vcf_tbl_all_csp %>%
  filter((Pos >= 816) & (Pos <= 1143))  # end of central repeat region to primer


# Create integer for each group
vcf_tbl_csp_ctd <- vcf_tbl_csp_ctd %>%
  mutate(sample_integer = cumsum(!duplicated(sample_id)))


# loop through each sample integer to make list of genotype calls to add each one as a column to the key SNPs

maxn <- max(vcf_tbl_csp_ctd$sample_integer)

mylist_csp_vars <- list()

for (t in 1:maxn) {
  
  sub <- vcf_tbl_csp_ctd %>%
    filter(sample_integer==t) %>%
    select(c("snp_id", "sample_id", "genotype"))
  
  ncolname <- sub[1,"sample_id"]
  
  colnames(sub) <- c("snp_id","sample_id",ncolname)
  
  sub <- sub %>% select(c("snp_id", ncolname))
  
  mylist_csp_vars[[t]] <- sub
  
}

# (removed a bare `mylist_csp_vars[[3]]` debug print: it hard-indexed the third
# element and crashed with "subscript out of bounds" whenever fewer than three
# samples carried csp variants -- harmless on a full flowcell, fatal on a small
# cohort.)
length(mylist_csp_vars)


## Join everything together
csp_samp_calls <- reduce(mylist_csp_vars, full_join, by = "snp_id")

## replace NA with 0
csp_samp_calls <- csp_samp_calls %>%
  replace(is.na(.), 0) %>%
  arrange(snp_id)

head(csp_samp_calls)



############### csp C-terminal amino-acid changes and haplotypes (codons 272-381)
# From the same read counts as the panel markers, not from the Clair3 records above:
# Clair3 writes no record where the reads are mixed, and "no record" must not read
# as 3D7. Rules in bin/_csp_haplotypes.R.
csp_cds <- nr_read_cds(file.path(resource_dir, "csp_cds_3d7.fasta"))
csp_codons <- nr_csp_codon_calls(base_counts$counts, panel_samples, csp_cds, genetic_code,
                                 min_depth = min_snp_dp, mixed_min_frac = mixed_min_frac)
csp_ok <- amplicon_ok[amplicon_ok$gene == "csp", ]
csp_ok <- setNames(csp_ok$amplicon_ok, csp_ok$sample_id)
csp_haps <- nr_csp_haplotypes(csp_codons, csp_ok)
csp_haps$run_background <- run_bg_of(csp_haps$sample_id)
csp_changes <- nr_csp_changes(csp_codons)
csp_changes$run_background <- run_bg_of(csp_changes$sample_id)
# Frequencies leave out controls and, under "mask", runs that failed the background
# check, as stage 14 does; the sample-row and changes tables keep every sample, labelled.
csp_haps_freq <- csp_haps[!nr_is_control(csp_haps$sample_id) &
                            !(run_bg_action == "mask" & csp_haps$run_background %in% "FAIL"), ]
csp_hap_freq <- nr_csp_haplotype_frequencies(csp_haps_freq)
csp_residue_freq <- nr_csp_residue_frequencies(csp_codons, csp_haps_freq)
message("[stage2] csp C-terminal haplotypes: ", sum(csp_haps$status == "called"), " of ", nrow(csp_haps),
        " samples read completely over codons ", NR_CSP_CTD_FIRST, "-", NR_CSP_CTD_LAST,
        "; ", sum(!csp_changes$in_published_range & !(csp_changes$change %in% "synonymous")),
        " amino-acid change(s) outside residues ", paste(NR_CSP_PUBLISHED_RANGE, collapse = "-"))


############### Save outputs

# Core drug resistance SNP info in various formats
write.csv(vcf_varcount_df4, file=out_variant_info_fn, row.names=FALSE)
write.csv(vcf_tbl_all_varinfo2, file=out_variant_info2_fn, row.names=FALSE)
# Per-sample table, labelled: 1 = the NON-REFERENCE allele is the majority. Where
# the 3D7 reference carries the mutant (ref_is_mutant, e.g. dhps A437G) that means
# SENSITIVE, so the coding column says which way each row reads.
keysnps_labelled <- snp_data_v2 %>%
  select(snp_id, aa_mut_name, ref_is_mutant) %>%
  mutate(coding = ifelse(ref_is_mutant,
                         "1 = non-reference majority = SENSITIVE (3D7 carries the mutant)",
                         "1 = non-reference majority = resistant")) %>%
  right_join(keysnps_allsamps_gt, by = "snp_id") %>%
  arrange(snp_id)
write.csv(keysnps_labelled, file=out_keysnp_allsamp_genotypes_fn, row.names=FALSE)
# Long table with the read counts behind every call.
write.csv(panel_calls, file=out_panel_calls_fn, row.names=FALSE)
write.csv(snp_calls_t3, file=out_keysnp_allsamp_genotypes_samprows_fn, row.names=FALSE)

# kelch13 variant info. Always written - an empty table with headers is a valid
# result ("no k13 variants found") and keeps the output layout consistent, whereas
# a missing file is indistinguishable from a crashed stage.
write.csv(k13_snps_allsamps_df, file=out_k13_calls_info_fn, row.names=FALSE)

# csp nref genotypes
vcf_tbl_all_csp$run_background <- run_bg_of(vcf_tbl_all_csp$sample_id)
write.csv(vcf_tbl_all_csp, file=out_csp_genotypes_long_fn, row.names=FALSE)
write.csv(csp_samp_calls, file=out_csp_genotypes_samps_fn, row.names=FALSE)
# csp C-terminal amino-acid tables. One row per sample in the haplotype table; the
# changes table lists every non-reference codon, synonymous ones included.
write.csv(csp_changes, file=out_csp_aa_changes_fn, row.names=FALSE)
write.csv(csp_haps, file=out_csp_haplotypes_fn, row.names=FALSE)
write.csv(csp_hap_freq, file=out_csp_hap_freq_fn, row.names=FALSE)
write.csv(csp_residue_freq, file=out_csp_residue_freq_fn, row.names=FALSE)

# msp1 nref genotypes. Always written, like the k13 table: a header-only file is the
# honest result for a cohort whose msp1 reaction was not run (zero msp1 reads).
vcf_tbl_all_msp1$run_background <- run_bg_of(vcf_tbl_all_msp1$sample_id)
write.csv(vcf_tbl_all_msp1, file=out_msp1_genotypes_long_fn, row.names=FALSE)
