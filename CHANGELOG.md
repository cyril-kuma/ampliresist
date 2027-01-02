# Changelog

## Unreleased: a lab SOP for the DRAG1 lab-mixture series (2027-01)

- **A lab SOP for the DRAG1 lab-mixture series.** `docs/sop/DRAG1_lab_mixture_SOP.docx` sets out the mixture set-up, the DRAG1 PCR, barcoding, sequencing, the depth series by subsampling, and the readout bars for testing the 10% mixed-call rule on 3D7 and Dd2 mixtures. It changes no pipeline code or output. The one data change is a `Control_3D7` id in `assets/resources/control_ids.txt`, for the pure 3D7 clonal control; no sample uses it yet.

## Unreleased: a low-depth run with no csp variant finishes (2027-01)

- **Stage 13 no longer stops when no csp C-terminal Clair3 record passes the
  filters.** Such a run stopped with `Error in 1:maxn: result would be too long a
  vector` while building the csp sample-column table. Low depth causes it: at 50x
  on the public DRAG1 blood spots, 4 to 7 records in other genes passed the depth
  filter, but none in the csp C-terminal window. That table is now written with
  its `snp_id` header only, as the kelch13 and msp1 tables already were. The log
  says so, and also says when no record at all passed the filters. Runs with
  records give the same tables as before.

## Unreleased: the public test scales to a cohort, and de Cesare for ama1 (2027-01)

- **All 87 published Navrongo dried blood spots can be checked against the same known
  answer.** `tests/drag1_public/make_cohort_samples.py` builds `samples_dbs87.csv` from
  Girgis et al. 2023 Supplementary Table 6 (flowcell group and barcode) and ENA; the
  four dried-blood-spot test rows are unchanged rows of it. Fetch it with
  `fetch_test_data.py --samples tests/drag1_public/samples_dbs87.csv`; the reads-only
  answer is in `expected_dbs87/` (`check_results.py --expected-dir tests/drag1_public/expected_dbs87 --samples tests/drag1_public/samples_dbs87.csv`;
  it stops if an expected sample is missing from `--samples`, which would skip its Table 2 check).
  The run-level background check then has 22 eligible samples per flowcell.
- **de Cesare et al. 2024 (PRJNA956048) for ama1.** `tests/decesare_public/` fetches the
  four clonal runs and the 3D7+Dd2 and 2-4 clone mock runs; `check_mixtures.py` counts
  ama1 alleles from the reads. The published proportions are not recovered (3D7 reads at
  about 0.3 of its published odds), so the check asserts clonal identity, absent clones,
  detection at 0.2 or more and a rising series, and prints the bias. msp1 is not in
  de Cesare's panel, and GB4 has one private ama1 position, so it cannot be estimated.
  The pipeline has no ama1 caller.

## Unreleased: the negative control is judged against the run's own depth (2027-01)

- **Stage 13 fails a run whose negative control is over a relative cutoff.** At each
  assessed position the NC's depth (the run's NCs summed) is compared with the
  median depth of the eligible field samples. An NC at >= 5% of it and with >= 10
  reads fails the run, even with no flagged position; the reason names `gene:pos`
  and the percentage. This replaces the fixed 10-read "carries the shared allele"
  line and the "NC reaches `--min_cov`" line, which only added reasons and never
  changed a verdict. Published NCs hold 0.7-3% of a positive sample's depth, which
  is background (Early 2019; Holzschuh 2024; de Cesare 2024); Girgis 2023 analysed
  no NC. No new parameter.
- `*_run_background_check.csv` gains `nc_frac_of_field` and `nc_over` and loses
  `nc_carries`; `*_run_qc.csv` gains `nc_max_frac_of_field` and `nc_over_cutoff` and
  loses `nc_carries_shared` and `nc_reaches_min_depth`. `nc_depth`, the per-base NC
  reads and `nc_max_depth` are kept. A run with no NC still reads `no negative
  control in this run`, with the new columns NA.
- `*_run_background_check.csv` also keeps the rows where the NC is over its cutoff, so a run
  failed by its NC alone still lists its failing positions there.

## Unreleased: admixture benchmark for the mixed-call rule (2027-01)

- **`tests/admixture/` adds a computational admixture benchmark** for the 10% pooled
  mixed-call rule: seeded mixtures of single-clone donors from published DRAG1 and lab-line
  reads, called by the pipeline's own `nr_panel_calls` and scored per marker, direction and
  depth, plus a read-level check through the whole pipeline. Method, commands and limits:
  `docs/ADMIXTURE.md`. No pipeline code, parameter or output changes.

## Unreleased: one mixed-call rule (2027-01)

- **`--mixed_rule` is removed, with the strand-resolved rule and its per-strand
  columns.** The 10% pooled rule (`--mixed_min_frac`, default 0.10) is the only
  mixed-call rule, and its outputs are unchanged. The strand rule had failed the
  2026-12-21 mixture validation and no DRAG1 lab-mixture series has been sequenced. Passing
  `--mixed_rule` now warns as an unknown parameter and has no effect.

## Unreleased: csp amino-acid haplotypes (2027-01)

- **Stage 13 translates the csp C-terminal domain (codons 272-381) to amino acids
  and writes a haplotype table**, from the same read counts as the panel markers:
  `*_csp_ctd_haplotypes_samplerows.csv`, `*_csp_ctd_aa_changes_long.csv`,
  `*_csp_ctd_haplotype_frequencies.csv` and `*_csp_ctd_residue_frequencies.csv`.
  A codon with too few reads makes the haplotype `NA`; it is never read as 3D7.
  The existing nucleotide tables are unchanged. New resource
  `assets/resources/csp_cds_3d7.fasta`, and `tests/test_csp_haplotypes.R`.
- `tests/drag1_public/check_results.py` has a csp check: every test sample's
  C-terminal haplotype is read completely and carries no amino-acid change outside
  residues 288-362, the range Girgis et al. 2023 report.

## Unreleased: 14-column sample sheet (2027-01)

- **The documented sample sheet has 14 columns**: the lab's 13-column layout used with
  nano-rave's analysis scripts, plus `sample_material`. The template
  (`assets/samplesheet.template.csv`) and the public test's sheet writer follow it.
  The README's *Sample sheet columns* lists which columns the pipeline reads. No
  pipeline code changed.

## Unreleased: msp1 is reported, and tested on a public venous-blood sample (2027-01)

- **Stage 12 reports msp1 coverage** (`msp1_coverage_median`, `_below_5pcnt`,
  `_below_10pcnt`, `_above_threshold` in `*_coverage_by_run_sample*.csv`, and an msp1
  row in the run summary), with the same `--min_cov` threshold as the other amplicons.
  The block had been commented out since msp1 was not amplified. A cohort without
  msp1 reads reports it below threshold.
- **Stage 13 writes `*_msp1_nref_genotype_calls_long.csv`** beside the csp table. It
  was computed but never written. It is header-only when no sample has msp1 reads.
- **The public test gains a mock msp1 sample:** public run ERR12030029
  (G22B015_V1, a venous-blood sample from Girgis et al. 2023, PRJEB60231), whose reads
  include msp1. The dried blood spots carry none, so the test now expects msp1 above
  threshold in the mock sample only. The venous run's flowcell and barcode are not
  taken from the paper, so it sits on a placeholder run (`MOCK_VEN`, `barcode01`).
  `check_results.py` gains an msp1 check (9 checks), and its Table 2 constraints now
  apply to the dried blood spots only.
- **An amplicon with no reads now reports depth 0 and `above_threshold` FALSE in stage 12**
  (all seven amplicons, per-sample table and run summary). Before, a sample with no reads
  on an amplicon reported NA (and min Inf, max -Inf), so stage 14's `sample_qc` was NA
  for it; it is now PASS or FAIL.
- **`--drug_resistance` now checks before any compute** that `--reference_manifest` lists
  crt, dhfr, dhps, mdr1, k13, csp and msp1. A manifest without msp1 used to finish; it
  now stops at the start instead of at stage 12 (README: the resistance analysis needs the
  full panel).

## Unreleased: kelch13 marker phasing on single reads (2027-01)

- **Stage 12c reads the 23 WHO kelch13 marker codons on every read** and stage 13 writes
  `*_k13_marker_support.csv` and `*_k13_read_haplotypes.csv` to `02_genotype_calls/`.
  One amplicon read spans every marker, so the markers on one molecule are read from the
  read; no new tool. An indel inside a codon makes it uncallable on that read, never
  reference.
- **The panel's rules apply to these tables** (docs/k13_who_framework_note.md): the depth
  threshold, the mixed-call fraction, the negative control, and a marker that most field
  barcodes of a run carry at a similar share is run background and is not phased. Control
  barcodes and the run's `run_background` status are labelled on every row.
- Tests: `tests/test_k13_phasing.py`, `tests/test_k13_phasing.R` (CI), and
  `tests/k13_phasing_public/run_mixture_check.py` on de Cesare 2024 (PRJNA956048).

## Unreleased: public container images (2026-12)

- **The ten `ghcr.io/cyril-kuma/ampliresist-*` images are public**, so `-profile docker`
  needs no local build. On Apple silicon, pull the amd64-only pycoQC and medaka
  images once with `--platform linux/amd64` (README, *Container images*).
- `containers/build_images.sh` annotates the index of multi-platform images with the
  repository URL, for GHCR's package-to-repository link. Single-platform builds get
  no annotation, because BuildKit rejects it when the build has no index.
  `tests/test_build_images.sh` covers both.

## Unreleased: no duplicate outputs (2026-12)

- **`04_resistance/04_summary/` now holds only the two plots.** Its tables were
  copies of stage 12-14 tables with at most a `run_name` column (the cohort name)
  added. Use the originals: `01_coverage_qc/` for the two coverage tables (and the
  former `pivoted/` copy), `03_frequencies/` for the drug-resistance and haplotype
  tables, and `02_genotype_calls/` for the former `processed_genotypes/` tables.
- **`03_variants/<run>/vcf_unzipped/` is no longer published.** It held the same
  records as `vcf/*.vcf.gz`; `gunzip -k` gives the plain files.
- An output directory from an earlier version keeps its old copies; use a new
  `--outdir` for a clean one.

## Unreleased: public end-to-end test (2026-12)

- **Depth is one user setting, default 50x; the `sensitivity_10x` profile is
  removed.** 50x follows the nano-rave developers. Choose a different depth with
  `--min_cov`; there is no separate fixed 10x run. Use a separate `--outdir` for
  each depth so runs do not overwrite each other.

- **`-profile test` now runs on public data**: four published DRAG1 dried blood
  spots (Girgis et al. 2023, ENA PRJEB60231), one from each of the paper's DBS
  flowcells, two of them on barcode03. `tests/drag1_public/fetch_test_data.py`
  fetches the reads (ENA with MD5 and read/base counts, NCBI fallback with counts)
  and the Clair3 `r1041_e82_400bps_sup_g615` model (SHA-256), and writes the run
  sheet and sample sheet. Nothing is committed.
- **Pass/fail against a known answer**: `tests/drag1_public/check_results.py`
  compares the run with a reads-only recount (`derive_expected.py`: its own
  alignment and CIGAR base counting, no pipeline code) and with the paper's Table 2
  zero counts and kelch13. Every expected row says how it was derived.
- **Runbook for a fresh Mac or Linux machine**: `docs/PUBLIC_TEST.md`.
- The previous test profile, on private study data, is now `-profile test_private`.
- `containers/build_images.sh` takes `PLATFORM=<platform>` to build one platform
  (for Linux Docker Engine without emulation).

## Unreleased: run-level background check (2026-12)

### Added

- **Run-level background / contamination check** in stage 13
  (`bin/_run_background.R`, `tests/test_run_background.R`). Each run is checked for
  one allele pattern shared by its field samples: both of the two most common
  bases at >= 5% on each strand in >= 80% of at least 5 eligible field samples,
  anywhere in the crt, dhfr, dhps, mdr1 or k13 amplicon window. A run is `PASS`,
  `FAIL` or `NOT_ASSESSABLE`; the negative control and positive controls are
  reported as evidence. Outputs `*_run_qc.csv` and `*_run_background_check.csv`,
  and a `run_background` column on the per-sample tables. Set on published DRAG1
  data: the clean run peaks at a share of 0.23, synthetic shared contamination is
  flagged from about 8%.
- **`--run_background_action`** (`mask` default, `report`, `stop`): a failing run's
  panel calls become NA with call `run failed background check`.
- `tests/validate_cohort.py` fails on a `FAIL` run, and takes
  `--expect-control-call SAMPLE_ID:AA_MUT` for a control whose expected k13 call is
  known (opt-in: the identity of `PC` is not confirmed). Workbook cells are trimmed.

### Fixed

- **A positive control's clonal k13 C580Y is no longer masked.** The
  recurrent-heterozygous catalogue (formerly "artefact catalogue") masked every
  Clair3 record at a catalogued position, controls included; now only a
  heterozygous call at intermediate AF (0.25-0.75) is NA there, and a clonal hom-alt
  call keeps class `clonal` (`bin/_call_class.R`, `tests/test_call_class.R`).
- **Stage 14 warns when a failed run was not masked** (`--run_background_action
  report`): the warning names the runs, whose calls feed the frequency, haplotype
  and GRC tables unmasked.
- **Stage 14 no longer reports a broken join when every run was masked** by the
  background check; it writes NA frequencies with a warning.

### Changed

- `docs/CALLABILITY.md` is rewritten for any run: per-cell callability, the
  run-level check, the recurrent-heterozygous catalogue and the evidence audit. It
  and the code comments no longer state that any marker is an artefact; the
  Clair3 class `artefact` is now `recurrent_het` (file and column names kept for
  stage 17).

## Unreleased: fix/read-count-genotyping (2026-12)

### Fixed

- **Mixed infections are no longer reported as the reference allele.** Panel
  markers are genotyped from read counts at each position (new stage 12b
  `PANEL_PILEUP`, `bin/_panel_calls.R`) instead of from Clair3 records, which
  are missing or RefCall at many mixed sites. On published DRAG1 data (22 DBS)
  this fixes the 19 of 374 cells the old logic got wrong; see
  `planning/reanalysis/05_fix_report.md` in the project folder.
- **The per-sample table says which way it reads:** a `coding` column (and
  `aa_mut_name`, `ref_is_mutant`) on `*_genotype_calls_samplecols.csv`, plus a
  long table `*_panel_read_calls.csv` with the reads behind every call.

### Fixed (review leftovers)

- **`analysis_date` has a fixed default (`undated`)**, not today's date. A moving
  default changed the inputs of stages 12–15 every day, so `-resume` on a later day
  re-ran them. Pass `--analysis_date YYYYMMDD` to stamp a deliverable.
- **Same flowcell twice aborts again** (`VERIFY_RUNS_DISTINCT`, restored with its
  read-ID fingerprint in `SORT_FASTQS`); the logic lives in `bin/run_fingerprint.sh`
  and `bin/verify_runs_distinct.sh` and is unit-tested. No override flag.
- **One control-ID list**, `assets/resources/control_ids.txt`, read by the R stages
  (`bin/_controls.R`) and `tests/validate_cohort.py`; they had disagreed (stage 14
  knew HB3/Dd2, `_setup.R` did not). Ids are whitespace-trimmed, so `"PC "` is `PC`.
- **`tests/validate_cohort.py` accepts the `PC` control** (also with a trailing
  space), reading the same control list as the R stages. The k13 C580Y check
  stays on `KH2` only: the identity of `PC` is not yet confirmed by the lab.
- **Three wrong marker names in `DR_variant_info_v2.xlsx`:** `dhps_1307_CG` is
  `DHPS_S436C` (TGT is Cys, not Gly); `crt_225_TA` alone is `CRT_N75K`
  (AAT→AAA; N75E needs 223 A>G and 225 T>A); `crt_214`/`crt_215` had their
  `chrom_pos` swapped (display column). `tests/test_marker_table.R` now checks every row.
- **README states the container-image situation**: the `ghcr.io/cyril-kuma/ampliresist-*`
  images are not anonymously pullable, so users must build them
  (`containers/build_images.sh`), use their own registry, or use `-profile conda`.
  (Superseded: the images are public since 2026-12-25, see the top entry.)
- **Clair3 model provenance describes the files Clair3 2.0.6 loads.**
  `assets/references/clair3_models/PROVENANCE.md` and `PROVENANCE.sha256` described
  the Clair3 1.x TensorFlow layout and the removed `hkubal/clair3` image, and their
  download commands fetched TensorFlow archives that preflight rejects. They now
  give the HKU download commands for `pileup.pt` and `full_alignment.pt` of
  `r1041_e82_400bps_sup_v430` and `r1041_e82_400bps_sup_g615`, the SHA-256 of each
  file (re-downloaded and matched on 2026-12-19), what has been checked, and what
  has not. `tests/test_clair3_provenance.sh` checks that the checksum file lists
  exactly the `pileup.pt` and `full_alignment.pt` Clair3 2.x files, with no
  TensorFlow entries.
- **Clair3 messages in `main.nf` are accurate.** The missing-model error no longer
  says the image ships only R9.4.1 models (the 2.0.6 image bundles R10.4.1 models,
  but not v430 or g615) or that the data is v4.3.0. The drug-resistance guard now
  says what still needs Clair3: k13 discovery, csp, msp1 and the artefact catalogue
  (stage 13) and stage 17. Panel markers come from read counts.

### Fixed (continued)

- **No majority allele is NA, not wild type.** A panel cell is genotype 0 only when
  REF holds at least half of the reads, and 1 only when ALT does; otherwise it is
  NA with call `no majority allele`, so the `ref_is_mutant` flip (dhps A437G) can
  never turn a third-base majority into `resistant`.
- **`bin/make_run_samplesheet.sh` accepts a run with no sequencing summary** (empty
  column plus a warning), matching the optional summary in the pipeline. More than
  one summary is still an error.
- **An unmatched barcode stops stage 13.** A barcode with reads but no row in the
  sample sheet used to be dropped with a message; the run now stops and names the
  `run/barcode` (`nr_match_panel_samples`, tested in `tests/test_panel_calls.R`).
- **`-profile sensitivity_10x` no longer overwrites the 50x results:** it writes to
  `results_sensitivity_10x` unless `--outdir` is given.
- **`--min_cov` defaults agree on 50.** The schema, and the R scripts' fallback when
  the pipeline does not pass it, said 10; `nextflow.config` and the README said 50.

### Added

- **`--mixed_rule strand` (optional; default `pooled`, unchanged).** A strand-resolved,
  background-guarded mixed flag for the read-count panel: the minor allele must be
  >= 5% of reads on both strands (>= 20 minor reads) and exceed the run's own
  leave-one-out background at the site by max(3 pp, 1x); the flag is
  TRUE / FALSE / NA (not assessable below 400 reads or 50 per strand), and
  `*_panel_read_calls.csv` gains per-strand columns. With no option set, outputs are
  byte-for-byte those of the 10% pooled rule. **Evidence limit:** the thresholds were
  tuned and checked on the same 22 published DBS and there are no lab mixtures yet,
  so the default stays `pooled` until a lab-mixture series has been sequenced
  (README, "Mixed calls"). Tests for both rules, including the named false-flag and
  missed-minor cells, are in `tests/test_panel_calls.R`.
- `--mixed_min_frac` (default 0.10): flags a panel call as mixed.
- `tests/test_panel_calls.R`.

### Changed

- The artefact rule no longer masks panel cells. Its catalogue is still written,
  for stage 17. The run-level background/contamination check (see the newer
  "run-level background check" section) now covers shared DNA.
- A sample_id on more than one (run, barcode) now stops stage 13 instead of
  being merged silently.

## Unreleased: refactor/drag1-assay (2026-12)

The pipeline is now framed as a tool for **DRAG1 assay data from any Pf-positive
sample**, not one study. It was tested on published DRAG1 data
(Girgis et al. 2023, ENA PRJEB60231, 22 dried blood spots); see the reanalysis
reports for the numbers.

### Removed

- **Stage 18 (publication figures)** and its parameters (`--plot_metadata`,
  `--plot_geo_dir`), `bin/07_build_*` and the module. They were specific to one
  study's metadata. This supersedes the "Roadmap-driven publication figures"
  section below.
- **The diploid `medaka` caller (`--variant_caller medaka`, module 09b).**
  `medaka_variant` is absent from medaka 1.5–1.11, and medaka 2.x, which brought
  it back with different outputs, removed `medaka_haploid_variant`.
- **The mixed container pins** (biocontainers, hkubal, gfanz) and the local
  `drag1-downstream` R image; `assets/runs.metadata_20260715.csv` (absolute
  local paths).
- **Study-specific docs:** `docs/objective3_analysis_policy.md` and
  `docs/objective3_marker_catalog.csv` (one study's policy and QC decisions)
  moved out of the pipeline.

### Added

- **One conda env per tool (`envs/*.yml`, exact pins) and one image per tool**
  built from it (`containers/Dockerfile.tool`, `containers/build_images.sh`;
  linux/arm64 + linux/amd64). Modules use
  `<container_registry>/ampliresist-<tool>:<version>`; `--container_registry`
  allows a mirror. A `conda` profile (Linux only; it stops early on macOS).
- **`--medaka_model`**, required for `medaka_haploid`. Before, medaka silently
  used its built-in default (R9.4.1 in nano-rave's medaka 1.4.4). The model is
  recorded in `versions.yml`; a model file is staged so containers can see it.
- **Preflight checks** before any work: reference FASTAs, Clair3 model files,
  workbook type and existence, duplicate run names. Also a stop when the
  drug-resistance analysis is asked for with a non-Clair3 caller, since stage 13
  reads Clair3's GT/DP/AF.
- `nextflow run . --help` (nf-schema help), `docs/workflow.mmd`/`.png` (step-level
  diagram in nano-rave's style), model and reference provenance with checksums,
  and a bash-3.2-safe `make_run_samplesheet.sh` with tests.

### Changed

- **Renamed to ampliresist** in the Nextflow manifest (`name`, new `homePage`),
  the schema `$id`/title and the `main.nf` header (was `nano-rave-drag1`).
- `docs/k13_who_framework_note.md` is now written for any Pf-positive sample.
- `docs/CALLABILITY.md` carries a correction: the fixed mixture it explains was
  run-wide shared DNA, not an assay property.
- **The sequencing summary is optional.** Without one, pycoQC is skipped for that
  run, which makes archived reads (e.g. from ENA) usable.
- **Tool versions:**

  | Tool | Before | Now |
  |---|---|---|
  | Clair3 | 1.0.10 | 2.0.6 (PyTorch models: `pileup.pt`, `full_alignment.pt`) |
  | minimap2 | 2.24 | 2.31 |
  | samtools | 1.15.1 | 1.25 |
  | bedtools | 2.29.2 | 2.31.1 |
  | htslib (was tabix) | 1.11 | 1.25 |
  | NanoPlot | 1.38.0 | 1.48.0 |
  | medaka | 1.4.4 | 1.11.3 |
  | FreeBayes | 1.3.5 | 1.3.10 |
  | R | 4.4.1 | 4.5.3 |
  | Python | 3.10 | 3.14.10 |

  pycoQC stays at 2.5.2, its last release.
- **Clair3 model check:** it reads the PyTorch files now that every profile runs
  Clair3 2.x. A second model, `r1041_e82_400bps_sup_g615`, is documented for
  Guppy 6.x SUP data.

### Known issues found on this branch

- **Fixed on `fix/read-count-genotyping` (above):** mixed infections reported as
  the reference allele when Clair3 writes no record or a RefCall at a mixed site
  (19 of 374 cells on the published data; `--haploid_precise` is not the cause),
  and the per-sample genotype table coding non-reference rather than resistant
  (dhps A437G: "1" means wild type, because 3D7 carries 437G; the frequency
  tables were correct).
- **Still open: the artefact rule.** It was built on a constant ~65%/35% mixture
  seen across mosquito samples. The reanalysis traced that mixture to a shared
  contaminant on the flowcell, not to an assay property. The rule no longer
  masks panel cells, but it and `docs/CALLABILITY.md` are still to be rewritten
  around a run-level background/contamination check, which does not exist yet.
- **Not yet re-checked: the positive control's genuine k13 C580Y.** The earlier
  reanalysis found it masked by the artefact rule. k13 discovery still reads
  Clair3 records (confident hom-alt only), so whether C580Y now survives has not
  been confirmed.

## Earlier changes on `main` (before `refactor/drag1-assay`)

The two sections below describe the publication-figure work (stage 18) and the
metadata-integration work as they were on `main`; both were removed from the
pipeline afterwards (see "Removed" above).

### Roadmap-driven publication figures

- Replaced the exploratory eight-figure suite with five manuscript figures that follow the project visualization roadmap: geographic haplotype surveillance, multigenic UpSet intersections, ecological resistance abacus, vector/feeding complexity, and adjusted effect-size forest plots.
- Added `--plot_metadata` for `samplesheet_clean_metadata.csv`, kept separate from the run/barcode workbook required by upstream genotyping.
- Publication figures now consume the finalized complexity-of-infection block and export PNG, SVG, PDF and figure-source CSV files.

### Publication-figure consolidation (superseded)

#### Added

- Consolidated the three overlapping publication-figure programs into
  `bin/07_build_publication_figures.py` and added the terminal
  `PUBLICATION_PLOTS` process. Publication SVG/300-dpi PNG figures and their
  source CSVs now publish reproducibly to `<outdir>/05_plots`.
- Added data-supported mutation-landscape, PCoA, marker co-occurrence network,
  bioclimatic-zone forest interval, UpSet, alluvial, and integrated multi-panel
  views while preserving missing genotypes as not callable.
- Added a literature-audit report plus average-linkage clustered mutation
  landscapes, co-occurrence heatmaps, correspondence analysis, vector-species
  mosaics, vector–parasite bipartite graphs, and `pfdhfr` haplotype networks.

### Fixed

- Allowed cohort workbooks to omit the optional `patient_id` and `notes`
  annotation columns; the shared metadata loader now supplies blank values while
  preserving the required `(ont_multiplex_group, ont_barcode)` join contract.
- Made complexity-of-infection parsing multiallelic-aware. Per-call `AF` values
  now use a stable input type, genotypes such as `1/2` are recognized as
  heterozygous, and their minor fraction is calculated from the frequencies of
  the called alleles instead of aborting while combining runs.

### Removed

- Removed the locally added `VERIFY_RUNS_DISTINCT` process and its read-ID
  fingerprinting from `SORT_FASTQS`.
- Removed the associated `allow_duplicate_runs` parameter, `dev` profile,
  workflow warning, publish configuration, schema entry, and documentation.
- Removed the locally added `INTEGRATE_METADATA` process, its optional Objective
  1/2 metadata branch, the `qpcr_metadata` and `host_calls` parameters, and its
  dedicated `07_integrate_metadata.R` script.
- Removed the hard-coded duplicate figure renderers
  `08_build_journal_redesign_figures.py` and
  `09_build_publication_ready_figures.py`.

## v2.3.0 — 2026-07-12

Genotype-call correctness. Three defects that each silently produced a *confident
wrong answer* rather than an error, plus a scope cut.

### Fix — `dhps A437G` was reported inverted

The 3D7 reference **carries** 437G (its dhps genotype is `SGKAA`). The frequency
table nevertheless counted "matches reference" as wild-type, so a locus that is
**100% mutant** was reported as 0% — and it contradicted the pipeline's own
haplotype output, which had the polarity hand-encoded correctly.

Polarity is now **derived** from the codon table (`DR_variant_info_v2.xlsx`:
translate `codon_ref` → if it ≠ `aa_ref`, the reference allele *is* the mutant)
and applied in the reporting layer, `bin/03_resistance_frequencies.R`. It is
deliberately **not** applied to the raw genotype matrix, because the dhps
haplotype builder already depends on the "non-reference" semantics. A
`<run>_marker_polarity.csv` audit file is emitted.

### Fix — `AF` was a character column

`vcfR` returns INFO fields as strings. `mean(AF)` therefore returned `NA`
*silently* while `sd(AF)` worked (it coerces internally), and `AF >= 0.8` was a
**lexicographic** string comparison that happened to give the right answer. All
of `AF`/`DP`/`Qual`/`Pos` are now coerced with `as.numeric()` and asserted.

### New — explicit 3-class call rule and a systematic-artefact catalogue

Four positions were called in nearly every specimen, always heterozygous, always
at AF ≈ 0.5 with almost no variance — including k13 **C580Y**, which is
essentially absent from Africa. 89/94 specimens at AF 0.535 ± 0.046 is not
biology; it is a systematic mapping/basecalling artefact.

Every call is now classified `clonal` | `mixed` | `artefact` | `ref`. The
load-bearing criterion is **`frac_het`** — the fraction of specimens in which a
position is called heterozygous. *P. falciparum* is haploid in the host, so a
mono-clonal infection carrying a variant is `1/1`; any real polymorphism, at any
frequency, produces homozygotes. The separation is absolute: the four artefacts
sit at `frac_het` = **1.000** (het in every specimen, homozygous in none), real
variants at 0.000–0.152. Artefact positions report **NOT CALLABLE** (`NA`), not
wild-type. Catalogue: `<run>_artefact_catalogue.csv`.

Recurrence (≥40% of specimens), the AF window [0.35, 0.75] and SD < 0.10 are
retained as supporting conditions but are **not sufficient alone** — `csp_950`
sits at AF 0.739, inside the window, and is a genuine homozygous variant. Without
the `frac_het` term a real variant at AF ~0.74 present in >40% of specimens would
have been silently masked. All thresholds are env-configurable.

Consequence: `mdr1 Y184F`, `dhps K540N` and `dhps A581G` are now correctly
reported as not callable rather than as confident calls. The SP conclusion is
unaffected — the quintuple/sextuple hinges on **K540E** (codon 1618), a different
position, which is genuinely callable and genuinely 0/413.

### New — read-level callability audit (`bin/05_call_evidence_audit.sh`, `docs/CALLABILITY.md`)

The statistical rule justifies refusing to report a frequency; it does not say
why. The audit produces the read-level evidence, and for `mdr1 Y184F` it excludes
every technical explanation: depth is 5,000–10,000×; **both** alleles are MAPQ 60,
strand-balanced, zero MAPQ-0 reads; and the **clonal control KH2 — a single
genome, which cannot be heterozygous — is 99.3% reference** at the same position,
depth and context. The reads are real. What is not credible is the *invariance*:
~90 of 94 unrelated mosquito infections sit at AF 0.63–0.68, and independent
infections cannot share a clone ratio. The only mechanism consistent with all
four observations is co-amplification of a second template at fixed stoichiometry
in bloodmeal-derived material.

This matters because `Y184F` is a **common** West African mutation, so a spurious
call at 65% would have looked entirely plausible and passed review. Sanger would
not have resolved it — it reads the same mixed trace and cannot distinguish a 65%
co-amplicon from a 65% minor clone.

### New — complexity of infection (`bin/06_complexity_of_infection.R`)

Flags polygenomic infections so multilocus genotypes can be restricted to
mono-infections. **msp1 is unavailable**: it is in the reference manifest and is
aligned against, but carries *zero reads in every specimen* (0/40 bedGraphs with
any coverage) — the amplicon was never generated. So complexity is read from
within-sample heterozygosity across the surviving amplicons instead: *P.
falciparum* is haploid in the host, so a het call means >1 clone.

**135/452 (29.9%) are polygenomic**, mean minor allele fraction 0.357. Excluding
the artefact positions is not optional — they contributed **1,279 spurious het
calls** and would have classified essentially the whole cohort as polyclonal.

### New — Objective 1/2 metadata integration (`bin/07_integrate_metadata.R`)

Joins qPCR parasite density (Obj2) and bloodmeal host (Obj1) to the genotypes,
and runs the **callability-bias test**: dhfr is callable in only 28% of specimens,
and if callability tracked parasite density those frequencies would be computed on
a biased high-parasitaemia subsample.

It does not. `dhfr` callable Cq 29.8 vs uncallable 29.6 (**p = 0.43**); no marker
shows bias (all p > 0.37). Callability is missing-at-random with respect to
density, so the frequencies stand. Low dhfr callability is an **amplicon-efficiency**
problem (mean max depth 168, against mdr1's 10,359), not a specimen-quality one.

Two data-integrity traps are handled explicitly. `specimen_id` is **not unique** —
six ids are reused by genuinely different mosquitoes collected at different sites
in different years (`MOS1071` is both FT027, Bekwai 2024, Pf-negative *and* FT275,
Prang 2025, Pf-positive), so joining on it both fans the table out and attaches the
wrong mosquito's Cq to a genotype. And the two objectives **swap** their column
names (`sample_id`/`sample_code` mean opposite things). The join uses the
concatenated key, and a hard guard aborts if a left join ever adds a row.

### New — `per_call.tsv`

`11b PER_CALL_TABLE` flattens each VCF to one row per (sample, position) with
`GT`, `DP`, `AF` and ref/alt depths, published to `03_variants/<run>/`. The
analysis stages consume a genotype *matrix*; the evidence behind each cell was
previously unauditable.

### Changed — `min_cov` default is 50, not 10

Girgis 2023 (>50×) and Runtuwene 2018 (≥50 reads) converge on 50× independently;
nothing in the curated literature supports 10×. 10× is now the **secondary**
analysis (`-profile sensitivity_10x`), and a conclusion that holds only at 10× is
not a conclusion.

### Removed — CSP population genetics

csp is the RTS,S/R21 vaccine target: a different scientific question. Subworkflow
`06_population_genetics`, modules 17–21, the `csp_*` scripts, and
`containers/Dockerfile.popgen` are deleted, along with `--population_genetics` and
`--csp_*_regions`. (csp remains an amplicon in the panel, so its *coverage* is
still reported as QC.) Recoverable from git history if the question returns.

### Fix — controls collided across flowcells

`Control_KH2`/`NC` are re-sequenced on **every** flowcell, so `sample_id` was not
unique and the six per-gene merges in stage 1 fanned out to 5⁶ = 15,625 rows.
`sample_id` is now disambiguated (`KH2__RUN23`) and both control filters match on
the **base** id — without which the C580Y-carrying control would have leaked into
the field ART-R frequencies.

## v2.2.0 — 2026-07-11

Pooled-cohort analysis and a self-contained test suite.

### Correctness — sample mis-assignment when runs are pooled

The analysis stages keyed samples on **`ont_barcode` alone**:

```r
ont_barcode <- gsub(".*_barcode", "barcode", vcf_filename)   # -> "barcode01"
merge(df, meta, by = "ont_barcode")
```

That is only safe because the metadata was filtered to a single run. `barcode01`
exists on **every** flowcell, so pooling the runs would have silently multiplied
rows and attached the wrong sample to a genotype. The join key is now
**`(ont_multiplex_group, ont_barcode)`**, with the run recovered from the
filename (`nr_run_from_file()` in `bin/_setup.R`).

Related: `merge()` re-sorts by the join key, but `dataFiles` is in `list.files()`
order and is indexed by row position (`dataFiles[-empty_vcfs]`). Those orderings
happened to agree; the order is now restored explicitly and asserted.

### Analyses run over the pooled cohort

`DRUG_RESISTANCE` and the new `POPULATION_GENETICS` now ran **once over every
flowcell in `--input`**, not once per flowcell — allele frequencies are properties of the sample set, so per-flowcell denominators were
wrong. New `--cohort_name` labels the pooled set. Per-flowcell QC (`01_qc/`,
`02_coverage/`, `03_variants/`) is still emitted per run.

### New: self-contained test suite

`assets/test_data/` bundles 2 flowcells × 2 barcodes (subsampled reads, truncated
sequencing summary — the real one is 3 GB), 39 MB total. `-profile test` no longer
depends on the study data, and because it spans **two** runs it exercises the
pooled-cohort path and the (run, barcode) join — a single-run test would have
missed the bug above.

`bin/download_upstream_test_data.py` restores the upstream Sanger fetcher, with a
header stating its scope: it checks the alignment/calling core, but cannot
exercise the resistance stages (R9.4.1 chemistry, no Pf panel, no sample
sheet).

Run samplesheets now accept **relative** paths (resolved against `projectDir`), so
the bundled test data works from any launch directory.

### Marker provenance moved into the pipeline

`docs/provenance/` — the MalariaGEN eLife-2015 k13 table, ART-R interpretation
sheets, `DR_variant_info.xlsx` v1, amplicon/K13 sequence documents, and the
exploratory R precursors. None is read at runtime, but they are the evidence trail
for `assets/resources/`, so they belong with the pipeline rather than in an
archive. (`codon_num_blank.csv` appears in the R code only inside a commented-out
`write.csv()` — it was an output, never an input.)

### Removed

`04_workflow/.retired/` deleted after verifying every v1 process is ported:

| v1 | now |
|---|---|
| `SAMTOOLS_VIEW_SAM_TO_BAM`, `SAMTOOLS_SORT_AND_INDEX` | merged into the piped `MINIMAP2_ALIGN` |
| `GET_CHROM_SIZES_AND_INDEX` | `SAMTOOLS_FAIDX` |
| `NANOPLOT_QC`, `NORMALISE_FASTAS`, `BGZIP_AND_INDEX_VCF` | `NANOPLOT`, `NORMALISE_FASTA`, `BGZIP_TABIX` |
| `*_VARIANT_CALLING` | `CLAIR3` / `MEDAKA` / `MEDAKA_HAPLOID` / `FREEBAYES` |
| `DOWNSTREAM_ANALYSIS` (monolith) | modules 12–15 |

The upstream `Dockerfile` was **not** rewritten — it was an all-in-one dev image
(minimap2 + sniffles + bedtools + samtools + Java + Nextflow) for running the
pipeline inside one container. Obsolete here: every process pulls its own pinned
biocontainer. It also bundled `sniffles`, which nano-rave never calls.

The upstream `nf-test` harness was deleted: it targeted the removed `main.nf`,
tested medaka, and needed test data that was never present. **Adding a proper
nf-test suite is a recommended follow-up.**

### Known gotcha

**Editing anything in `bin/` invalidates the entire `-resume` cache** — Nextflow
fingerprints the `bin/` directory into every task hash. Observed the hard way: an
R-script fix forced a full recompute of 13,165 tasks.

---

## v2.1.0 — 2026-07-11

Structural consolidation. `06_downstream_analysis/` removed; the resistance
analysis became part of the pipeline rather than a separate phase.

- Modules renamed by execution order (`01_sort_fastqs` … `16_dump_versions`;
  alternative callers share slot `09a`–`09d`). `downstream_` prefixes dropped.
- Subworkflows serialised: `01_prepare_reads` … `05_drug_resistance`.
- R stages moved to `bin/`, made executable and self-locating (Nextflow puts
  `bin/` on PATH). Resources flattened into `assets/resources/`; `nanorave_files/`
  → `assets/references/`.
- Fixed `DUMP_VERSIONS` mis-nesting versions from processes whose script contains
  an unindented heredoc (Nextflow strips only the *common* indentation).

## v2.0.0 — 2026-07-11

Full rebuild as a modular Nextflow DSL2 project.

- **Reference bound to its BAM by a meta map.** Previously each process in the
  alignment chain re-emitted the reference on a *separate* channel and the next
  paired it with the BAM **by channel position** — Clair3's `--ref_fn` was bound to
  its BAM only by ordering.
- **A run where every barcode is filtered out now fails** instead of reporting
  SUCCESS having processed zero samples.
- **Stage 2 no longer crashes when a run has no kelch13 variants**
  (`k13_snps_allsamps_df` was built conditionally but consumed unconditionally).
- Multi-run `--input`; Clair3 model as a staged input rather than a Docker
  bind-mount; `minimap2 → view → sort` collapsed into one piped process;
  nf-schema validation; `versions.yml` everywhere; `stub:` blocks throughout.
- Runs under the strict syntax parser — `NXF_SYNTAX_PARSER=v1` no longer needed.
