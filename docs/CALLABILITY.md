# Callability: when a call can be read, per sample and per run

A genotype is only worth reporting when the reads behind it belong to that sample.
This document gives the rules for that at three levels:
- one cell (sample × marker);
- one run;
- the Clair3 records outside the read-count panel.

It also covers what each output means. It makes **no claim about whether any
marker is real**: the checks report cells and runs, never a marker.

## 1. One cell: panel markers called from read counts

Each panel marker is called from the bases the reads carry at the position, as
counted by stage 12b (`bin/_panel_calls.R`). A cell is:

| call | when |
|---|---|
| `not callable` (NA) | depth below `--min_cov`, or the gene's amplicon below `--min_cov` in stage 12 |
| `no majority allele` (NA) | neither REF nor ALT holds at least half of the reads |
| `resistant` / `sensitive` | the majority allele, with polarity applied (dhps A437G: 3D7 carries the mutant) |
| `mixed, ... majority` | as above, plus the mixed flag (`--mixed_min_frac`; see README, *Mixed calls*) |
| `run failed background check` (NA) | the cell's run failed the run-level check below (`--run_background_action mask`) |

An NA is never filled in as wild type. Stage 14 counts a marker's denominator
from the cells that have a call.

## 2. One run: the background / contamination check

### Why

Read counts are honest about the reads, not about where the reads came from.
DNA that reaches every library of a run is read as part of each sample's own
genotype. Contamination, amplicon carry-over or reagent DNA all do this.

Such DNA shows up as the same second allele at a similar share in nearly every
sample. That is enough to:
- move majority calls;
- raise the mixed flag everywhere at once.

No per-sample rule can see it: inside one sample it looks exactly like a mixed
infection. Across samples it does not. Independent infections do not share a
clone ratio, and a real polymorphism, however common, leaves most carriers
clonal. So the check (`bin/_run_background.R`, run in stage 13) looks across
each run's field samples before any per-sample table is written.

### The rule

Each run (`ont_multiplex_group`) is checked on its own. Pooled cohorts don't mix
flowcells.

| step | rule |
|---|---|
| positions | every position inside the amplicon window (`assets/resources/amplicon_gene_positions.csv`) of **crt, dhfr, dhps, mdr1 and k13** |
| eligible barcode | a field sample with depth ≥ `--min_cov` and **≥ 20 reads on each strand** at the position |
| assessed position | at least **5** eligible field barcodes |
| carries the pattern | **both** of the position's two most common bases (summed over the eligible barcodes) hold **≥ 5% of the reads on the forward strand and on the reverse strand** |
| flagged position | **≥ 80%** of the eligible field barcodes carry it |
| run status | `FAIL` if any position is flagged or the negative control is over its cutoff at any assessed position; `NOT_ASSESSABLE` if no position could be assessed; `PASS` otherwise |

Why each part is there:
- **Both strands.** ONT sequencing noise in some sequence contexts sits almost all on one strand. On published DRAG1 data, dhfr C59R carries about 1% of the other base on forward reads and about 14% on reverse reads in every sample. Shared DNA shows on both strands.
- **Both bases.** A contaminant may be the majority base in every sample. Asking that both of the two most common bases are present keeps it visible at any share between 5% and 95%.
- **The amplicon window.** Primer ends carry run-wide mixed bases that are not template.
- **No csp or msp1.** The csp repeat region has strand-balanced intermediate patterns in most samples of a clean run, and msp1 is not amplified.
- **5 barcodes.** Fewer cannot show sharing. Such a run is `NOT_ASSESSABLE`, which is never reported as a pass.

### Controls

Controls are read by name from `assets/resources/control_ids.txt`. `NC` is the
negative control; any other control id is treated as a positive control.
Controls are never field barcodes: they don't count towards the share.

- **Negative control (judged against the run's own depth).**
  - At each assessed position (≥ 5 eligible field samples), the NC's depth (all of the run's NCs summed) is divided by the median depth of the eligible field samples. That is `nc_frac_of_field`.
  - The NC is **over the cutoff** at a position when that fraction is **≥ 5%** and it has **≥ 10 reads** there. Any position over the cutoff **fails the run**, also when no position is flagged. The reason names `gene:pos` and the percentage.
  - The cutoff scales with depth because labs expect a few reads in a negative control. Published NCs hold 5-62 reads, 0.7-3% of a positive sample's depth (Early 2019; Holzschuh 2024; de Cesare 2024), and no published pipeline fails a run on them; Girgis 2023 analysed no NC. A fixed read count is either crossed by a deep run's ordinary cross-talk or misses contamination in a shallow one.
  - The NC's reads of each of the two bases at every reported position are kept as evidence.
  - A run with no NC is reported as such (`no negative control in this run`). That alone does not fail a run, and `nc_over_cutoff` is NA. It is also NA when no position could be assessed.
  - The 5%, the 10 reads and failing the run are fixed choices with no parameter.
  - The reason gives the number of positions over the cutoff and the highest one (`gene:pos`, percentage, reads). Every such position is a row of `*_run_background_check.csv`.
- **Positive control (evidence only).**
  - Its fraction of each base at the reported positions is given.
  - A clean positive control at a flagged position says the chemistry works there, so the shared allele is in the sample libraries.
  - A positive control never clears a run.

### What a failing run does

`--run_background_action` sets it:

| action | effect |
|---|---|
| `mask` (default) | every panel cell of the run gets `genotype`, `resistant` and `mixed` = NA and `call` = `run failed background check`. Read counts are kept. Haplotypes, drug flags and stage 14 frequencies leave the run out, and its ART flag is NA. Other runs of a pooled cohort are unaffected. If every run is masked, stage 14 writes NA frequencies with a warning instead of stopping. |
| `report` | calls are kept and labelled by the `run_background` column. Stage 14 logs a warning naming each such failed run: its calls feed the frequency, haplotype and GRC tables unmasked (those tables have no `run_background` column) |
| `stop` | stage 13 ends with an error naming the run and positions |

These outputs carry a `run_background` column: the panel read calls, the
sample-row haplotype table, the k13 and csp tables, and stage 17's complexity of
infection. k13, csp and complexity rows of a failing run are labelled, not masked.
The wide `*_genotype_calls_samplecols.csv` has no such column: under `mask` its
cells for a failing run are NA, under `report` they are the calls, so read it with
`*_run_qc.csv`. `tests/validate_cohort.py` fails on any `FAIL` run.

### Outputs (`04_resistance/02_genotype_calls/`)

- **`*_run_qc.csv`**: one row per run, with these columns:
  - `status` and `reasons`;
  - `n_field`, `n_positions_assessed`, `n_flagged`, `flagged_positions` and `max_share`, the highest share at any position (how close a passing run came);
  - negative-control columns: `n_negative_controls`, `nc_max_depth`, `nc_max_frac_of_field` (highest fraction at any assessed position) and `nc_over_cutoff`;
  - `n_positive_controls`, and the `action` taken.
- **`*_run_background_check.csv`**: one row per assessed position where at least one barcode carries the pattern or the negative control is over its cutoff. Columns:
  - the two bases;
  - `n_eligible`, `n_carrying`, `share`, `median_minor_frac` and `flagged`;
  - the negative-control depth (`nc_depth`), its reads of each base, `nc_frac_of_field` and `nc_over`;
  - the positive-control depth and fraction.

### How the defaults were set, and the limits

The thresholds were set on published DRAG1 data (Girgis et al. 2023, 22 dried
blood spots, ONT R10.4.1), which has no controls:
- **The clean run.** The highest share at any scanned position is 0.23: real mixtures at mdr1 551.
- **Synthetic contamination.** One base was added to every sample at a known fraction, strand-balanced, with ±15% variation between samples. At 3% the run passes. From about 8% it is flagged at every position where few samples already carry the added base.

For comparison, the default 10% pooled mixed flag already marks about 70% of
samples at 10% shared contamination.

Limits:
- **Shared DNA is only visible where it differs from the samples.** At a position where many samples already carry the contaminant's allele as their majority, those samples look clean. On the published run that is mdr1 551 and dhps 1306, where about 40% do. Such a position cannot reach the 80% share. Another position where the contaminant differs usually can.
- **Contamination below about 5% of the reads is not detected.**
- **csp is not checked.**
- **The calibration is one clean published run plus synthetic contamination**, not a lab dilution series. A run with real index cross-talk, a lab dilution series and negative controls with known content are what would test it further.

## 3. Clair3 records outside the panel: the recurrent-heterozygous catalogue

kelch13 discovery and the nucleotide csp and msp1 tables still come from Clair3 records (the csp amino-acid tables come from read counts). Stage 13 lists
positions where the field samples are called heterozygous in nearly every
sample, at a similar AF, and homozygous in none. The file is still named
`*_artefact_catalogue.csv`; the `is_artefact` column is kept for stage 17.

The criteria are:
- heterozygous in ≥ 90% of calls;
- called in ≥ 40% of field samples;
- mean AF 0.35–0.75 with sd < 0.10;
- at least 5 field samples in the cohort.

The thresholds can be overridden with the `NANORAVE_ARTEFACT_*` environment
variables.

It is used in two places:
- Stage 17 leaves these positions out of its heterozygosity count, so they don't classify every sample as polygenomic.
- At these positions a k13/csp/msp1 record has class `recurrent_het` and genotype NA only when it is a heterozygous call (0/1 or 0|1) at intermediate AF (0.25–0.75), the recurrent pattern itself. Any other record there is called as anywhere else: a clonal hom-alt call (GT 1, AF ≥ 0.8) stays `clonal`, and a low- or high-AF record is `ref` (`bin/_call_class.R`).

It never masks panel markers.

The catalogue records a pattern, not its cause. The same pattern can come from:
- shared DNA across the run, which the run-level check and the negative control address;
- a site-specific assay effect.

To tell these apart, read the evidence below.

## 4. Read-level evidence for one position

`bin/05_call_evidence_audit.sh <gene> <pos> <bam_dir> <control_barcode> [n_field]`
prints, for a clonal control and for field samples:
- depth;
- per-allele MAPQ;
- strand balance.

It separates four things:

| evidence | rules out |
|---|---|
| depth | too few reads |
| per-allele MAPQ and strand balance | mismapping, strand-specific noise |
| a clean clonal control | a basecalling or alignment problem at the site |
| an allele fraction that varies between samples | (or, if it does not vary, points to a second template in every library) |

A fixed fraction in every library, with clean reads and a clean clonal control,
is what shared DNA looks like. Check the run's negative control and
`*_run_qc.csv` before reading those calls per sample.
