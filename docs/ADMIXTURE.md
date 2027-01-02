# Computational admixture benchmark for the mixed-call rule

Tests the 10% pooled mixed-call rule (`--mixed_min_frac`, default 0.10; README,
*Mixed calls*) on published reads whose truth is known, everything after sequencing:
base counting, the majority call and the mixed flag. It changes no pipeline output
and no pipeline code; it lives in `tests/admixture/`.

## What it can and cannot show

A mixture is made from two single-clone libraries of the same flowcell in a set share,
so each mixture's truth is known. That lets the rule's false flags (a mixed flag where
one allele is present) and its misses (no flag where a minor allele is present) be
counted, per marker, direction and depth.

It cannot stand in for a laboratory mixture series. It has **no PCR bias between
clones, no chimeras, no low-parasite-density dropout and no allele that no donor
carries**. Only markers for which donors carry different alleles can be scored as
mixtures, and in the blood spots of Girgis et al. that is few: most of the 17 panel
markers are wild type in every donor. A marker no donor pair can score is reported as
having no rows, never as passing.

## Data

`tests/admixture/manifest.csv` lists 314 public runs (`build_manifest.py` regenerates it):

| Study | Runs | What | Flowcell and barcode from |
|---|---|---|---|
| PRJEB60231, Girgis et al. 2023 | 211 | DRAG1 field samples: 88 dried blood spots on flowcells DBS A-D (R10.4.1), 123 venous blood on VB A-F (R10.4) | Supplementary Table 6 |
| PRJNA956048, de Cesare et al. 2024 | 103 | 23 lab-line runs (3D7, Dd2, HB3, GB4, Cambodian lines), 24 lab mixtures, 56 field samples; NOMADS primers | ENA library name: the first three words (`nomads8_flg_mock`, `nomads8_minion_dbs`, `nomads16_minion_mock`, `nomads16_minion_dbs`) name a sequencing group, not a flowcell; the barcode is a label assigned in accession order |

ENA lists 104 runs for PRJNA956048; one has no reads and is left out. The de Cesare
lab mixtures are never donors. The de Cesare reads are on other primers than the
pipeline's panel: where they do not reach the panel positions the depth rule below
excludes them and `donors.tsv` says why.

## Steps and commands

```bash
# 1. Reads, verified by md5 and read/base counts (ENA first, NCBI as the fallback)
tests/admixture/fetch_data.py --dest /data/admixture            # everything, about 17.8 GB (7.7 GB PRJEB60231, 10.1 GB PRJNA956048)
tests/admixture/fetch_data.py --dest /data/admixture --flowcell DBS_A --limit 8   # a small start

# 2. Donor base counts: stage 07's minimap2 command in the pipeline's image, then
#    bin/pileup_base_counts.sh; the image and arguments are read from the pipeline's files
tests/admixture/donor_counts.py --data /data/admixture --out /data/admixture_counts

# 3. Single-clone donors
Rscript tests/admixture/select_donors.R --counts /data/admixture_counts --out donors.tsv

# 4-6. Seeded mixtures, the pipeline's nr_panel_calls, scores with 95% intervals
#    blood spots and venous blood are scored apart (their noise differs); de Cesare's runs are not donors
Rscript tests/admixture/mix_score.R --counts /data/admixture_counts --donors donors.tsv \
    --flowcell DBS_A,DBS_B,DBS_C,DBS_D --out scores_dbs/
Rscript tests/admixture/mix_score.R --counts /data/admixture_counts --donors donors.tsv \
    --flowcell VB_A,VB_B,VB_C,VB_D,VB_E,VB_F --out scores_vb/

# 7. Read-level check through the whole pipeline
tests/admixture/make_synthetic_flowcells.py --data /data/admixture --donors donors.tsv --out /data/mix
tests/admixture/donor_counts.py --fastq-dir /data/mix/parts_a --out /data/mix_counts_a
tests/admixture/donor_counts.py --fastq-dir /data/mix/parts_b --out /data/mix_counts_b
nextflow run . -profile test,docker --input /data/mix/runs.csv --samplesheet /data/mix/samplesheet.xlsx \
    --outdir results_admixture --cohort_name admixture_readlevel
Rscript tests/admixture/check_readlevel.R --synthetic /data/mix \
    --counts-a /data/mix_counts_a --counts-b /data/mix_counts_b --outdir results_admixture
```

The Clair3 model the last pipeline run needs is fetched as in `docs/PUBLIC_TEST.md`.

### Donor rule (step 3)

A run is a **single-clone donor** when both hold:

1. at least 1,000 reads (both strands, four bases) at every one of the 17 panel positions;
2. no base other than the majority base has 2% or more of the reads **on both strands**
   at any position of the crt, dhfr, dhps, mdr1 and k13 amplicon windows
   (`assets/resources/amplicon_gene_positions.csv`). Positions with fewer than 100
   reads on a strand are not assessed.

Requiring both strands keeps strand-specific noise (a base at 1-14% on one strand only) from failing a donor.
de Cesare's lab lines
are single clones by label: they skip rule 2 and still need rule 1. Lab mixtures are never
donors. `donors.tsv` gives every run's verdict and the reason.

**A deviation the data forced.** Read literally, rule 2 excludes every blood spot: a few dhfr
positions (27, 133, 175 and 317: homopolymer and GC context) carry a second base of 2% or more
on both strands in every run of R10.4.1 flowcell DBS A (eight of eight runs checked), and nothing
about the clone shows there. So a position that meets the condition in at least half (default
`--systematic_share 0.5`) of the runs of a flowcell, when at least five runs were assessed
(`--systematic_min_runs`), is treated as **platform noise** and ignored by rule 2 for that
flowcell; `select_donors.R` prints the positions it ignored. With fewer than five runs nothing is
ignored, so a small fetch yields few donors. The positions ignored on DBS A include **dhfr 175, the DHFR C59R panel position**: its second
bases (G at 6.0-7.9% forward and 3.2-3.4% reverse, T at 1.1-1.4% forward and 11.8-15.5% reverse,
ranges over the eight runs) are present in all of them, so a donor is **not screened for a real C59R minor clone** here beyond the pipeline's
own under-10% pooled call. A polymorphic position that is mixed in half of a flowcell's runs
would be ignored too, which is a limit (below). On eight DBS A runs the default
yields one donor and `--systematic_share 0.25` five; the proof of this change used 0.25 on those
eight runs because it had no more. At 0.25 nine positions are ignored on DBS A, and four are
panel positions: dhfr 152 (DHFR N51I), dhfr 175 (DHFR C59R), dhps 1306 (DHPS S436A) and mdr1 551
(MDR1 Y184F). Donors are unscreened for a real minor clone at any panel position that
`select_donors.R` prints as ignored. Whether the full flowcells give enough donors is a finding of
the run on the published data, not assumed here.

### Mixtures (steps 4-6)

For each ordered pair of donors from the **same flowcell** (A major, B minor; de Cesare runs are not mixed by this benchmark), each marker and
each of minor share 0, 1, 2, 3, 5, 7.5, 10, 15, 20, 30, 50%, depth 50, 100, 250, 500, 1,000,
2,000, 5,000, and 20 draws: the number of minor reads is binomial (depth, share); each minor
read takes a base and strand from B's counts at the marker, each other read from A's. The
calls are `nr_panel_calls` from `bin/_panel_calls.R` itself, with the pipeline's `min_cov` and
`mixed_min_frac` read from `nextflow.config`. A later mixed-call rule plugs in by changing
that file; nothing in the benchmark re-implements a call. Each pair's draws are seeded from
`--seed` and the pair's name, so the tables do not depend on the order or number of pairs.

At a marker the truth is a mixture only where the two donors' majority alleles differ and the
share is above 0. Direction is named by what the minor donor carries: `resistant_minor` (a
resistant minor in a sensitive background) or `sensitive_minor`. Otherwise (same allele, or
share 0) it is one allele, and any mixed flag is a false flag: `direction` is `none` where the donors carry the same allele, and a share-0 row of a discordant pair keeps its direction with `kind = false_flag`. A donor
that is itself flagged mixed, or without a majority allele, at a marker is not used there.

`scores.tsv` has one row per marker (and `ALL`, pooling the markers), direction, set share
and depth:

| Column | Meaning |
|---|---|
| `kind` | `false_flag` (truth is one allele) or `detection` (truth is a mixture) |
| `flag_rate` | share of scored draws called mixed: the false-flag rate or the detection rate |
| `majority_accuracy` | share of draws whose resistant/sensitive call is the true majority (share below 50%, or one allele) |
| `observed_minor` | mean fraction of reads carrying B's allele, against `set_share` |
| `*_lo`, `*_hi` | 95% percentile interval, resampling donors with replacement (500 replicates); a pair weighs the product of its donors' multiplicities |
| `not_scored` | share of draws that were not callable or had no majority allele |

### Read-level check (step 7)

Counts are not reads. About 24 mixtures per synthetic flowcell are written as FASTQ barcodes
(`n_a` reads of donor A plus `n_b` of donor B, every barcode a different donor pair, 8,000 or
16,000 reads) and run through the whole pipeline. `check_readlevel.R` passes only when, in
every barcode x marker cell, the pipeline's depth, reference and alternate counts and call
equal the count-level prediction (the base counts of the two halves, counted by stage 07's
command, added and called by `nr_panel_calls`), and the run-level background check (stage 13)
reads PASS on every synthetic flowcell. A cell masked as not callable because its amplicon is
under `--min_cov` is allowed only where the pipeline's coverage table says so.

## Tests

`python3 tests/admixture/test_admixture.py` (manifest, settings read from the pipeline, plan of
the synthetic flowcells) and `Rscript tests/test_admixture.R` (the donor rule, mixing, scoring
and the interval, on real base-count rows in `tests/admixture/fixtures/`) need no download and
run in CI. The fixture holds per-strand rows of published blood spots, counted with the commands
above; its provenance is in `tests/admixture/fixtures/README.md`.

## Limits

- Counts come from one aligner and the pipeline's own stages: this benchmark tests the calling
  rule, not minimap2.
- Draws at a position are independent; reads are not linked across positions, so it says nothing
  about phasing.
- Donors from the same flowcell share library preparation but not a parasite clone: a pair is two
  infections, not a lab-made mixture of one sample.
- Donors are screened at the strand-noise level only: a minor clone below 2% on either strand
  can still be in a donor, and the systematic-position rule can hide a polymorphic position.
- Thin numbers: the carrier markers are few, so intervals over donors are wide; read them
  before the rates.
- The results of the published data, with bars set before reading it, are in the README's Mixed calls section, Where the label is unreliable.
