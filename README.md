# ampliresist

Variant calling and *Plasmodium falciparum* drug-resistance genotyping for
**DRAG1 amplicon assay** data sequenced on Oxford Nanopore. It works on any
Pf-positive sample: blood, dried blood spots, mosquitoes. **One pipeline, one
command**, from the flowcell output to the resistance-allele frequencies.

DRAG1 is the multiplex PCR of Girgis et al. 2023 (*Nat Microbiol* 8:2365):
crt, dhfr, dhps, mdr1, kelch13 and csp, with msp1 as a separate reaction.
The pipeline is adapted from [sanger-pathogens/nano-rave](https://github.com/sanger-pathogens/nano-rave)
(© 2022, 2023 Genome Research Ltd.), which was itself adapted from
[nf-core/nanoseq](https://github.com/nf-core/nanoseq). This version adds
the pooled drug-resistance analysis (steps 12–17).

## Overview

Steps 1–11 follow nano-rave: read QC, alignment to each amplicon, coverage and
variant calling. Steps 12–17 are the drug-resistance analysis.
Yellow = input, blue = step, green = output. `docs/workflow.png` is the same diagram as an image.

```mermaid
flowchart TD
    accTitle: ampliresist workflow
    accDescr: Steps 1 to 17 (with 01b) from the run samplesheet and reference manifest through read QC, alignment, variant calling and the pooled drug-resistance analysis

    runs[runs.csv<br/>fastq_pass/barcode* + optional summary]:::input
    refs[reference manifest<br/>7 amplicons]:::input
    sheet[sample sheet .xlsx<br/>+ assets/resources]:::input
    model[Clair3 model<br/>or medaka model]:::input

    runs --> S01[01 SORT_FASTQS<br/>merge per barcode, drop small barcodes]:::proc
    runs -. summary given .-> S03[03 PYCOQC]:::proc
    S01 -->|run fingerprints| S01b[01b VERIFY_RUNS_DISTINCT<br/>abort if a flowcell is supplied twice]:::proc
    S01 --> S02[02 NANOPLOT]:::proc
    S02 --> qc[(01_qc)]:::out
    S03 --> qc

    refs --> S04[04 NORMALISE_FASTA]:::proc --> S05[05 SAMTOOLS_FAIDX]:::proc --> S06[06 MINIMAP2_INDEX]:::proc

    S01 --> S07[07 MINIMAP2_ALIGN<br/>each barcode x each amplicon]:::proc
    S06 --> S07
    S07 --> S08[08 BEDTOOLS_GENOMECOV]:::proc --> cov[(02_coverage<br/>bedGraph)]:::out

    S07 --> S09a[09a CLAIR3<br/>default]:::proc
    S01 --> S09c[09c MEDAKA_HAPLOID]:::proc
    S06 --> S09c
    S07 --> S09d[09d FREEBAYES]:::proc
    model --> S09a
    model --> S09c
    S09a --> S10[10 BGZIP_TABIX]:::proc
    S09c --> S10
    S09d --> S10
    S10 --> S11[11 GUNZIP_VCF]:::proc --> S11b[11b PER_CALL_TABLE]:::proc
    S10 --> vcf[(03_variants<br/>VCF)]:::out

    subgraph DR ["Drug resistance, pooled"]
        S12b[12b PANEL_PILEUP<br/>base counts per BAM]:::proc --> S13
        S12c[12c K13_PHASING<br/>kelch13 codons per read]:::proc --> S13
        S12[12 AMPLICON_COVERAGE]:::proc --> S13[13 GENOTYPE_CALLS<br/>panel calls from read counts]:::proc --> S14[14 RESISTANCE_FREQUENCIES]:::proc --> S15[15 SUMMARY_TABLES]:::proc
        S13 --> S17[17 COMPLEXITY_OF_INFECTION]:::proc
        S12 --> S14
        S12 --> S15
        S13 --> S15
    end
    S08 --> S12
    S11 --> S13
    S07 --> S12b
    S07 --> S12c
    S11b --> S17
    sheet --> S12
    sheet --> S13
    S15 --> res[(04_resistance)]:::out
    S17 --> res
    res -.->|versions from every step| S16[16 DUMP_VERSIONS]:::proc --> info[(pipeline_info)]:::out

    classDef input fill:#FFD966,stroke:#7F6000,color:#000
    classDef proc fill:#3C78D8,stroke:#1C4587,color:#fff
    classDef out fill:#6AA84F,stroke:#274E13,color:#fff
```

The drug-resistance steps produce amplicon coverage (12), base counts at every
amplicon position (12b), kelch13 marker codons read on each read (12c), genotype calls (13, which also phases the kelch13 markers), resistance frequencies (14),
summary plots (15) and conservative complexity-of-infection classifications (17).

**Panel markers are genotyped from read counts**, not from variant-caller records:
the majority allele at the position is the call, a call is flagged *mixed* when
the second base has at least `--mixed_min_frac` of the reads ([Mixed calls](#mixed-calls)), and a cell below
`--min_cov` (or whose amplicon is below it) is NA, never wild type. A position
where neither REF nor ALT holds at least half of the reads is also NA
(`no majority allele`), so a third base or noise can never read as wild type.
Stage 13 still reads Clair3's VCFs for kelch13 discovery beyond the panel and for
the nucleotide csp and msp1 tables (the csp amino-acid tables come from read counts); medaka haploid and FreeBayes give VCFs only.

Alignment is the fan-out point: every retained barcode is aligned independently
to each of the seven reference amplicons.

The drug-resistance analysis runs over the pooled cohort, not per flowcell.
Allele frequencies are properties of the *sample set*, so splitting them per
flowcell would compute the wrong denominators. Per-flowcell QC (`01_qc/`,
`02_coverage/`, `03_variants/`) is still emitted per run.

## What you need to supply

Production runs require cohort-specific sequencing data and metadata:

| Input | Requirement | How to supply |
|---|---|---|
| Sequencing runs | one ONT flowcell directory per run, containing `fastq_pass/barcode*/`; the sequencing summary is optional (run QC only) | generate `runs.csv` with `bin/make_run_samplesheet.sh`, or write it by hand |
| Sample sheet (`.xlsx`) | one metadata row per `(ont_multiplex_group, ont_barcode)`; **not** in the repository (study data) | build from `assets/samplesheet.template.csv`; pass with `--samplesheet` (default `assets/samplesheet.xlsx`) |
| Clair3 model | must match the basecaller chemistry; **not** in the repository (large binaries) | download per `assets/references/clair3_models/PROVENANCE.md` into `assets/references/clair3_models/`, or pass `--clair3_model` |

The reference amplicon FASTAs (`assets/references/`) and the marker resources
(`assets/resources/`) **are** included — the pipeline needs them to run.

`run_name` in `--input` must match `ont_multiplex_group` in the sample sheet.
Every barcode that has reads must have a row in the sample sheet: otherwise stage 13
stops and names the missing `run/barcode`.

## Quick start

```bash
# from the repository root
nextflow run . --help                      # every parameter, grouped

# 1. wiring check (no data needed beyond a runs.csv). The first -profile docker run
#    downloads the public per-tool images; once they are present it takes seconds.
#    On Apple silicon see "Container images"
nextflow run . -profile docker -stub-run --input runs.csv --samplesheet samplesheet.xlsx

# 2. build the run samplesheet by scanning a data directory
bin/make_run_samplesheet.sh /path/to/data > runs.csv

# 3. full run: all flowcells, one command
nextflow run . -profile docker --input runs.csv --samplesheet samplesheet.xlsx \
    --outdir results -resume
```

`--input` and a sample sheet are required. References and analysis resources ship
in `assets/`; the Clair3 model must be downloaded once (see above).

## Software profiles

| Profile | Where | Notes |
|---|---|---|
| `docker` | any OS with Docker | recommended on a Mac |
| `singularity` | HPC | same images as `docker` |
| `conda` | Linux only | one env per tool from `envs/*.yml` (exact pins); stops early on macOS, because clair3, medaka and pycoQC have no macOS builds |

Clair3 2.0.6 (the image and the `conda` env) needs the PyTorch model files (`pileup.pt`,
`full_alignment.pt`) in the `--clair3_model` directory; see
`assets/references/clair3_models/PROVENANCE.md`.

## Inputs

**`--input`** — one row per flowcell. Any number of runs; they are pooled into one
cohort for the analyses.

```csv
run_name,sequencing_dir,sequencing_summary
RUN01_20250920,/data/RUN01_20250920/20250920_1723_X1_FAZ00001_abc123,/data/RUN01_20250920/20250920_1723_X1_FAZ00001_abc123/sequencing_summary_FAZ00001_abc123.txt
RUN02_ENA,/data/RUN02_ENA,
```

`sequencing_summary` only feeds run-level QC (pycoQC). Leave it empty when a run
has none, for example reads downloaded from ENA laid out as
`fastq_pass/barcodeNN/`: pycoQC is then skipped for that run and everything else
runs as normal.

> `run_name` **must** match `ont_multiplex_group` in `assets/samplesheet.xlsx`.
> Any run missing from the workbook aborts the analysis rather than being silently
> dropped.
>
> Samples are keyed on **(run, barcode)**, not barcode alone — `barcode01` exists
> on every flowcell, so a barcode-only join would mis-assign samples once the runs
> are pooled.

The resistance analysis needs the **full amplicon panel** (crt, dhfr, dhps, mdr1,
k13, csp, msp1). A cut-down `--reference_manifest` is fine for variant calling
only (`--drug_resistance false`).

### Sample sheet columns

The workbook has one tab, named by `--multiplex_sheet` (default `samplesheet`), with
one row per `(ont_multiplex_group, ont_barcode)`. Its 14 columns, in the order of
`assets/samplesheet.template.csv`, are the lab's 13-column sheet used with nano-rave's
analysis scripts, plus `sample_material`. The pipeline reads only the columns below:

| Column | Use |
|---|---|
| `ont_multiplex_group`, `ont_barcode`, `sample_id` | required. `ont_multiplex_group` joins to `run_name` in `--input`; `ont_barcode` joins to the reads, and every barcode with reads needs a row; `sample_id` names the sample. |
| `ont_seq_date`, `collection_site` | must exist as columns; may be blank. They only label tables. |
| `patient_id`, `notes` | optional; filled blank when absent. |
| `sample_material` | not read; kept for the record. Girgis et al. 2023 ran msp1 only on venous blood, so zero msp1 coverage is expected for a dried blood spot and a failure for venous blood. |
| `Sequencing_type`, `Assay`, `collection_region`, `ont_flowcell_no`, `status`, `project` | not read; ignored. |

Controls are matched by `sample_id`. The negative control is `NC`, one per flowcell.
Positive controls use an id listed in `assets/resources/control_ids.txt`.

## Mixed calls

The **majority call** (ALT reads / A+C+G+T at least 0.5 means non-reference) never
depends on the mixed flag; the flag only labels a call `mixed, resistant majority` /
`mixed, sensitive majority`. It reaches `*_panel_read_calls.csv` only; the frequency
tables use the majority call.

A cell is mixed when the second most common base, summed over both strands, is at
least `--mixed_min_frac` (default 0.10, i.e. 10%) of the reads. This is the only
mixed-call rule.

**Evidence limits.** On the 22 published DBS (ONT R10.4.1) the 10% pooled line is
only 1.1-1.3x the recurrent reverse-strand context noise at dhfr C59R, dhps S436A and
dhps S436F, so it can flag a noisy cell (S436A, 10.3%) and it misses
strand-balanced ~5% minors (dhps A437G 5.2%, dhfr S108N 5.8%). No DRAG1 lab-mixture series
has been sequenced, so the rule's sensitivity has not been measured on DRAG1 lab mixtures. A strand-resolved alternative was tried and removed (see the changelog).
The rule does not detect run-level contamination (a shared allele moves the majority
call itself; the [run-level background check](#run-level-background-check) does),
it does not cover kelch13 (outside the read-count panel), and replicate PCRs,
not this rule, address low-template loss of a minor allele.

### Where the label is unreliable

The maps below come from the admixture benchmark (`docs/ADMIXTURE.md`): seeded mixtures of
single-clone donors from published reads, called by the pipeline's own panel code at 50 to
5,000 reads per cell. Each cell is checked against three bars, fixed before any data were read:

- **FF, false flags:** a single clone labelled mixed. The bar is met when the point estimate is
  at most 1% and the donor-resampled 95% upper bound is at most 2%.
- **det, detection:** a 15% minor clone labelled mixed in at least 95% of mixtures. Tested only
  where donor pairs differ at the marker.
- **share, observed share:** the observed minor share within 2 percentage points of the set
  share, at 10%, 15% and 20%.

A cell with no code meets every bar that can be tested there. A cell with a code misses that
bar, and keeps its mixed label: the code tells a reader that the label is unreliable at that
marker and depth, and no call changes. A marker marked *false flags only* has no donor pair
that differs at it, so its detection and share cannot be tested.

**Blood spots (DBS A-D, ONT R10.4.1):** 11 donors, 30 donor pairs


| marker | 50 | 100 | 250 | 500 | 1000 | 2000 | 5000 | bars tested |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| CRT\_K76T | ok | ok | ok | ok | ok | ok | ok | false flags only |
| DHFR\_N51I | det+share | share | share | share | share | share | share | false flags, detection, share |
| DHFR\_C59R | FF+det+share | FF+det+share | FF+det+share | FF+share | FF+share | share | share | false flags, detection, share |
| DHFR\_S108N | det | ok | ok | ok | ok | ok | ok | false flags, detection, share |
| DHFR\_S108T | ok | ok | ok | ok | ok | ok | ok | false flags only |
| DHFR\_I164L | ok | ok | ok | ok | ok | ok | ok | false flags only |
| DHFR\_I164M | ok | ok | ok | ok | ok | ok | ok | false flags only |
| DHPS\_S436A | FF+det+share | FF+det+share | FF+share | FF+share | FF+share | FF+share | share | false flags, detection, share |
| DHPS\_S436F | FF | FF | FF | FF | ok | ok | ok | false flags only |
| DHPS\_A437G | ok | ok | ok | ok | ok | ok | ok | false flags only |
| DHPS\_K540E | ok | ok | ok | ok | ok | ok | ok | false flags only |
| DHPS\_K540N | ok | ok | ok | ok | ok | ok | ok | false flags only |
| DHPS\_A581G | ok | ok | ok | ok | ok | ok | ok | false flags only |
| DHPS\_A613T | ok | ok | ok | ok | ok | ok | ok | false flags only |
| DHPS\_A613S | ok | ok | ok | ok | ok | ok | ok | false flags only |
| MDR1\_N86Y | det | det | ok | ok | ok | ok | ok | false flags, detection, share |
| MDR1\_Y184F | det | det | ok | ok | ok | ok | ok | false flags, detection, share |

**Venous blood (VB A-F, R10.4):** 16 donors, 62 donor pairs


| marker | 50 | 100 | 250 | 500 | 1000 | 2000 | 5000 | bars tested |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| CRT\_K76T | FF | FF | FF | FF | ok | ok | ok | false flags only |
| DHFR\_N51I | FF | FF | ok | ok | ok | ok | ok | false flags only |
| DHFR\_C59R | FF | FF | FF | FF | FF | FF | ok | false flags only |
| DHFR\_S108N | ok | ok | ok | ok | ok | ok | ok | false flags only |
| DHFR\_S108T | not scored | not scored | not scored | not scored | not scored | not scored | not scored | no donor rows |
| DHFR\_I164L | FF | ok | ok | ok | ok | ok | ok | false flags only |
| DHFR\_I164M | ok | ok | ok | ok | ok | ok | ok | false flags only |
| DHPS\_S436A | FF+det+share | FF+det+share | FF+share | FF+share | FF+share | FF+share | FF+share | false flags, detection, share |
| DHPS\_S436F | FF | FF | ok | ok | ok | ok | ok | false flags only |
| DHPS\_A437G | ok | ok | ok | ok | ok | ok | ok | false flags only |
| DHPS\_K540E | ok | ok | ok | ok | ok | ok | ok | false flags only |
| DHPS\_K540N | FF | FF | FF | ok | ok | ok | ok | false flags only |
| DHPS\_A581G | FF | FF | FF | ok | ok | ok | ok | false flags only |
| DHPS\_A613T | ok | ok | ok | ok | ok | ok | ok | false flags only |
| DHPS\_A613S | ok | ok | ok | ok | ok | ok | ok | false flags only |
| MDR1\_N86Y | ok | ok | ok | ok | ok | ok | ok | false flags only |
| MDR1\_Y184F | FF+det | FF | ok | ok | ok | ok | ok | false flags, detection, share |

Caveats:

- **Few donors.** Each map rests on 11 or 16 donors, so a cell can move a lot with one donor
  pair. Read it as a first measurement, not as a reference range.
- **Lower bounds.** At noisy markers (dhfr C59R and dhps S436A and S436F most of all) the
  false-flag rates may be lower bounds, because the benchmark skips donors already labelled
  mixed at that marker.
- **No per-marker donor screen.** Every donor pair is used. The donor rule
  (`docs/ADMIXTURE.md`, Donor rule) checks every amplicon position, panel markers included, for
  a second base of 2% or more on both strands. Its platform-noise exception skips a position on a
  flowcell where half its runs carry such a base, so a donor with a real second clone at one of
  those positions can add false flags.

## Run-level background check

DNA that reaches every library of a run (contamination, amplicon carry-over) is
read as each sample's own genotype, and inside one sample it looks exactly like a
mixed infection. Stage 13 therefore checks **each run** across its field samples
before writing any per-sample table (`bin/_run_background.R`):

- scan every position inside the crt, dhfr, dhps, mdr1 and k13 amplicon windows
  (not csp, whose repeat region is noisy in a clean run, nor msp1);
- a field sample is eligible at a position with depth >= `--min_cov` and >= 20 reads
  per strand, and **carries** the position's shared pattern when both of the two most
  common bases hold >= 5% of the reads on **each** strand;
- a position is **flagged** when >= 80% of at least 5 eligible field samples carry it;
- the run is `FAIL` (any position flagged, or the NC over its cutoff), `NOT_ASSESSABLE` (no position had 5
  eligible samples; never a silent pass) or `PASS`.

The negative control (`NC`) is judged against the run's own depth: at each assessed
position its depth (the run's NCs summed) as a fraction of the eligible field
samples' median depth is `nc_frac_of_field`. The NC is over the cutoff where that
is >= 5% and it has >= 10 reads, and any such position fails the run, even with no
flagged position; the reason names `gene:pos` and the percentage. A few reads in an
NC are expected (published NCs hold 0.7-3% of a positive sample's depth: Early 2019,
Holzschuh 2024, de Cesare 2024), so the cutoff scales with depth. A run with no NC
is reported, not failed. Positive controls are evidence only. A failing run
is masked by default: every panel call of that run becomes NA with call `run failed
background check` (read counts kept), so frequencies and haplotypes leave it out.
`--run_background_action report` keeps the calls and labels them, and stage 14 then
warns, naming each failed run, that its calls feed the frequency, haplotype and GRC
tables unmasked; `stop` ends stage 13. Verdicts are in `*_run_qc.csv` (per run) and
`*_run_background_check.csv` (per position); the long per-sample tables (panel read calls, sample-row haplotypes,
k13, csp, complexity of infection) carry a `run_background` column, and the wide
sample-column table is NA for a masked run.

On the 22 published DBS the clean run peaks at a share of 0.23; synthetic shared
contamination added to every sample is flagged from about 8% of the reads. Shared
DNA is invisible where the samples already carry its allele, and the defaults have
not been tested on a lab dilution series. Details: `docs/CALLABILITY.md`.

## Key parameters

| Parameter | Default | Notes |
|---|---|---|
| `--input` | *(required)* | Run samplesheet |
| `--outdir` | `results` | Output folder. The default is the same for every depth, so a run with a different `--min_cov` (or a rerun) into the same folder replaces the earlier tables. Give each depth its own `--outdir`. |
| `--cohort_name` | `DRAG1_cohort` | Names the pooled sample set in the analysis outputs |
| `--variant_caller` | `clair3` | The validated path. `medaka_haploid` (the caller used in Girgis et al. 2023) and `freebayes` are inherited from upstream for VCF output only and **not validated for this assay**; the drug-resistance analysis needs Clair3. nano-rave's diploid `medaka` caller was dropped (no medaka release has both its command and `medaka_haploid_variant`). |
| `--medaka_model` | none | Required for `medaka_haploid`. A medaka `*_variant_*` model name or file matching the basecaller, e.g. `r1041_e82_400bps_sup_variant_v4.3.0` (Dorado v4.3.0 SUP) or `r1041_e82_400bps_sup_variant_g615` (Guppy 6.x SUP). |
| `--clair3_model` | `assets/references/clair3_models/r1041_e82_400bps_sup_v430` | Must match the basecaller chemistry and hold `pileup.pt` + `full_alignment.pt` (Clair3 2.x). Use `r1041_e82_400bps_sup_g615` for Guppy 6.x SUP R10.4.1 data. |
| `--clair3_args` | `--no_phasing_for_fa --include_all_ctgs --haploid_precise` | The first two are **required**: Clair3's phasing/contig filters assume human chromosomes and emit no genotypes on small Pf amplicons. `--haploid_precise` because *P. falciparum* is haploid. |
| `--min_cov` | `50` | Amplicon median coverage **and** per-marker read depth threshold. This is the user-chosen depth; 50 is the default, following the nano-rave developers (Girgis et al. 2023; Runtuwene et al. 2018). Use a separate `--outdir` for each depth (see `--outdir`). |
| `--mixed_min_frac` | `0.10` | Flag a panel call as mixed when the second most common base has at least this fraction of reads. The majority call and the frequencies do not depend on it. |
| `--run_background_action` | `mask` | What happens to a run that fails the [run-level background check](#run-level-background-check): `mask` (its panel calls become NA), `report` (calls kept, labelled in the long tables) or `stop` (stage 13 fails). |
| `--min_barcode_dir_size` | `10` | MB. If *every* barcode is filtered out the run fails rather than producing nothing. Lower it for reads already filtered to Pf (e.g. from ENA). |
| `--container_registry` | `ghcr.io/cyril-kuma` | Registry prefix of the per-tool images. The default is public; point this at your own registry to use a mirror (see *Container images*). |
| `--drug_resistance` | `true` | Stages 12, 12b, 12c, 13–15 and 17. |

Parameters are validated against `nextflow_schema.json` before any work starts.

## Container images

The module `container` lines name `ghcr.io/cyril-kuma/ampliresist-<tool>:<version>`
(ten images, listed under *Software versions*). **All ten are public**: `-profile docker`
pulls what it needs, with no login and no build. Checked on 2026-12-25 with
anonymous requests: every manifest and layer is readable. The images hold
the tools and the public models packaged with them (medaka, Clair3), no study data;
the Clair3 model this pipeline uses is not included and must be downloaded.

**On an ARM machine (Apple silicon), pull the pycoQC and medaka images once by hand.**
They exist for `linux/amd64` only, and Docker refuses them there (`no matching
manifest for linux/arm64`) unless the platform is named. pycoQC runs only for runs
with a sequencing summary, medaka only with `--variant_caller medaka_haploid`:

```bash
docker pull --platform linux/amd64 ghcr.io/cyril-kuma/ampliresist-pycoqc:2.5.2
docker pull --platform linux/amd64 ghcr.io/cyril-kuma/ampliresist-medaka:1.11.3
```

Instead of the published images you can:

1. **Build them locally** (needs Docker with `buildx`; pushes nothing):
   `containers/build_images.sh` builds all ten from `envs/*.yml` and tags them
   exactly as the modules expect, so `-profile docker` then uses your local copies.
   It builds `linux/arm64,linux/amd64` (medaka and pycoQC: `linux/amd64` only) with
   the buildx builder `desktop-linux`; set `BUILDER=<name>` to use another builder
   and `PLATFORM=<platform>` to build one platform.
   One image only: `containers/build_images.sh ghcr.io/cyril-kuma clair3`.
2. **Use your own registry or a mirror**: build with
   `containers/build_images.sh <registry>`, push them yourself, and run with
   `--container_registry <registry>`.
3. **Skip containers**: `-profile conda` builds the same `envs/*.yml` (Linux only).

## Software versions

Each step runs in its own image built from `envs/<tool>.yml` (`containers/build_images.sh`);
`-profile conda` uses the same files. Images are built for linux/arm64 and
linux/amd64, except medaka and pycoQC (amd64 only).

| Tool | Version | Steps | Image |
|---|---|---|---|
| Python, Biopython, GNU coreutils | 3.14.10, 1.88, 9.12 | 01, 01b, 04, 11b, 12c, 16 | `ampliresist-python:3.14.10` |
| NanoPlot | 1.48.0 | 02 | `ampliresist-nanoplot:1.48.0` |
| pycoQC | 2.5.2 | 03 | `ampliresist-pycoqc:2.5.2` |
| minimap2, samtools | 2.31, 1.25 | 05–07, 12b | `ampliresist-minimap2-samtools:2.31-1.25` |
| bedtools | 2.31.1 | 08 | `ampliresist-bedtools:2.31.1` |
| Clair3 | 2.0.6 | 09a | `ampliresist-clair3:2.0.6` |
| medaka | 1.11.3 | 09c | `ampliresist-medaka:1.11.3` |
| FreeBayes | 1.3.10 | 09d | `ampliresist-freebayes:1.3.10` |
| htslib (bgzip, tabix) | 1.25 | 10, 11 | `ampliresist-htslib:1.25` |
| R + tidyverse, vcfR, readxl, data.table, reshape2, cowplot, viridis | 4.5.3 | 12–15, 17 | `ampliresist-r-analysis:4.5.3` |

Every run writes the versions it actually used to `pipeline_info/software_versions.yml`.

## Results

```
<outdir>/
  01_qc/nanoplot/<run>/ , pycoqc/    per-flowcell QC
  02_coverage/<run>/                 *.bedGraph
  03_variants/<run>/vcf/             *.vcf.gz and indexes
  03_variants/<run>/                 *_per_call.tsv
  04_resistance/                     pooled cohort
    01_coverage_qc/  02_genotype_calls/  03_frequencies/
    04_summary/                      plots only
    05_complexity/
  pipeline_info/                     timeline, report, trace, DAG, software_versions.yml
```

### kelch13 marker phasing

One kelch13 amplicon read spans all 23 WHO marker codons (P441L to A675V), so which
markers sit on the same molecule can be read from the read. Stage 12c
(`bin/phase_k13_markers.py`) reads the amino acid at every marker codon on every read;
stage 13 (`bin/_k13_phasing.R`) applies the panel's rules and writes two tables to
`04_resistance/02_genotype_calls/`:

- `*_k13_marker_support.csv`: per barcode x marker, the reads whose codon is callable and
  how many carry the reference, the marker or another amino acid. A read with a deletion
  or insertion in the codon is uncallable, never wild type. `above_threshold` is
  depth >= `--min_cov`, >= 5 marker reads and a share >= `--mixed_min_frac`.
  `run_background_marker` marks a marker that at least 80% of a run's field barcodes
  (at least 5) carry at a share of 5% or more with the reference allele present;
  `nc_carries` a marker with >= 10 reads and >= 5% of the run's median field depth in the run's negative control (the panel's cutoff). Both are excluded
  from phasing (`phased_marker` is `above_threshold` and not excluded), and the rows carry
  the `role` of the control barcodes and the run's `run_background` label.
- `*_k13_read_haplotypes.csv`: for each barcode, the markers phased and each haplotype over
  them (`WT`, `C580Y`, `R539T+C580Y`), read counts, and `cis_combination` for a combination
  on one read. A read uncallable at any phased codon is counted as unphased. Two markers
  at one codon (C469Y/F, N537I/D) count as one codon.

This is the composition of the reads, not a parasite count, and the background rule is what
keeps a systematic per-codon error from being reported as a marker. Its test on the public
de Cesare 2024 mixture series is `tests/k13_phasing_public/run_mixture_check.py`.

Key genotype files in `04_resistance/02_genotype_calls/`:

- `*_panel_read_calls.csv`: one row per sample x panel marker, with depth, REF and
  ALT read counts, allele fractions, the majority call, the mixed flag, the call
  with polarity applied (`resistant`) and a plain label (`call`).
- `*_genotype_calls_samplecols.csv`: one row per marker, one column per sample.
  `1` means the **non-reference** allele is the majority; the `coding` column says
  whether that is resistant or, where 3D7 carries the mutant (dhps A437G),
  sensitive.
- `*_csp_ctd_haplotypes_samplerows.csv`, `*_csp_ctd_aa_changes_long.csv`,
  `*_csp_ctd_haplotype_frequencies.csv`, `*_csp_ctd_residue_frequencies.csv`: the csp
  C-terminal domain (codons 272-381) translated to amino acids from the same read
  counts as the panel. A sample's haplotype is its amino-acid changes from 3D7 in
  residue order (`S301N+K317E`), `3D7` when none, and `NA` when any codon lacks
  reads or the csp amplicon is below the coverage threshold: a missing codon is
  never read as 3D7. Synonymous codons are listed in the changes table only.
  A codon counts as mixed by the pooled rule. Frequencies use the field samples read completely: controls, and under
  the default mask the samples of runs that failed the background check, are left out. Girgis et al. 2023 report every
  Ghanaian variant between residues 288 and 362; the changes table flags each
  change as inside or outside that range. Repeat-unit counts are not reported.
- `*_run_qc.csv` and `*_run_background_check.csv`: the
  [run-level background check](#run-level-background-check), per run and per
  position. Read them before any per-sample table: a `FAIL` run's genotypes are not
  that run's samples' own.

## Safeguards

A green Nextflow run only means every process exited 0 — it says nothing about
whether the science is right. This pipeline has already shipped, with exit code 0,
a coverage table whose `sample_id` column contained gene names. These guards exist
because each one corresponds to a failure that actually happened:

| Guard | Catches |
|---|---|
| `VERIFY_RUNS_DISTINCT` | the **same flowcell supplied twice** in `--input`. Each run is fingerprinted by hashing its first 2,000 read IDs (`bin/run_fingerprint.sh`); identical fingerprints abort the run (`bin/verify_runs_distinct.sh`). Pooling a flowcell twice pseudoreplicates every sample it carries and silently invalidates the cohort frequencies. There is no override. |
| `_setup.R` sample-id uniqueness | controls (the ids in `assets/resources/control_ids.txt`, the one control list every stage and the validator read; e.g. KH2, PC, NC) are re-sequenced on **every** flowcell, so `sample_id` is not unique once runs are pooled. Each sequencing instance is disambiguated (`KH2__<run>`); a residual duplicate aborts. |
| stage 12 fan-out check | the coverage table having more rows than the cohort has samples — the signature of a merge fanning out on a non-unique `sample_id` (one control on 5 runs produced **5⁶ = 15,625** rows). |
| stage 12 join check | no coverage row matching any `sample_id` — a broken join, not a result. |
| stage 13 run background check | one allele pattern shared by the field samples of a run (contamination or carry-over); the run is masked by default. See [Run-level background check](#run-level-background-check). |
| stage 14 callability check | *every* marker reporting `n_callable = 0`, unless every run was masked by the run background check (then NA frequencies with a warning). |

None of these hardcodes a cohort size: they all derive from the sample sheet
filtered to the runs in `--input`, so they scale from 96 samples to 6,000.

Post-run, `tests/validate_cohort.py` re-checks the published results
independently:

```bash
tests/validate_cohort.py --outdir results \
    --input runs.csv --samplesheet samplesheet.xlsx
```

It fails on a run that failed the background check. Add
`--expect-control-call PC:C580Y` (repeatable) to also require a named control's k13
call in every run it was sequenced on; this is opt-in because the identity of `PC`
is not confirmed.

> A clean integer scaling factor between a single run and a pooled cohort is **not**
> evidence of correctness — it is exactly what duplicated input data looks like.

## Testing

| | |
|---|---|
| `nextflow run . -profile docker -stub-run …` | validates the whole channel topology, in seconds once the images are present |
| `nextflow run . -profile test,docker` | **public** end-to-end run on five published DRAG1 samples (Girgis et al. 2023, ENA PRJEB60231): four blood spots, one per flowcell, and a public venous-blood run that carries msp1, about 3 minutes. Fetch the reads and the Clair3 model first with `tests/drag1_public/fetch_test_data.py`; then `tests/drag1_public/check_results.py --outdir results_test` passes or fails the run against answers that do not come from the pipeline (a reads-only recount and the paper's Table 2). Runbook for a fresh machine: [docs/PUBLIC_TEST.md](docs/PUBLIC_TEST.md). |
| `nextflow run . -profile test_private,docker` | the earlier run on `assets/test_data/` (2 flowcells × 3 **disjoint** barcodes). **That data is study data and is not distributed**, so this only works where it exists locally. |
| `python3 tests/test_k13_phasing.py` · `Rscript tests/test_k13_phasing.R` | kelch13 read calls on synthetic reads (cis and trans, an indel in a codon, a read that stops short, two changes in one codon, BAM against SAM), and the run-level rules and haplotypes (run background, negative control, shared codon, none_phased) |
| `tests/k13_phasing_public/run_mixture_check.py --workdir <dir>` | kelch13 phasing against the public de Cesare 2024 two-clone mixture series (PRJNA956048, about 0.7 GB, minimap2 and samtools or docker) |
| `python3 tests/decesare_public/test_check_mixtures.py` · `tests/decesare_public/check_mixtures.py --data-dir <dir>` | ama1 clone proportions on de Cesare et al. 2024 mock samples (1 GB of reads from `fetch_decesare.py`); the unit test needs no reads |
| `python3 tests/drag1_public/test_check_results.py` | the public test's checker passes a faithful result and fails each injected fault; no reads or containers |
| `tests/test_run_discovery.sh` · `tests/test_run_guard.sh` | run discovery, and the same-flowcell-twice guard; synthetic data, no containers |
| `tests/test_stub_run.sh` | `nextflow run . -stub-run` on a synthetic two-flowcell fixture (`tests/make_stub_fixture.sh`) plus the preflight failures that must abort a run. Needs only Nextflow and Java; checks wiring, not call accuracy. |
| `tests/test_clair3_provenance.sh` | the Clair3 checksum file lists exactly the two Clair3 2.x files (`pileup.pt`, `full_alignment.pt`) for each documented model, is well formed with no TensorFlow files, and matches any model folder already downloaded |
| `tests/test_build_images.sh` | `containers/build_images.sh` asks Docker for the right tag, platforms and annotations and never pushes; uses a stub `docker`, builds nothing |
| `Rscript tests/test_panel_calls.R` · `tests/test_controls.R` · `tests/test_marker_table.R` | read-count calls; the single control-ID list; every marker name in `DR_variant_info_v2.xlsx` follows from its nucleotide change |
| `Rscript tests/test_csp_haplotypes.R` | csp C-terminal amino-acid haplotypes on synthetic read counts (unread codon, low coverage, synonymous, mixed); the csp sample-column table from Clair3 records, empty when none passed the depth filter |
| `Rscript tests/test_run_background.R` · `tests/test_call_class.R` | the run-level background check, on synthetic cells shaped on the published DBS (clean run, strand noise, real mixtures, injected shared contamination, controls); the Clair3 record classes (a clonal control call is kept at a recurrent-heterozygous position; only an intermediate-AF het is NA there) |
| `Rscript tests/test_admixture.R` · `python3 tests/admixture/test_admixture.py` | the admixture benchmark ([docs/ADMIXTURE.md](docs/ADMIXTURE.md)): single-clone donor rule, seeded mixtures, scoring and the donor-resampled interval on real base-count rows of eight published blood spots (committed in `tests/admixture/fixtures/`); the manifest, and the settings read from the pipeline; no download, no container |
| `python3 tests/test_controls.py` | the validator reads the same control list and accepts `PC` / `PC `; the C580Y check applies to `KH2` only |
| `bin/download_upstream_test_data.py` | fetches the upstream Sanger nano-rave dataset. Checks the alignment/calling core against upstream, but **cannot** exercise the resistance stages (R9.4.1 chemistry, no Pf panel, no sample sheet). |

GitHub Actions (`.github/workflows/ci.yml`) runs the container-free tests above (except the public checker's self-test), lint, and `tests/test_stub_run.sh` on every pull request and every push to `main`. Runs on the published or study data stay manual.

## Layout

```
main.nf                  entry workflow — thin; composes five subworkflows
nextflow.config          params, profiles, reporting
nextflow_schema.json     parameter validation (nf-schema)
conf/                    base (resources) · modules (publishDir, ext.args) · test (public) · test_private
modules/local/           one process per file, numbered by execution order
  01_sort_fastqs · 01b_verify_runs_distinct … 08_bedtools_genomecov
  09a_clair3 / 09c_medaka_haploid / 09d_freebayes   (alternatives)
  10_bgzip_tabix · 11_gunzip_vcf · 11b_per_call_table
  12_amplicon_coverage … 15_summary_tables      (drug resistance)
  16_dump_versions · 17_complexity_of_infection
subworkflows/local/
  01_prepare_reads  02_prepare_references  03_align_and_coverage
  04_call_variants  05_drug_resistance
bin/                     executables, staged onto PATH inside each task
  make_run_samplesheet.sh  download_upstream_test_data.py
  run_fingerprint.sh  verify_runs_distinct.sh
  01_amplicon_coverage.R … 04_summary_tables.R · 06_complexity_of_infection.R
  (+ _setup.R, _controls.R, _pipeline_paths.R, _panel_calls.R, _run_background.R, _call_class.R, _csp_haplotypes.R)
assets/
  samplesheet.xlsx  resources/  references/  test_data/  runs.csv  test_runs.csv
tests/drag1_public/      public test: sample lists (5, and the 87 dried blood spots), fetch, expected answers, checker
tests/decesare_public/   de Cesare 2024 mock samples: fetch and ama1 mixture check
tests/admixture/         admixture benchmark: manifest, fetch, donor counts, mixing and scoring, read-level check
envs/                    one conda env per tool (exact pins); also the image recipes
containers/              Dockerfile.tool + build_images.sh (per-tool images)
docs/                    workflow.mmd/.png, analysis policy, marker catalogue, provenance/, PUBLIC_TEST.md, ADMIXTURE.md
```

## Notes

- Passes `nextflow lint` (strict syntax) on Nextflow 25.10.4, the version it is tested with.
- **Editing anything in `bin/` invalidates the entire `-resume` cache** — Nextflow
  fingerprints the `bin/` directory into every task hash. Plan R-script changes
  before a long run, not during one.
- Editing `nextflow.config` also invalidates the cache; use `-c my.config` for
  one-off overrides.
- On Apple silicon the pycoQC and medaka images must be pulled once with `--platform linux/amd64` (see *Container images*).

## Citations

If you use this pipeline, please cite the assay and the original pipeline:

> Girgis ST, Adika E, Nenyewodey FE, *et al.* Drug resistance and vaccine target
> surveillance of *Plasmodium falciparum* using nanopore sequencing in Ghana.
> *Nature Microbiology* 8:2365–2377 (2023). doi:10.1038/s41564-023-01516-6

nano-rave was adapted from [nf-core/nanoseq](https://github.com/nf-core/nanoseq)
(Chen *et al.*, bioRxiv 2021, doi:10.1101/2021.04.21.440736). Tool citations are in
[CITATIONS.md](./CITATIONS.md).
