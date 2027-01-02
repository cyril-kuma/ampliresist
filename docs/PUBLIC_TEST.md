# Public end-to-end test: runbook for a fresh machine

`-profile test` runs the whole pipeline on five **published** DRAG1 samples, and
`tests/drag1_public/check_results.py` passes or fails the run against an answer
that does not come from the pipeline. This page gives every step for a fresh Mac
or Linux machine.

## What it runs on

The samples are four dried blood spots (plus the msp1 mock below) from Girgis et al. 2023 (*Nat Microbiol*
8:2365, doi:10.1038/s41564-023-01516-6), ENA study PRJEB60231, sequenced on ONT
R10.4.1 (SQK-NBD114.24) and basecalled with Guppy 6.3.9 SUP. There is one sample
from each of the paper's four DBS flowcells. The reads, accessions and checksums
come from ENA; the flowcell and barcode of each sample come from the paper's
Supplementary Table 6.

| Run (flowcell) | Barcode | Sample | ENA run | Reads | Size |
|---|---|---|---|---|---|
| DBS_A | barcode22 | G22DBS22 | ERR12030129 | 29,357 | 14.6 MB |
| DBS_B | barcode03 | G22DBS25 | ERR12030132 | 19,598 | 13.0 MB |
| DBS_C | barcode03 | G22DBS47 | ERR12030154 | 36,162 | 22.4 MB |
| DBS_D | barcode18 | G22DBS84 | ERR12030190 | 22,507 | 12.1 MB |
| MOCK_VEN | barcode01 | G22B015_V1 | ERR12030029 | 46,335 | 28.9 MB |

The fifth row is the **msp1 mock sample**: a public venous-blood run from the same
study (experiment G22B015_V1, the repeat run), chosen because its reads include msp1
(2,423x median over the msp1 window) as well as the other six amplicons. The dried blood
spots carry no msp1 reads, because the paper ran that reaction only on its venous
samples. The run name and barcode of this row are placeholders (`MOCK_VEN`, `barcode01`):
the paper's Supplementary Table 6 was not used for it, and the run is not one of the
four DBS flowcells. Its sample is not a Navrongo dried blood spot, so Table 2 says
nothing about it.

The samples were chosen so that the run is short and still tests something:

- crt, dhfr, dhps, mdr1, kelch13 and csp are each covered at a median of 235x or
  more in every sample. msp1 is a separate PCR: it is absent from the four dried blood spots (median 0) and present in the mock venous sample.
- The 85 panel cells include 30 resistant calls. They include dhps A437G both
  ways, which tests the polarity flip where 3D7 carries the mutant allele.
- Seven cells are NA by the no-majority rule (dhfr S108T, dhps A613T): another
  ALT base holds the majority at a shared position.
- No cell is close to 50% (the lowest majority is 0.79), so pass or fail does
  not depend on rounding.
- Four DBS flowcells (and the mock run), two of them with barcode03, exercise the pooled cohort and the
  (run, barcode) sample join.

The data is never committed. The reads, `runs.csv`, `samplesheet.xlsx` and the
Clair3 model are fetched into git-ignored paths.

## How the known answer was derived

Everything in `tests/drag1_public/expected/` is labelled on every row with where
it came from.

| File | Source | How it was derived |
|---|---|---|
| `expected_panel_calls.tsv` | **reads-only** | `derive_expected.py`: minimap2 on the raw FASTQ against all seven amplicons at once. Bases are counted by walking each alignment's CIGAR in Python, and the documented majority rule is re-implemented there. Polarity comes from translating the 3D7 codon. It uses no `samtools mpileup`, no pipeline BAM and no pipeline R code. |
| `expected_coverage.tsv` | **reads-only** | the same alignments: median depth over each amplicon interval |
| `expected_k13_who.tsv` | **reads-only** | the same alignments: each read's codon at the 23 WHO kelch13 marker positions, translated, majority amino acid |
| `paper_table2_navrongo_dbs.tsv` | **paper** | Girgis et al. 2023 Table 2, Navrongo DBS column (n = 87, which includes the four dried-blood-spot test samples). A marker found in 0 of 87 cannot be resistant in any of those four, and none can carry a WHO kelch13 marker. The venous mock sample is outside Table 2. |

The csp check uses the paper only as a range: Girgis et al. report every Ghanaian
csp variant between residues 288 and 362, so no test sample may carry an amino-acid
change outside it, and every sample's C-terminal haplotype must be read completely.
There is no reads-only csp answer yet, and the paper's per-residue csp frequencies
are not in `expected/`.

Two changes were made to `derive_expected.py` after the first real run, and
neither changed a call. Supplementary alignments are now counted, as
`samtools mpileup` counts them, so a chimeric read counts on every amplicon it
spans. The panel is now the 17 key markers, which are all the pipeline reports;
the first version also listed the 10 non-key catalogue rows. In that first run,
all 68 cells the pipeline reported already had the same call. Once the depths
were seen to agree exactly, the depth tolerance was tightened from x1.5 to x1.1.

The independence is in the counting and genotyping code, not in the aligner:
both sides use minimap2 2.31. On these reads the two sides' depths agree exactly
in all 68 cells of the first four samples. Paper Table 2 gives counts per group, not per sample, so beyond
its zero counts it cannot be a per-sample answer. To regenerate the reads-only
tables (needs minimap2 on PATH):

```bash
tests/drag1_public/derive_expected.py --samples tests/drag1_public/samples.csv \
    --data-dir test_data_public --outdir tests/drag1_public/expected
```

## 1. Prerequisites

| Need | Version | Check |
|---|---|---|
| Java | 17 or later (Nextflow 25.10 needs ≥17) | `java -version` |
| Nextflow | 25.10.4 (the tested version) | `nextflow -version` |
| Docker | Docker Desktop (Mac) or Docker Engine (Linux), daemon running | `docker info` |
| Python | 3.8 or later; standard library only | `python3 --version` |
| git, curl | any | |

Resources:

- **Docker:** the passing runs used 6 CPUs and 11.6 GB of memory. On Docker
  Desktop, set this under Settings → Resources. The profile caps each task at
  4 CPUs and 6 GB; the largest peak memory of any task was 341 MB (GENOTYPE_CALLS;
  Clair3 320 MB). Smaller Docker settings have not been tried.
- **Disk:**
  - about 20 GB for the seven images the test uses (35 GB if you build all ten);
  - 91 MB for the reads and 20 MB for the Clair3 model;
  - about 0.5 GB for `work/`.
- **Network:** ENA (or NCBI), the Clair3 model server, and ghcr.io (or
  conda-forge/bioconda if you build the images).

Install Java and Nextflow:

```bash
# Mac:   brew install openjdk@17
# Linux: sudo apt install openjdk-17-jre-headless   (or your distribution's equivalent)
curl -s https://get.nextflow.io | bash      # writes ./nextflow
sudo mv nextflow /usr/local/bin/            # or anywhere on PATH
export NXF_VER=25.10.4                      # pin the tested version
nextflow -version
```

On Linux, also add yourself to the `docker` group (`sudo usermod -aG docker $USER`,
then log in again) so that Nextflow can run containers without sudo.

## 2. Get the code

```bash
git clone https://github.com/cyril-kuma/ampliresist.git
cd ampliresist
```

Run every command below from this folder.

## 3. Container images

The modules use `ghcr.io/cyril-kuma/ampliresist-<tool>:<version>`. First try to
pull one:

```bash
docker pull ghcr.io/cyril-kuma/ampliresist-python:3.14.10
```

The images are public (checked without a login on 2026-12-25), so this should
succeed. Nextflow then pulls the rest by itself. Go to step 4.

**If you cannot pull**, or want your own copies, build the images locally. Only
seven are needed for this test:

```bash
# Mac with Apple silicon (Docker Desktop); on an Intel Mac use PLATFORM=linux/amd64
PLATFORM=linux/arm64 containers/build_images.sh ghcr.io/cyril-kuma \
    python nanoplot minimap2_samtools bedtools clair3 htslib r_analysis

# Linux (Docker Engine): the default builder; on an ARM machine use PLATFORM=linux/arm64
BUILDER=default PLATFORM=linux/amd64 containers/build_images.sh ghcr.io/cyril-kuma \
    python nanoplot minimap2_samtools bedtools clair3 htslib r_analysis
```

`PLATFORM` builds the machine's own platform only. Without it the script builds
arm64 and amd64, which solves every environment twice, once under emulation, and
needs the containerd image store to load the result. The script pushes
nothing; it tags the images exactly as the modules name them, so `-profile docker`
uses the local copies. Check that all seven are there:

```bash
docker images | grep ampliresist
```

Each image is a conda solve plus a download. From an empty build cache on the
maintainer's Mac, bedtools (one of the smallest) took about 1 minute for arm64;
the larger images of this test were not timed.

## 4. Reads and models

```bash
tests/drag1_public/fetch_test_data.py
```

This fetches and verifies everything the profile needs:

- **Reads:** the five samples, from ENA, each checked against ENA's MD5 and its
  read and base counts. If ENA fails or crawls, it falls back to NCBI's SRA mirror
  and checks the read and base counts only, because NCBI rewrites the FASTQ
  headers so the MD5 cannot match. `--source ncbi` skips ENA.
- **Layout:** the reads go to `test_data_public/<run>/fastq_pass/barcodeNN/` (DBS_A-D and MOCK_VEN),
  with `test_data_public/runs.csv` and `test_data_public/samplesheet.xlsx`
  written next to them.
- **Clair3 model:** `r1041_e82_400bps_sup_g615`, the PyTorch weights (`pileup.pt`,
  `full_alignment.pt`) from the Clair3 authors' server. Each is checked against
  the SHA-256 in `assets/references/clair3_models/PROVENANCE.md` and saved to
  `assets/references/clair3_models/r1041_e82_400bps_sup_g615/`. It is the model
  that matches Guppy 6.x SUP R10.4.1 reads.

Re-running it skips anything already verified, and it exits non-zero if anything
fails verification. It takes about 3 minutes on a fast connection.

The test uses Clair3 only and needs no medaka model.

## 5. Run

```bash
nextflow run . -profile test,docker
```

The output goes to `results_test/` and the scratch files to `work/`. Expected
runtime: **about 3 minutes** once the images are present (2 min 38 s on an
Apple-silicon Mac, with Docker set to 6 CPUs and 11.6 GB). The last lines should
be the stage 13–15 and 17 tasks, followed by a clean exit with status 0.

## 6. Check the result

```bash
tests/drag1_public/check_results.py --outdir results_test
```

A passing result looks like this, and the exit status is 0:

```
PASS  outputs         found 04_resistance/02_genotype_calls/drag1_public_test_panel_read_calls.csv, ...
PASS  panel rows      85 rows = 5 samples x 17 markers
PASS  majority        85/85 cells agree (30 resistant, 7 NA by the no-majority rule)
PASS  depth           pipeline depth within x1.00 of reads-only everywhere (tolerance x1.10)
PASS  coverage        all 5 samples above threshold on crt, dhfr, dhps, mdr1, k13, csp; msp1 above it in G22B015_V1 only
PASS  msp1            31 msp1 records, all in G22B015_V1
PASS  paper           no zero-count Table 2 marker resistant and no WHO kelch13 marker in 4 dried blood spots
PASS  reads vs paper  the reads-only answer agrees with Table 2's zero counts and kelch13
PASS  csp             5 samples read completely over the C-terminal window, 37 amino-acid changes, all within residues 288-362

RESULT: PASS (all 9 checks)
```

A failure names every cell that differs: the sample, the marker, the pipeline's
call and alt fraction, and the reads-only call and alt fraction. The exit status
is then 1. `python3 tests/drag1_public/test_check_results.py` checks the checker
itself, and needs no reads or Docker.

## Larger runs: the whole cohort, and de Cesare

These are optional and not part of `-profile test`'s default inputs.

**All 87 dried blood spots (4.2 GB, 4 flowcells of 21-22).** Nextflow's parameter schema
rejects paths with spaces, and Docker only follows symlinks that resolve inside a shared
folder, so keep the code, reads and outputs on real paths without spaces.

```bash
tests/drag1_public/fetch_test_data.py --samples tests/drag1_public/samples_dbs87.csv --dest /data/dbs87
nextflow run . -profile test,docker --input /data/dbs87/runs.csv --samplesheet /data/dbs87/samplesheet.xlsx --outdir /data/dbs87_results -work-dir /data/dbs87_work
tests/drag1_public/check_results.py --outdir /data/dbs87_results --expected-dir tests/drag1_public/expected_dbs87 \
    --samples tests/drag1_public/samples_dbs87.csv
```

The work directory needs about 35 GB. `expected_dbs87/` is the reads-only answer for
the 87 samples (`derive_expected.py --samples tests/drag1_public/samples_dbs87.csv --data-dir /data/dbs87 --outdir tests/drag1_public/expected_dbs87`);
`make_cohort_samples.py` rebuilds the sample list from the paper's Supplementary Table 6.

**de Cesare et al. 2024 (ama1).** `tests/decesare_public/fetch_decesare.py --dest <dir>`
then `check_mixtures.py --data-dir <dir>` (1 GB; reads aligned with minimap2 or the
pipeline's minimap2 image). The script's header says what it asserts and why the
published proportions are not among those things. msp1 is not in de Cesare's panel.

## Troubleshooting

| Symptom | Cause and fix |
|---|---|
| `Preflight validation failed: Clair3 model file missing` | Step 4 did not finish: re-run `fetch_test_data.py`. |
| `--input ... does not exist` / `--samplesheet not found` | The reads were not fetched into `test_data_public/`. If you used `--dest`, pass `--input <dest>/runs.csv --samplesheet <dest>/samplesheet.xlsx`. |
| `pull access denied` / `denied` at the first task | The image could not be pulled and is not built locally: step 3. |
| Docker `exec format error` | An image was built for the other CPU architecture: rebuild with the right `PLATFORM`. |
| A task killed with exit 137 | Docker has too little memory: give it more, or pass `-c` with a lower `executor.queueSize` so fewer tasks run at once. Settings below 6 CPUs / 11.6 GB have not been tried. |
| ENA downloads stall | `fetch_test_data.py --source ncbi`. |

## What has and has not been run

Done on 2026-12-19 on the maintainer's Mac (Apple silicon, Docker Desktop, images
already built locally):

- The fetch script: all four samples from ENA (MD5 plus counts), one sample from
  NCBI (counts), and the Clair3 model (SHA-256).
- The full `nextflow run . -profile test,docker`: exit 0, and `check_results.py`
  passes all 7 checks (the csp check was added later).
- 2027-01: stage 13 (`02_genotype_calls.R`) re-run alone on that run's archived
  inputs with the csp haplotype code: the four csp tables were written and
  `check_results.py` passed all 8 checks.
- Steps 4–6 exactly as written, in a fresh clone of the branch: everything
  verified, the run exited 0, `check_results.py` passed, and `git status` stayed
  clean (the fetched data, `results_test/` and `work/` are all git-ignored).
- `-stub-run`, `nextflow lint`, and the checker's self-test.
- `PLATFORM=linux/arm64 containers/build_images.sh` on one image (htslib, from
  the build cache), under a throwaway tag.

Done on 2026-12-25 on the same Mac:

- `containers/build_images.sh` under throwaway tags: bedtools for arm64 and medaka
  (amd64 only) from an empty build cache, then bedtools for both platforms. The
  same builds also pass with attestations switched off, where BuildKit rejects
  index annotations on a single platform.
- Anonymous access to all ten images on GHCR: every manifest and layer is readable
  without a login.

Done on 2027-01-01 on the same Mac: the five-sample run (four dried blood spots plus
the venous msp1 mock) with `-profile test,docker`, exit 0, and `check_results.py`
passing all 9 checks. The checkout was copied to a folder whose path has no spaces,
because Nextflow's task PATH breaks on a path with a space.

Not run:

- Any Docker setting smaller than 6 CPUs / 11.6 GB (for example 4 CPUs / 8 GB).
- Any of this on Linux, so the `BUILDER=default PLATFORM=linux/amd64` image build
  is untested there.
- A from-scratch build of the seven images of this test: the disk use is an estimate.
- This test on a machine that has to download the images from GHCR.
- The `singularity` and `conda` profiles with this test.
