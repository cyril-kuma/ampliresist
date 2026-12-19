# Clair3 models: provenance

Variant calling (`modules/local/09a_clair3.nf`, `CLAIR3`) runs **Clair3 2.0.6**,
which loads PyTorch weights. The model directory given by `--clair3_model` must hold
the two files that preflight (`main.nf`) checks for:

- `pileup.pt`
- `full_alignment.pt`

The model weights are git-ignored and not shipped with the repository. Only this
file and `PROVENANCE.sha256` are tracked, so a fresh clone knows where to get the
weights and how to verify them.

## Which model

The model **must** match the basecaller and the chemistry of the reads. A
mismatched model degrades the calls without any error.

| Model directory | Chemistry | Use for reads basecalled with |
|---|---|---|
| `r1041_e82_400bps_sup_v430` (pipeline default) | R10.4.1, E8.2, 400 bps | Dorado SUP v4.3.0 (`dna_r10.4.1_e8.2_400bps_sup@v4.3.0`) |
| `r1041_e82_400bps_sup_g615` | R10.4.1, E8.2, 400 bps | Guppy 6.x SUP, for example the published DRAG1 DBS data (Girgis et al. 2023, ENA PRJEB60231; Guppy 6.3.9 SUP) |

For g615 data pass
`--clair3_model assets/references/clair3_models/r1041_e82_400bps_sup_g615`.

The Clair3 2.0.6 image and conda env bundle other models under `bin/models/`, but
neither of these two (checked in the `ampliresist-clair3:2.0.6` image on
2026-12-19), so the model has to be downloaded.

## Download

The Clair3 authors (HKU) publish the PyTorch files in one folder per model. Run
these from the repository root:

```bash
cd assets/references/clair3_models

# r1041_e82_400bps_sup_v430 (default)
mkdir -p r1041_e82_400bps_sup_v430
( cd r1041_e82_400bps_sup_v430 && \
  curl -fLO https://www.bio8.cs.hku.hk/clair3/clair3_models_rerio_pytorch/r1041_e82_400bps_sup_v430/pileup.pt && \
  curl -fLO https://www.bio8.cs.hku.hk/clair3/clair3_models_rerio_pytorch/r1041_e82_400bps_sup_v430/full_alignment.pt )

# r1041_e82_400bps_sup_g615 (Guppy 6.x SUP data)
mkdir -p r1041_e82_400bps_sup_g615
( cd r1041_e82_400bps_sup_g615 && \
  curl -fLO https://www.bio8.cs.hku.hk/clair3/clair3_models_rerio_pytorch/r1041_e82_400bps_sup_g615/pileup.pt && \
  curl -fLO https://www.bio8.cs.hku.hk/clair3/clair3_models_rerio_pytorch/r1041_e82_400bps_sup_g615/full_alignment.pt )
```

These URLs were checked on 2026-12-19. The server listed both folders with only
these two files, last modified 2026-02-26.

## Verify

`PROVENANCE.sha256` lists each file with its path relative to this folder. Check
one model at a time, from this folder:

```bash
grep ' r1041_e82_400bps_sup_v430/' PROVENANCE.sha256 | shasum -a 256 -c -
grep ' r1041_e82_400bps_sup_g615/' PROVENANCE.sha256 | shasum -a 256 -c -
```

On Linux `sha256sum -c -` works the same way. Each line must print `OK`.

The same sums, for reference:

```
806d7439555c157f3b75f2d7fb317c15985a2be6562184bb734c72aaf68d0287  r1041_e82_400bps_sup_v430/pileup.pt
235bbde32c675bf09032a2bd410f63e521ee36e0a2ab70b9bdc1988dfe768f87  r1041_e82_400bps_sup_v430/full_alignment.pt
295d1306d568066559d1d0642359fd8e693d4b3e268eb2c215f83dca4f9800f9  r1041_e82_400bps_sup_g615/pileup.pt
e250f4ffddac532db0e351c2a1687c323955fd1eabc36ec52bb7536f22900188  r1041_e82_400bps_sup_g615/full_alignment.pt
```

## How the sums were obtained

HKU publishes no checksums, so these sums come from our own downloads:

- **v430:** downloaded from the HKU URLs above on 2026-12-04 and again on
  2026-12-09, with the same sums both times.
- **g615:** downloaded from the HKU URLs above on 2026-12-05.
- **2026-12-19:** all four files were downloaded again from the same URLs. Their
  sums match the files in the maintainer's local model folders and the sums
  recorded at the first downloads.

## What has been checked, and what has not

- **Checked for this file (2026-12-19):** the four sums, against fresh downloads
  from the URLs above and against the maintainer's local model folders; and that
  preflight accepts a model folder holding only these two `.pt` files.
- **Recorded by the maintainer, not re-run for this file (reanalysis notes, not
  part of this repository):**
  - v430: on a positive control's k13 reads (study data, not public), Clair3 2.0.6
    with these `.pt` files gave the same calls as Clair3 1.0.10 with ONT's
    TensorFlow `r1041_e82_400bps_sup_v430`: 6/6 records, with the same QUAL and
    GT, k13 C580Y included.
  - g615: on the published DBS data (22 samples), Clair3 2.0.6 with these `.pt`
    files gave the same stage 13 genotype table (391/391 cells) and the same VCF
    record keys (425/425) as an earlier run with Clair3 1.0.10 and the TensorFlow
    g615 model.
- **Not verified:** that HKU's files are conversions of ONT's Rerio models of the
  same names. This rests on the HKU folder name (`clair3_models_rerio_pytorch`) and
  on the matching calls above, not on a published statement or checksum from ONT
  or HKU.

## Earlier layout (Clair3 1.x)

Before Clair3 2.x, the pipeline used ONT's TensorFlow model files
(`pileup.index`, `pileup.data-*`, `full_alignment.index`, `full_alignment.data-*`,
from ONT Rerio). Clair3 2.0.6 cannot load them, and preflight stops a run whose
model directory has no `.pt` files. They are no longer needed.
