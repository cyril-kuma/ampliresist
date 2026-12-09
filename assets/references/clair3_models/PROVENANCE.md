# Clair3 model — provenance

Variant calling (`modules/local/09a_clair3.nf`, `CLAIR3`) uses the model directory
`r1041_e82_400bps_sup_v430`, supplied to the container as a staged input channel
(the pinned `hkubal/clair3` image ships only R9.4.1 models, so the R10.4.1 model
must be provided separately).

| Field | Value |
|---|---|
| Model | `r1041_e82_400bps_sup_v430` |
| Chemistry / pore | R10.4.1, E8.2, 400 bps translocation |
| Basecalling | SUP (super-accurate), model version **v4.3.0** |
| Matches data basecalled with | `dna_r10.4.1_e8.2_400bps_sup@v4.3.0` |
| Files | `full_alignment.data-00000-of-00001`, `full_alignment.index`, `pileup.data-00000-of-00001`, `pileup.index` |
| Size | ~78 MB |
| Integrity | verify against the SHA-256 sums below |
| Clair3 container | as pinned in `modules/local/09a_clair3.nf` |

## Scientific compatibility

The model **must** match the basecaller chemistry and model version of the input
reads. This model is for R10.4.1/E8.2/400bps SUP v4.3.0 data. Using a mismatched
model (e.g. the R9.4.1 models bundled in the Clair3 image) silently degrades calls.
`main.nf` enforces that `--clair3_model` is set whenever `--variant_caller clair3`.

## Authoritative source & reproducible acquisition

Clair3 R10.4.1 models are published by Oxford Nanopore via **Rerio** and mirrored on
the Clair3 model zoo:

```bash
# Option A — ONT Rerio (authoritative)
git clone https://github.com/nanoporetech/rerio
python3 rerio/download_model.py --clair3 rerio/clair3_models/r1041_e82_400bps_sup_v430_model
# Option A without git: the URL the Rerio file points to (checked 2026-12-04)
curl -fLO https://cdn.oxfordnanoportal.com/software/analysis/models/clair3/r1041_e82_400bps_sup_v430.tar.gz
# archive SHA-256: cf982191c146f124d51f55b9272afcbed6bf29d89543c9e0518f68505afc6c7e
# Option B — Clair3 model zoo mirror
wget http://www.bio8.cs.hku.hk/clair3/clair3_models/r1041_e82_400bps_sup_v430.tar.gz
tar -xzf r1041_e82_400bps_sup_v430.tar.gz -C assets/references/clair3_models/
```

After obtaining the model, verify it before use (these sums are tracked here so a
fresh clone can validate a freshly downloaded model — the model binaries
themselves are git-ignored):

```
cad82f0fac02a558e5690da45e46796dcb33a4b2725554404a65f9c94bc8bf0f  full_alignment.data-00000-of-00001
e9b7b0b79976e52970406484b4e88cb21114a57a7dd14ea08309b5eb051d3d32  full_alignment.index
177c921e0dd34e3f3780c76042ddca146ca37b767721d3074fac6c66a1489bc1  pileup.data-00000-of-00001
6d2a0f114a4a4018c25031d190def1d7a5f0371b2d42f349b36ea3ecd526b647  pileup.index
```

PyTorch conversion for Clair3 2.x (HKU, `https://www.bio8.cs.hku.hk/clair3/clair3_models_rerio_pytorch/r1041_e82_400bps_sup_v430/`,
downloaded 2026-12-04 and again 2026-12-09, same sums). On the PC's k13 reads, Clair3 2.0.6 with
these gave calls identical to Clair3 1.0.10 with the TensorFlow files (6/6 records, same QUAL and GT):

```
235bbde32c675bf09032a2bd410f63e521ee36e0a2ab70b9bdc1988dfe768f87  full_alignment.pt
806d7439555c157f3b75f2d7fb317c15985a2be6562184bb734c72aaf68d0287  pileup.pt
```

Verify with `cd r1041_e82_400bps_sup_v430 && sha256sum -c ../PROVENANCE.sha256`
(or check each hash manually). To use your own model directory (e.g. a different
chemistry), pass `--clair3_model <dir>`; preflight checks that each network's
`.index` and all of its `.data-*-of-N` shards exist (shard counts differ between models).

**Redistribution:** the model binaries are git-ignored and not shipped with the
repository; only this provenance file and the checksums are tracked. A model
downloaded from the ONT CDN on 2026-12-04 matched all four checksums above.

## Second model: `r1041_e82_400bps_sup_g615` (Guppy-era R10.4.1 data)

For reads basecalled with Guppy 6.x SUP on R10.4.1/E8.2/400 bps (no Dorado
v4.x model): for example the published DRAG1 dried-blood-spot data (Girgis et al.
2023, ENA PRJEB60231), basecalled with Guppy 6.3.9 SUP. Use it with
`--clair3_model assets/references/clair3_models/r1041_e82_400bps_sup_g615`.
Its TensorFlow weights come in **two** shards per network.

```bash
curl -fLO https://cdn.oxfordnanoportal.com/software/analysis/models/clair3/r1041_e82_400bps_sup_g615.tar.gz
# archive SHA-256 (downloaded 2026-12-05): a3a7d35008dfb18343f96d13b87179385c424873626a73c93d2ee4cf4f2e7d31
tar -xzf r1041_e82_400bps_sup_g615.tar.gz -C assets/references/clair3_models/
```

```
1a6f258041975b7272b9e7144fd91d64615400bcbf264fe4971cfb56797fea2c  full_alignment.data-00000-of-00002
922eac034b2a89d600f1b413c81c380fa93a83b7283880bbbca8079e8a86ce5d  full_alignment.data-00001-of-00002
695f760ce4adac844166793aec7e09b0a7861c2717e0729a38de8b7e28c0d15f  full_alignment.index
be72bf2a2c2ab026c35bda0af7885e1a8a41dd2ffc0398e3a15f856c3e4b54d4  pileup.data-00000-of-00002
26304a3f30e0b9babe52390ae48f0743e91eb499cb0d473b082f3236157c5b2f  pileup.data-00001-of-00002
3f8757e6742c160cf6d3ed502c69d69dfd28d6152acb7bccf875a2ee47fd6a6e  pileup.index
```

PyTorch conversion for Clair3 2.x (HKU, `https://www.bio8.cs.hku.hk/clair3/clair3_models_rerio_pytorch/r1041_e82_400bps_sup_g615/`, downloaded 2026-12-05):

```
e250f4ffddac532db0e351c2a1687c323955fd1eabc36ec52bb7536f22900188  full_alignment.pt
295d1306d568066559d1d0642359fd8e693d4b3e268eb2c215f83dca4f9800f9  pileup.pt
```
