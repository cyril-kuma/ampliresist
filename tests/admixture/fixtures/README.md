# Fixture: real per-strand base counts

`real_base_counts.tsv.gz` holds the per-strand base counts of eight published dried blood
spots (Girgis et al. 2023, ENA PRJEB60231, flowcell DBS A, barcodes 01-08: runs ERR12030108
to ERR12030115), limited to the crt, dhfr, dhps, mdr1 and k13 amplicon windows.

They were made by `tests/admixture/donor_counts.py` (stage 07's minimap2 command in the
pipeline's image, then `bin/pileup_base_counts.sh`) from the reads fetched with
`tests/admixture/fetch_data.py --flowcell DBS_A --limit 8`, and cut to the windows with
`adm_windows()`. Columns: `run` (flowcell), `ont_barcode`, `gene`, `pos`, then `A C G T`
(forward strand) and `a c g t` (reverse strand). No read, sequence or personal data is in it.
