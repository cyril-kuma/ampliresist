#!/usr/bin/env bash
# Builds a tiny synthetic fixture for `nextflow run . -stub-run` (CI wiring check).
# Two runs x one barcode, empty-ish FASTQs, placeholder Clair3 model files and an
# empty .xlsx. Nothing here is study data; stub tasks never read the contents.
#   tests/make_stub_fixture.sh <outdir>
set -euo pipefail
OUT="${1:?usage: make_stub_fixture.sh <outdir>}"
mkdir -p "$OUT"; OUT="$(cd "$OUT" && pwd)"
{ echo "run_name,sequencing_dir,sequencing_summary"
  for r in RUN_A RUN_B; do
    d="$OUT/$r/flow_$r"; mkdir -p "$d/fastq_pass/barcode01"
    printf '@r1 runid=%s\nACGTACGT\n+\nIIIIIIII\n' "$r" | gzip > "$d/fastq_pass/barcode01/reads.fastq.gz"
    : > "$d/sequencing_summary_$r.txt"
    echo "$r,$d,$d/sequencing_summary_$r.txt"
  done; } > "$OUT/runs.csv"
mkdir -p "$OUT/clair3_model"; : > "$OUT/clair3_model/pileup.pt"; : > "$OUT/clair3_model/full_alignment.pt"
: > "$OUT/samplesheet.xlsx"
echo "fixture ready in $OUT"
