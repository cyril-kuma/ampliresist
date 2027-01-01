#!/usr/bin/env bash
# Wiring test: `nextflow run . -stub-run` on a synthetic fixture, plus the
# preflight failures that must stop a run before any compute. Needs only Nextflow
# and Java; no containers, no study data. Proves channel/join/parameter wiring,
# not variant-call accuracy.
#   tests/test_stub_run.sh
set -uo pipefail
HERE="$(cd "$(dirname "$0")/.." && pwd)"
TMP="$(mktemp -d)"; trap 'rm -rf "$TMP"' EXIT
pass=0; fail=0
ok(){ echo "  PASS: $1"; pass=$((pass+1)); }
no(){ echo "  FAIL: $1"; fail=$((fail+1)); }

"$HERE/tests/make_stub_fixture.sh" "$TMP/fx" >/dev/null || exit 1
FX="$TMP/fx"; mkdir -p "$TMP/w"; cd "$TMP/w" || exit 1
nf(){ nextflow run "$HERE" -stub-run -ansi-log false --min_barcode_dir_size 1 \
        --samplesheet "$FX/samplesheet.xlsx" --clair3_model "${CLAIR3_MODEL:-$FX/clair3_model}" "$@"; }

# 1. happy path: two flowcells pooled into one cohort, every stage publishes
if nf --input "$FX/runs.csv" --outdir "$TMP/w/out" >log1 2>&1; then
  ok "stub run completes"
  for d in 01_qc 02_coverage 03_variants 04_resistance pipeline_info; do
    [ -d "$TMP/w/out/$d" ] && ok "published $d" || no "missing output dir $d"
  done
  compgen -G "$TMP/w/out/03_variants/*/vcf/*.vcf.gz" >/dev/null && ok "published bgzipped VCFs" || no "no published vcf.gz"
  compgen -G "$TMP/w/out/03_variants/*/*_per_call.tsv" >/dev/null && ok "published per-call tables" || no "no per-call table"
  compgen -G "$TMP/w/out/03_variants/*/vcf_unzipped" >/dev/null && no "vcf_unzipped published" || ok "plain VCFs not published"
  compgen -G "$TMP/w/out/04_resistance/06_k13_phasing/*.k13_haplotypes.tsv" >/dev/null && ok "published kelch13 phasing tables" || no "no kelch13 phasing table"
  grep -q "DRUG_RESISTANCE:SUMMARY_TABLES" log1 && ok "stage 15 (summary plots) ran" || no "stage 15 did not run"
else no "stub run failed"; tail -30 log1; fi

# 2. preflight: duplicate run_name must abort before any task is submitted
{ cat "$FX/runs.csv"; sed -n 2p "$FX/runs.csv"; } > "$TMP/dup.csv"
if nf --input "$TMP/dup.csv" --outdir "$TMP/w/o2" >log2 2>&1; then no "duplicate run_name accepted"
else grep -q "duplicate run_name" log2 && ok "duplicate run_name rejected" || no "wrong error for duplicate run_name"; fi

# 3. preflight: a Clair3 model without PyTorch weights must abort
mkdir "$TMP/badmodel"
if CLAIR3_MODEL="$TMP/badmodel" nf --input "$FX/runs.csv" --outdir "$TMP/w/o3" >log3 2>&1; then no "empty Clair3 model accepted"
else grep -q "Clair3 model file missing" log3 && ok "empty Clair3 model rejected" || no "wrong error for Clair3 model"; fi

# 4. cross-parameter rule: drug_resistance needs clair3
if nf --input "$FX/runs.csv" --variant_caller freebayes --outdir "$TMP/w/o4" >log4 2>&1; then no "freebayes + drug_resistance accepted"
else grep -q "needs --variant_caller clair3" log4 && ok "freebayes + drug_resistance rejected" || no "wrong error for caller rule"; fi

# 5. schema: unknown value for a constrained parameter
if nf --input "$FX/runs.csv" --variant_caller nonsense --outdir "$TMP/w/o5" >log5 2>&1; then no "invalid variant_caller accepted"
else grep -Eq -- "--variant_caller.*nonsense" log5 && ok "schema rejects invalid variant_caller" || no "wrong error for invalid variant_caller"; fi

echo "stub-run: $pass passed, $fail failed"; [ "$fail" -eq 0 ]
