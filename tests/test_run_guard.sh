#!/usr/bin/env bash
# Tests for the duplicate-flowcell guard (bin/run_fingerprint.sh +
# bin/verify_runs_distinct.sh). Self-contained: synthetic FASTQs, no containers.
#   tests/test_run_guard.sh
set -uo pipefail
HERE="$(cd "$(dirname "$0")/.." && pwd)"
FP="$HERE/bin/run_fingerprint.sh"; VR="$HERE/bin/verify_runs_distinct.sh"
TMP="$(mktemp -d)"; trap 'rm -rf "$TMP"' EXIT
pass=0; fail=0
ok(){ echo "  PASS: $1"; pass=$((pass+1)); }
no(){ echo "  FAIL: $1"; fail=$((fail+1)); }

# mkfq <file> <runid> <n> <uuid-prefix>: n reads, header carries run-specific fields.
mkfq(){ local f="$1" runid="$2" n="$3" pre="$4" i
        for ((i=1;i<=n;i++)); do
          printf '@%s-%04d runid=%s start_time=2026-01-0%d flow_cell_id=%s\nACGT\n+\nIIII\n' \
            "$pre" "$i" "$runid" $((i%9+1)) "$runid"; done | gzip > "$f"; }

mkfq "$TMP/a.fastq.gz" RUN_A 3000 uuidA
mkfq "$TMP/a_copy.fastq.gz" RUN_A_RELABELLED 3000 uuidA   # same reads, rewritten headers
mkfq "$TMP/b.fastq.gz" RUN_B 3000 uuidB

fa=$("$FP" "$TMP/a.fastq.gz"); fc=$("$FP" "$TMP/a_copy.fastq.gz"); fb=$("$FP" "$TMP/b.fastq.gz")
[ -n "$fa" ] && [ "$fa" = "$fc" ] && ok "relabelled copy of a flowcell has the same fingerprint" \
  || no "relabelled copy fingerprint differs ($fa vs $fc)"
[ "$fa" != "$fb" ] && ok "different flowcells have different fingerprints" || no "distinct runs collide"

W="$TMP/w"; mkdir -p "$W"; cd "$W" || exit 1
echo "$fa" > RUN_1.fingerprint; echo "$fb" > RUN_2.fingerprint
if out=$("$VR" RUN_1.fingerprint RUN_2.fingerprint 2>err); then
  grep -q "2 run(s) carry distinct reads" <<<"$out" && [ -s run_fingerprints.tsv ] \
    && ok "distinct runs pass" || no "distinct pass output wrong: $out"
else no "distinct runs wrongly rejected: $(cat err)"; fi

echo "$fa" > RUN_3.fingerprint
if "$VR" RUN_1.fingerprint RUN_2.fingerprint RUN_3.fingerprint >/dev/null 2>err; then
  no "same flowcell twice NOT rejected"
else grep -q "SAME reads" err && grep -q "RUN_1" err && grep -q "RUN_3" err \
  && ok "same flowcell twice aborts, naming both runs" || no "wrong message: $(cat err)"; fi

echo "TOTAL: $pass passed, $fail failed"; [ "$fail" -eq 0 ]
