#!/usr/bin/env bash
# Refuse to pool the same flowcell twice.
#
#   verify_runs_distinct.sh <run>.fingerprint...   -> writes run_fingerprints.tsv
#
# Each input file is named <run_name>.fingerprint and holds one fingerprint (see
# run_fingerprint.sh). Identical fingerprints mean identical reads: pooling that
# flowcell twice pseudoreplicates every sample it carries and silently invalidates
# the cohort allele frequencies, and nothing downstream can detect it. Exit 1.
set -euo pipefail
[ "$#" -gt 0 ] || { echo "usage: verify_runs_distinct.sh <run>.fingerprint..." >&2; exit 2; }

out=run_fingerprints.tsv
printf 'run\tread_id_fingerprint\n' > "$out"
for f in "$@"; do
    b=$(basename "$f")
    printf '%s\t%s\n' "${b%.fingerprint}" "$(cat "$f")" >> "$out"
done

dupes=$(tail -n +2 "$out" | cut -f2 | sort | uniq -d)
if [ -n "$dupes" ]; then
    echo "ERROR: two or more runs in --input contain the SAME reads:" >&2
    for d in $dupes; do
        echo "  identical runs: $(awk -F'\t' -v h="$d" '$2==h {printf "%s ", $1}' "$out")" >&2
    done
    echo "" >&2
    echo "Pooling a flowcell twice pseudoreplicates every sample it carries and" >&2
    echo "invalidates the cohort allele frequencies. Fix --input and re-run." >&2
    exit 1
fi
echo "All $(tail -n +2 "$out" | wc -l | tr -d ' ') run(s) carry distinct reads."
