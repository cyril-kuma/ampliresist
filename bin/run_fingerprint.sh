#!/usr/bin/env bash
# Print a fingerprint of a run's reads: md5 of the first 2000 read IDs.
#
#   run_fingerprint.sh <reads.fastq.gz>...   (same order => same fingerprint)
#
# Read IDs are ONT UUIDs, unique per sequencing run, so hashing a sample of them
# identifies a run without hashing gigabytes of sequence. Only field 1 (the UUID)
# is hashed: the rest of the header carries runid=, start_time=, flow_cell_id= ...
# which a copied-and-relabelled flowcell will have rewritten, and hashing the
# whole line would make two copies of the same data look different.
set -euo pipefail
[ "$#" -gt 0 ] || { echo "usage: run_fingerprint.sh <reads.fastq.gz>..." >&2; exit 2; }

# `head` closes the pipe early, so an upstream stage may take SIGPIPE (141). That
# is expected here and must not fail the task, hence no pipefail for this line.
set +o pipefail
fp=$(gzip -dcf "$@" | awk 'NR % 4 == 1 { print $1 }' | head -n 2000 | md5sum | cut -d' ' -f1)
set -o pipefail
[ -n "$fp" ] || { echo "run_fingerprint.sh: could not fingerprint $*" >&2; exit 1; }
echo "$fp"
