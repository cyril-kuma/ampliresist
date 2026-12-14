#!/usr/bin/env bash
# Base counts at every covered position of one BAM, split by strand, with no
# variant caller in between. Stage 13 genotypes the panel markers from these.
#
# Usage: pileup_base_counts.sh <sorted.bam> > <stem>.base_counts.tsv
#
# -Q 0 -B: keep every base (ONT base qualities are not comparable to Illumina's,
#          and BAQ is meant for short reads). -d 0: no depth cap.
# --no-output-{ins,del,ends} twice: drop inserted bases, indel markers and the
#          read start/end marks (^ plus a MAPQ character, $), so only aligned
#          bases remain: upper case = forward strand, lower case = reverse,
#          '*' or '#' = deletion. No -f: without a reference every base prints
#          as itself instead of '.'/','.
set -euo pipefail
bam=$1
samtools mpileup -Q 0 -B -d 0 \
    --no-output-ins --no-output-ins --no-output-del --no-output-del --no-output-ends \
    "$bam" \
  | awk 'BEGIN { OFS = "\t"; print "chrom", "pos", "A", "C", "G", "T", "a", "c", "g", "t", "del" }
         { s = $5
           A = gsub(/A/, "", s); C = gsub(/C/, "", s); G = gsub(/G/, "", s); T = gsub(/T/, "", s)
           a = gsub(/a/, "", s); c = gsub(/c/, "", s); g = gsub(/g/, "", s); t = gsub(/t/, "", s)
           d = gsub(/[*#]/, "", s)
           print $1, $2, A, C, G, T, a, c, g, t, d }'
