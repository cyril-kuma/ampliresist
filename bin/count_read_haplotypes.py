#!/usr/bin/env python3
"""Count distinct haplotypes on single reads: a complexity-of-infection estimate that
does not use allele fractions.

P. falciparum is haploid in the host, so every read comes from one clone. Reads that
span several variable sites show which alleles travel together; the number of distinct
combinations, each supported by enough reads, is a lower bound on the clones present
(clones that carry the same alleles at all the sites cannot be told apart).

Library (imported by tests/coi_public/validate_read_haplotypes.py):
  read_alleles(records, sites)      one string of bases (one per site) for each read that has
                                    an aligned A, C, G or T at every site; a read that ends
                                    before a site, or has a deletion at one, is left out.
                                    Insertions between sites are ignored.
  count_haplotypes(alleles, ...)    (n_phased, {haplotype: reads}, n_distinct_supported)

A haplotype counts when it holds >= min_reads reads and >= min_frac of the phased reads,
so an occasional base error (a different haplotype at a few percent) is not a clone.
Standard library only.
"""
import gzip
import re
from collections import Counter

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def sam_records(path):
    """(reference, 0-based start, cigar, sequence) for each primary alignment of a SAM
    (plain or .gz); secondary, supplementary and unmapped records are skipped."""
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if line[0] == "@":
                continue
            f = line.split("\t", 10)
            flag = int(f[1])
            if flag & 0x904 or f[2] == "*" or f[5] == "*":
                continue
            yield f[2], int(f[3]) - 1, [(op, int(n)) for n, op in CIGAR_RE.findall(f[5])], f[9]


def bases_at(start0, cigar, seq, sites):
    """{site: base} for the sites inside aligned bases; a site in a deletion maps to '-'.
    sites: sorted 1-based reference positions."""
    want = set(sites)
    out = {}
    ref, q = start0 + 1, 0
    for op, n in cigar:
        if op in "M=X":
            for s in want.intersection(range(ref, ref + n)):
                out[s] = seq[q + s - ref].upper()
            ref += n
            q += n
        elif op in "DN":
            for s in want.intersection(range(ref, ref + n)):
                out[s] = "-"
            ref += n
        elif op in "IS":
            q += n
    return out


def read_alleles(records, sites):
    """For each read with an A, C, G or T at every site: the string of those bases."""
    sites = sorted(sites)
    haps = []
    for start0, cigar, seq in records:
        b = bases_at(start0, cigar, seq, sites)
        if len(b) == len(sites) and all(v in "ACGT" for v in b.values()):
            haps.append("".join(b[s] for s in sites))
    return haps


def count_haplotypes(haps, min_reads=10, min_frac=0.05):
    c = Counter(haps)
    n = len(haps)
    supported = {h: k for h, k in c.items() if k >= min_reads and k >= min_frac * n}
    return n, supported, len(supported)
