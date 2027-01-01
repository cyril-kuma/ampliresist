#!/usr/bin/env python3
"""bin/count_read_haplotypes.py on reads with a known number of clones.
    python3 tests/test_count_read_haplotypes.py"""
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "bin"))
import count_read_haplotypes as c  # noqa: E402

random.seed(7)
REF = "".join(random.choice("ACGT") for _ in range(400))
SITES = [50, 120, 200, 310]


def clone(alleles):
    s = list(REF)
    for pos, b in zip(SITES, alleles):
        s[pos - 1] = b
    return "".join(s)


def reads(mix, n_per, err=0.0):
    out = []
    for alleles, share in mix:
        for _ in range(int(n_per * share)):
            s = list(clone(alleles))
            for i in range(len(s)):
                if random.random() < err:
                    s[i] = random.choice("ACGT")
            out.append((0, [("M", len(s))], "".join(s)))
    return out


fails = 0
def check(name, got, want):
    global fails
    ok = got == want
    print(("PASS  " if ok else "FAIL  ") + name + ("" if ok else "  got %r want %r" % (got, want)))
    fails += not ok


def k(recs, **kw):
    return c.count_haplotypes(c.read_alleles(recs, SITES), **kw)[2]


A, B, C, D = "ACGT", "GTAC", "CATG", "TGCA"
check("one clone", k(reads([(A, 1)], 300)), 1)
check("one clone with 2% base error", k(reads([(A, 1)], 600, err=0.02)), 1)
check("two clones, 50:50", k(reads([(A, .5), (B, .5)], 600, err=0.02)), 2)
check("two clones, 90:10 (still counted)", k(reads([(A, .9), (B, .1)], 600, err=0.02)), 2)
check("four clones, equal shares", k(reads([(A, .25), (B, .25), (C, .25), (D, .25)], 800, err=0.02)), 4)
# recombinant-looking haplotypes are reported as haplotypes, never merged into clones by fraction
check("a site shared by every clone cannot separate them", c.count_haplotypes(c.read_alleles(
    reads([("AAGT", .5), ("AAGT", .5)], 200), SITES))[2], 1)
# reads that do not span every site, or that delete one, give no haplotype
short = [(0, [("M", 150)], REF[:150])] * 50
dele = [(0, [("M", 199), ("D", 1), ("M", 200)], REF[:199] + REF[200:])] * 50
check("partial and deleted reads are unphased", len(c.read_alleles(short + dele, SITES)), 0)
print("read haplotypes: %d failed" % fails)
sys.exit(1 if fails else 0)
