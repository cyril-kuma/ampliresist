#!/usr/bin/env python3
"""bin/phase_k13_markers.py on synthetic reads with a known haplotype structure.

Reads are cut from the pipeline's own kelch13 CDS (assets/resources) with WHO marker
codons substituted, so each expected count is known by construction. Covers: mutants
in cis and in trans, an uncallable codon (deletion / insertion in the codon), a read
that stops short of a candidate, soft clips, two changes in one codon, and the BAM
reader against the SAM reader.
    python3 tests/test_k13_phasing.py
"""
import gzip
import os
import struct
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "bin"))
import phase_k13_markers as p  # noqa: E402

RES = os.path.join(HERE, "..", "assets", "resources")
MARKERS = p.load_markers(RES)
BY = {m["aa_change"]: m for m in MARKERS}
import csv  # noqa: E402
with open(os.path.join(RES, "k13_seq_annotated.csv")) as fh:
    REF = "".join(r["seq_ref"] for r in csv.DictReader(fh))
START, END = 1277, 2145            # the DRAG1 kelch13 amplicon, 1-based


def mutant_codon(change):
    m = BY[change]
    ref = REF[m["first"] - 1: m["first"] + 2]
    best = min((c for c, a in p.CODON.items() if a == m["mut_aa"]),
               key=lambda c: sum(x != y for x, y in zip(c, ref)))
    return m["first"], best


def make_read(mutants=(), start=START, end=END, cigar=None, edit=None):
    seq = list(REF[start - 1:end])
    for ch in mutants:
        first, codon = mutant_codon(ch)
        seq[first - start: first - start + 3] = list(codon)
    if edit:
        edit(seq)
    s = "".join(seq)
    return (0, start - 1, cigar or [("M", len(s))], s)


def sam_file(reads, path):
    with open(path, "w") as fh:
        for i, (flag, pos0, cigar, seq) in enumerate(reads):
            cg = "".join("%d%s" % (n, op) for op, n in cigar)
            fh.write("\t".join(["r%d" % i, str(flag), "k13", str(pos0 + 1), "60", cg,
                                "*", "0", "0", seq, "*"]) + "\n")


def bam_file(reads, path):
    body = b"BAM\1" + struct.pack("<i", 0) + struct.pack("<i", 1)
    body += struct.pack("<i", 4) + b"k13\0" + struct.pack("<i", len(REF))
    for i, (flag, pos0, cigar, seq) in enumerate(reads):
        name = ("r%d" % i).encode() + b"\0"
        cg = b"".join(struct.pack("<I", (n << 4) | p.CIGAR_OPS.index(op)) for op, n in cigar)
        code = [p.SEQ_NT16.index(c) for c in seq]
        code += [0] * (len(code) % 2)
        packed = bytes((code[j] << 4) | code[j + 1] for j in range(0, len(code), 2))
        rec = struct.pack("<iiBBHHHiiii", 0, pos0, len(name), 60, 0, len(cigar), flag, len(seq), -1, -1, 0)
        rec += name + cg + packed + b"\xff" * len(seq)
        body += struct.pack("<i", len(rec)) + rec
    with gzip.open(path, "wb") as fh:
        fh.write(body)


def phase(reads, tmp, as_bam=False):
    path = os.path.join(tmp, "x." + ("bam" if as_bam else "sam"))
    (bam_file if as_bam else sam_file)(reads, path)
    prefix = os.path.join(tmp, "out")
    p.main([path, "--sample", "s", "--prefix", prefix, "--resources", RES] + ([] if as_bam else ["--sam"]))
    rd = lambda suffix: list(csv.DictReader(open(prefix + suffix), delimiter="\t"))
    return rd(".k13_marker_support.tsv"), rd(".k13_haplotypes.tsv")


fails = 0
def check(name, cond, detail=""):
    global fails
    print(("PASS  " if cond else "FAIL  ") + name + ("" if cond else "  " + str(detail)))
    fails += 0 if cond else 1


with tempfile.TemporaryDirectory() as tmp:
    # 1. cis: 20 WT, 20 C580Y, 20 R539T+C580Y
    reads = [make_read() for _ in range(20)] + [make_read(["C580Y"]) for _ in range(20)] \
        + [make_read(["R539T", "C580Y"]) for _ in range(20)]
    sup, hap = phase(reads, tmp)
    h = {r["haplotype"]: int(r["reads"]) for r in hap}
    check("cis: haplotype counts", h == {"WT": 20, "C580Y": 20, "R539T+C580Y": 20}, h)
    check("cis: double mutant flagged as cis", {r["haplotype"]: r["cis_combination"] for r in hap}["R539T+C580Y"] == "TRUE")
    s = {r["aa_change"]: r for r in sup}
    check("marker support: C580Y 40 of 60", s["C580Y"]["mut_reads"] == "40" and s["C580Y"]["callable_reads"] == "60", s["C580Y"])
    check("marker support: untouched marker has no mutants", s["F446I"]["mut_reads"] == "0" and s["F446I"]["candidate"] == "FALSE")

    # 2. trans: the same two markers on different reads must never yield the double
    reads = [make_read(["R539T"]) for _ in range(15)] + [make_read(["C580Y"]) for _ in range(15)] \
        + [make_read() for _ in range(10)]
    sup, hap = phase(reads, tmp)
    h = {r["haplotype"]: int(r["reads"]) for r in hap}
    check("trans: no cis double reported", h == {"R539T": 15, "C580Y": 15, "WT": 10}, h)

    # 3. a deletion or insertion inside a candidate codon is uncallable, never wild type
    first, _ = mutant_codon("C580Y")
    off = first - START
    dele = (0, START - 1, [("M", off + 1), ("D", 1), ("M", END - START + 1 - off - 2)],
            REF[START - 1:first] + REF[first + 1:END])
    ins = (0, START - 1, [("M", off + 1), ("I", 1), ("M", END - START + 1 - off - 1)],
           REF[START - 1:first] + "A" + REF[first:END])
    reads = [make_read(["C580Y"]) for _ in range(20)] + [dele] * 7 + [ins] * 3
    sup, hap = phase(reads, tmp)
    s = {r["aa_change"]: r for r in sup}
    check("uncallable: 10 reads with an indel in codon 580", s["C580Y"]["uncallable_reads"] == "10" and s["C580Y"]["callable_reads"] == "20", s["C580Y"])
    check("uncallable: none given a haplotype", hap[0]["unphased_reads"] == "10" and hap[0]["phased_reads"] == "20", hap[0])

    # 4. soft clips are not aligned bases; a read that stops before codon 580 is unphased
    full = make_read(["C580Y"])
    short_len = first - START                                   # stops just before codon 580
    short = (0, START - 1, [("M", short_len)], full[3][:short_len])
    clip = (0, START - 1, [("S", 5), ("M", len(full[3]))], "ACGTA" + full[3])   # 5 clipped bases
    reads = [make_read(["C580Y"]) for _ in range(10)] + [short] * 4 + [clip] * 3
    sup, hap = phase(reads, tmp)
    check("partial read: counted unphased, not wild type", hap[0]["phased_reads"] == "13" and hap[0]["unphased_reads"] == "4" and hap[0]["haplotype"] == "C580Y", hap[0])

    # 5. secondary / supplementary / unmapped alignments are skipped
    bad = [(256, a, b, c) for _, a, b, c in [make_read(["C580Y"])]] * 5
    reads = [make_read() for _ in range(10)] + bad
    sup, hap = phase(reads, tmp)
    check("flags: secondary alignments ignored", hap[0]["reads_total"] == "10", hap[0])

    # 6. two changes in one codon read as one codon (C469Y and C469F are one codon)
    first469 = BY["C469Y"]["first"]
    def f469(seq, first=first469):
        seq[first - START: first - START + 3] = list("TAT")
    reads = [make_read(edit=f469) for _ in range(10)] + [make_read() for _ in range(10)]
    sup, hap = phase(reads, tmp)
    s = {r["aa_change"]: r for r in sup}
    check("one codon, two markers: Y counted, F not", s["C469Y"]["mut_reads"] == "10" and s["C469F"]["mut_reads"] == "0", (s["C469Y"], s["C469F"]))

    # 7. nothing above threshold: no haplotype table rows beyond a marker row
    sup, hap = phase([make_read() for _ in range(30)], tmp)
    check("clean sample: none_detected", hap[0]["haplotype"] == "none_detected" and hap[0]["reads_total"] == "30", hap)

    # 8. the BAM reader agrees with the SAM reader
    reads = [make_read(["R539T", "C580Y"]) for _ in range(8)] + [make_read() for _ in range(8)] + [dele] * 2
    a = phase(reads, tmp)
    b = phase(reads, tmp, as_bam=True)
    check("BAM and SAM readers agree", a == b and {r["haplotype"] for r in b[1]} == {"WT", "R539T+C580Y"}, (a[1], b[1]))

print("k13 phasing: %d failed" % fails)
sys.exit(1 if fails else 0)
