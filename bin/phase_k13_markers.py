#!/usr/bin/env python3
"""Read the kelch13 WHO marker codons on single reads.

One kelch13 amplicon read spans every WHO marker codon (P441L .. A675V), so the alleles
that sit on the same molecule can be read off the read itself, with no phasing tool.
This script does the read-level part: for each read, the amino acid at every marker
codon. Which markers may be reported, and the haplotypes, are decided across a whole run
by bin/_k13_phasing.R (stage 13), because a per-barcode rule cannot see a marker that
every sample of a run carries at a similar fraction (docs/k13_who_framework_note.md).

Input : a BAM (or SAM text, `--sam`) of reads aligned to the kelch13 CDS reference,
        so reference positions are CDS positions.
Output: two files.
  <prefix>.k13_marker_support.tsv   per WHO marker: reads with a callable codon, reads
                                    carrying the reference / the marker amino acid /
                                    another amino acid, and the marker's share.
  <prefix>.k13_read_codons.tsv.gz   one row per read, one column per marker codon
                                    (c441 ...): the read's amino acid, or "-" when the
                                    codon is not callable on that read.

Rules.
  * Secondary, supplementary and unmapped alignments are skipped (flag 0x904).
  * A codon is callable on a read only if its three reference positions are all
    aligned bases: a deletion or an insertion inside the codon makes it uncallable
    on that read. Uncallable is never counted as reference.
  * The amino acid is the read's own codon translated (standard code), so two
    changes in one codon are read as one codon.

Standard library only.
"""
import argparse
import csv
import gzip
import os
import struct
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_RESOURCES = os.path.join(HERE, "..", "assets", "resources")
CIGAR_OPS = "MIDNSHP=X"
_B = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: _AA[16 * i + 4 * j + k]
         for i, a in enumerate(_B) for j, b in enumerate(_B) for k, c in enumerate(_B)}
SEQ_NT16 = "=ACMGRSVTWYHKDBN"


def load_markers(resources):
    """WHO catalogue rows with codon number and reference codon from the annotated CDS."""
    ref_base = {}
    with open(os.path.join(resources, "k13_seq_annotated.csv")) as fh:
        for r in csv.DictReader(fh):
            ref_base[int(r["pos"])] = r["seq_ref"]
    markers = []
    with open(os.path.join(resources, "k13_who_artemisinin_partial_resistance_markers.csv")) as fh:
        for r in csv.DictReader(fh):
            ref_aa, codon, mut_aa = r["aa_change"][0], int(r["aa_change"][1:-1]), r["aa_change"][-1]
            first = 3 * (codon - 1) + 1
            ref_codon = "".join(ref_base[first + i] for i in range(3))
            if CODON[ref_codon] != ref_aa:
                raise SystemExit("%s: the reference codon %s encodes %s"
                                 % (r["aa_change"], ref_codon, CODON[ref_codon]))
            markers.append({"aa_change": r["aa_change"], "classification": r["classification"],
                            "codon": codon, "first": first, "ref_aa": ref_aa, "mut_aa": mut_aa})
    return markers


def read_bam(path):
    """Yield (flag, pos0, cigar[(op, len)], seq_getter) from a BAM, stdlib only."""
    with gzip.open(path, "rb") as fh:
        if fh.read(4) != b"BAM\1":
            raise SystemExit(path + " is not a BAM file")
        fh.read(struct.unpack("<i", fh.read(4))[0])
        for _ in range(struct.unpack("<i", fh.read(4))[0]):
            fh.read(struct.unpack("<i", fh.read(4))[0])
            fh.read(4)
        while True:
            head = fh.read(4)
            if len(head) < 4:
                return
            rec = fh.read(struct.unpack("<i", head)[0])
            ref_id, pos, l_name, _mapq, _bin, n_cigar, flag, l_seq = struct.unpack_from("<iiBBHHHi", rec, 0)
            off = 32 + l_name
            cigar = []
            for v in struct.unpack_from("<%dI" % n_cigar, rec, off):
                cigar.append((CIGAR_OPS[v & 15], v >> 4))
            off += 4 * n_cigar
            packed = rec[off: off + (l_seq + 1) // 2]

            def base(i, packed=packed):
                b = packed[i >> 1]
                return SEQ_NT16[(b >> 4) if i % 2 == 0 else (b & 15)]
            yield flag, pos, cigar, base


def read_sam(path):
    import re
    pat = re.compile(r"(\d+)([MIDNSHP=X])")
    with open(path) as fh:
        for line in fh:
            if line.startswith("@"):
                continue
            f = line.rstrip("\n").split("\t")
            seq = f[9]
            cigar = [(op, int(n)) for n, op in pat.findall(f[5])] if f[5] != "*" else []
            yield int(f[1]), int(f[3]) - 1, cigar, (lambda i, seq=seq: seq[i])


def codon_calls(record, markers):
    """{first_pos: codon string or None} for every marker codon fully inside the alignment."""
    flag, pos0, cigar, base = record
    if flag & 0x904 or not cigar:
        return None
    wanted = {}
    for m in markers:
        for i in range(3):
            wanted[m["first"] + i] = None          # 1-based CDS position -> base
    inserted = set()                                # ref positions followed by an insertion
    ref, q = pos0 + 1, 0
    for op, n in cigar:
        if op in "M=X":
            for k in range(n):
                if ref + k in wanted:
                    wanted[ref + k] = base(q + k)
            ref += n
            q += n
        elif op == "I":
            inserted.add(ref - 1)
            q += n
        elif op in "DN":
            ref += n
        elif op == "S":
            q += n
    calls = {}
    for m in markers:
        f = m["first"]
        bases = [wanted[f], wanted[f + 1], wanted[f + 2]]
        if None in bases or f in inserted or (f + 1) in inserted:
            calls[f] = None
        else:
            calls[f] = "".join(bases).upper()
    return calls


def read_aas(records, markers):
    """One dict {codon number: amino acid or None} per usable read."""
    codons = sorted({m["codon"] for m in markers})
    first = {m["codon"]: m["first"] for m in markers}
    for rec in records:
        calls = codon_calls(rec, markers)
        if calls is None:
            continue
        row = {}
        for c in codons:
            cod = calls[first[c]]
            row[c] = CODON.get(cod) if cod and "N" not in cod else None
        yield row


def support_table(rows, markers):
    stats = {m["aa_change"]: Counter() for m in markers}
    for row in rows:
        for m in markers:
            aa = row[m["codon"]]
            s = stats[m["aa_change"]]
            if aa is None:
                s["uncallable"] += 1
            elif aa == m["ref_aa"]:
                s["ref"] += 1
            elif aa == m["mut_aa"]:
                s["mut"] += 1
            else:
                s["other"] += 1
    return stats


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("alignment", help="BAM of reads aligned to the kelch13 CDS (SAM with --sam)")
    ap.add_argument("--sample", required=True)
    ap.add_argument("--prefix", required=True, help="output path prefix")
    ap.add_argument("--resources", default=DEFAULT_RESOURCES)
    ap.add_argument("--sam", action="store_true")
    a = ap.parse_args(argv)

    markers = load_markers(a.resources)
    records = read_sam(a.alignment) if a.sam else read_bam(a.alignment)
    rows = list(read_aas(records, markers))
    stats = support_table(rows, markers)

    with open(a.prefix + ".k13_marker_support.tsv", "w") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "aa_change", "classification", "reads_total", "callable_reads",
                    "ref_reads", "mut_reads", "other_reads", "uncallable_reads", "mut_fraction"])
        for m in markers:
            s = stats[m["aa_change"]]
            c = s["ref"] + s["mut"] + s["other"]
            w.writerow([a.sample, m["aa_change"], m["classification"], len(rows), c, s["ref"],
                        s["mut"], s["other"], s["uncallable"], "%.4f" % (s["mut"] / c) if c else "NA"])
    codons = sorted({m["codon"] for m in markers})
    with gzip.open(a.prefix + ".k13_read_codons.tsv.gz", "wt") as out:
        out.write("\t".join("c%d" % c for c in codons) + "\n")
        for row in rows:
            out.write("\t".join(row[c] or "-" for c in codons) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
