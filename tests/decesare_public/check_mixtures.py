#!/usr/bin/env python3
"""Known-answer check of ama1 clone proportions on de Cesare et al. 2024 mock samples.

The mock samples are in-vitro mixtures of laboratory strains at published proportions
(Supplementary Table 2: "square parentheses enclose the proportion of the first strain
listed"). The answer comes from the reads and the paper alone, not from the pipeline:

  1. align each run's reads to the ama1 amplicon of assets/references with minimap2
     (primary alignments only) and count the bases at every reference position by
     walking the CIGAR in Python;
  2. from the four clonal runs (3D7, Dd2, GB4, HB3) take each clone's allele at the
     positions where it is the only clone with that base;
  3. in a mixture, a clone's estimated proportion is the median, over its private
     positions, of the fraction of reads that carry its allele.

What the published proportions can and cannot hold a caller to was measured on these runs,
not assumed: the reads do NOT recover them. 3D7 is under-counted against Dd2 by a roughly
constant factor of 3-4 in odds (nominal 0.5 reads as about 0.23), presumably amplification
bias of the long multiplex PCR. So the check asserts what does hold, and prints the bias:

  * clonal run: its own clone at >= --clonal (0.9) and every other clone below --floor
  * a clone that is not in a mixture is below --floor (0.06: 3D7's private alleles are seen
    in 5.3% of the clonal HB3 reads, so a minor clone below that cannot be told from noise)
  * a clone published at >= --detectable (0.2) is at or above --floor
  * across the 3D7+Dd2 series the estimated 3D7 proportion rises with the published one
  * a clone with fewer than 3 private ama1 positions (GB4 has 1) is "not estimable"; it
    cannot be detected or excluded, so the complexity of infection of a mock that has one is
    a lower bound and is printed as such

The pipeline has no ama1 caller; this check shows what an ama1 caller can be held to.
de Cesare's ama1 amplicon is part of NOMADS16 only. msp1 is not in their panel.

The check prints its measurements; the asserts are the list above.

Usage:
  tests/decesare_public/fetch_decesare.py --dest test_data_decesare
  tests/decesare_public/check_mixtures.py --data-dir test_data_decesare
Needs minimap2 on PATH, or docker (the pipeline's minimap2 image). Python 3.8+.
"""
import argparse
import csv
import os
import re
import shutil
import statistics
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
AMA1_FASTA = os.path.join(REPO, "assets/references/ref_genomes/PCR_amplicon_seqs/ref_amplicon_ama1.fasta")
IMAGE = "ghcr.io/cyril-kuma/ampliresist-minimap2-samtools:2.31-1.25"
CLONES = ["3D7", "Dd2", "GB4", "HB3"]
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def minimap2_command(ref, fastq, threads):
    args = ["minimap2", "-a", "-x", "map-ont", "--secondary=no", "-t", str(threads)]
    if shutil.which("minimap2"):
        return args + [ref, fastq]
    if not shutil.which("docker"):
        raise SystemExit("needs minimap2 on PATH or docker")
    mounts = []
    for p in (ref, fastq):
        d = os.path.dirname(os.path.abspath(p))
        if ["-v", "%s:%s:ro" % (d, d)] not in [mounts[i:i + 2] for i in range(0, len(mounts), 2)]:
            mounts += ["-v", "%s:%s:ro" % (d, d)]
    return ["docker", "run", "--rm"] + mounts + [IMAGE] + args + [os.path.abspath(ref), os.path.abspath(fastq)]


def count_bases(sam_lines):
    """{position: {base: reads}} from SAM text; primary alignments only, deletions not counted."""
    counts = {}
    for line in sam_lines:
        if line.startswith("@"):
            continue
        f = line.split("\t", 11)
        if int(f[1]) & 0x904 or f[2] == "*":
            continue
        pos, qpos, seq = int(f[3]), 0, f[9].upper()
        for n, op in CIGAR_RE.findall(f[5]):
            n = int(n)
            if op in "M=X":
                for i in range(n):
                    c = counts.setdefault(pos + i, {})
                    b = seq[qpos + i]
                    c[b] = c.get(b, 0) + 1
                pos += n
                qpos += n
            elif op in "DN":
                pos += n
            elif op in "IS":
                qpos += n
    return counts


def align(fastq, ref, threads):
    proc = subprocess.Popen(minimap2_command(ref, fastq, threads), stdout=subprocess.PIPE,
                            stderr=subprocess.DEVNULL, universal_newlines=True, bufsize=1 << 20)
    counts = count_bases(proc.stdout)
    if proc.wait() != 0:
        raise SystemExit("minimap2 failed on " + fastq)
    return counts


def clone_alleles(counts, min_depth, min_frac):
    """{position: base} where one base holds at least min_frac of a clonal run's reads."""
    out = {}
    for pos, c in counts.items():
        depth = sum(c.values())
        base = max(c, key=c.get)
        if depth >= min_depth and c[base] / depth >= min_frac:
            out[pos] = base
    return out


def private_alleles(alleles):
    """{clone: {position: base}}: positions where the clone's base differs from every other clone's.

    A position counts only when every clone has a call there, so a clone that is
    missing coverage cannot make another clone's base look private.
    """
    shared = set.intersection(*(set(a) for a in alleles.values()))
    out = {c: {} for c in alleles}
    for pos in sorted(shared):
        for c, a in alleles.items():
            if all(a[pos] != alleles[o][pos] for o in alleles if o != c):
                out[c][pos] = a[pos]
    return out


def estimate(counts, private, min_depth):
    """{clone: (proportion, number of private positions used)}; proportion is None without enough positions."""
    out = {}
    for c, positions in private.items():
        fr = []
        for pos, base in positions.items():
            cc = counts.get(pos, {})
            depth = sum(cc.values())
            if depth >= min_depth:
                fr.append(cc.get(base, 0) / depth)
        out[c] = (statistics.median(fr) if len(fr) >= 3 else None, len(fr))
    return out


def judge(expected, est, floor, clonal, detectable):
    """Problems for one sample. expected: {clone: proportion}; est from estimate()."""
    problems = []
    for c, (p, n) in sorted(est.items()):
        if p is None:
            continue                      # not estimable: reported by the caller, not judged
        if c in expected:
            if len(expected) == 1 and p < clonal:
                problems.append("%s: reads say %.3f for its own clonal run, need %.2f" % (c, p, clonal))
            elif len(expected) > 1 and expected[c] >= detectable and p < floor:
                problems.append("%s: published %.2f but reads say %.3f, below the noise floor %.2f"
                                % (c, expected[c], p, floor))
        elif p >= floor:
            problems.append("%s: reads say %.3f but it is not in the sample (noise floor %.2f)" % (c, p, floor))
    return problems


def series_problems(points):
    """points: [(published proportion of the first clone, estimated proportion)]; the estimate must rise."""
    pts = sorted(points)
    return ["estimate %.3f at published %.2f is not above %.3f at %.2f" % (b[1], b[0], a[1], a[0])
            for a, b in zip(pts, pts[1:]) if b[1] <= a[1]]


def odds(p):
    return p / (1 - p)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-dir", required=True)
    ap.add_argument("--samples", default=os.path.join(HERE, "samples.csv"))
    ap.add_argument("--reference", default=AMA1_FASTA)
    ap.add_argument("--floor", type=float, default=0.06, help="a clone below this is not in the sample")
    ap.add_argument("--clonal", type=float, default=0.9, help="a clonal run's own clone must be at least this")
    ap.add_argument("--detectable", type=float, default=0.2, help="published proportions at least this must be seen")
    ap.add_argument("--min-depth", type=int, default=100)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()

    with open(a.samples) as fh:
        rows = list(csv.DictReader(fh))
    counts = {}
    for r in rows:
        fq = os.path.join(a.data_dir, r["ena_run_accession"] + ".fastq.gz")
        if not os.path.isfile(fq):
            raise SystemExit("missing " + fq + "; run fetch_decesare.py")
        counts[r["ena_run_accession"]] = align(fq, a.reference, a.threads)
        sys.stderr.write("aligned %s %s\n" % (r["ena_run_accession"], r["sample_title"]))
    alleles = {}
    for r in rows:
        if r["clones"] in CLONES:
            alleles[r["clones"]] = clone_alleles(counts[r["ena_run_accession"]], a.min_depth, 0.8)
    if sorted(alleles) != sorted(CLONES):
        raise SystemExit("samples.csv needs a clonal run for each of " + ", ".join(CLONES))
    private = private_alleles(alleles)
    print("private ama1 positions per clone: " + ", ".join("%s %d" % (c, len(p)) for c, p in sorted(private.items())))

    failed, series, bias = 0, [], []
    for r in rows:
        names = r["clones"].split(";")
        props = [float(x) for x in r["proportions"].split(":")] if ":" in r["proportions"] else [float(r["proportions"])]
        est = estimate(counts[r["ena_run_accession"]], private, a.min_depth)
        problems = judge(dict(zip(names, props)), est, a.floor, a.clonal, a.detectable)
        if r["clones"] == "3D7;Dd2":
            e3 = est["3D7"][0]
            series.append((props[0], e3))
            if e3 is not None and 0 < e3 < 1:
                bias.append(odds(e3) / odds(props[0]))
        got = " ".join("%s=%s" % (c, "n/e" if p is None else "%.3f" % p) for c, (p, n) in sorted(est.items()))
        unest = [c for c, (p, n) in est.items() if p is None and c in names]
        print("%s  %-4s  %-18s %s  published %s" % (r["ena_run_accession"], "FAIL" if problems else "PASS",
                                                  r["sample_title"], got, r["proportions"]))
        if unest and len(names) > 1:
            present = sum(1 for c, (p, n) in est.items() if p is not None and p >= a.floor)
            print("        not estimable: %s; clones seen %d of %d published (a lower bound)"
                  % (", ".join(unest), present, len(names)))
        for p in problems:
            print("        " + p)
        failed += bool(problems)
    sp = series_problems(series)
    print("3D7+Dd2 series: %s" % ("estimate rises with the published proportion" if not sp else "FAIL"))
    for p in sp:
        print("        " + p)
    failed += bool(sp)
    if bias:
        print("3D7 odds, reads / published: median %.2f (range %.2f-%.2f)"
              % (statistics.median(bias), min(bias), max(bias)))
    print()
    if failed:
        print("RESULT: FAIL (%d problem group(s))" % failed)
        sys.exit(1)
    print("RESULT: PASS (all %d samples)" % len(rows))


if __name__ == "__main__":
    main()
