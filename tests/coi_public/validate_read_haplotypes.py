#!/usr/bin/env python3
"""Check the read-level haplotype count against de Cesare et al. 2024's public mocks.

Data: ENA PRJNA956048 (Nature Communications 15:1436), MinION amplicon reads of laboratory
clones mixed in known number. tests/coi_public/samples.csv lists the runs: clonal 3D7, Dd2,
GB4 and HB3; the 2-, 3- and 4-clone mocks (3D7+Dd2, +GB4, +HB3), two runs each; and a
3D7+Dd2 series at known fractions. These are de Cesare's primers (3-4 kb amplicons) and
partly R9.4.1 chemistry, not the DRAG1 panel, so this supports the method and does not
replace a DRAG1 mixture series.

How: each run is aligned (minimap2, local or the pipeline's container image) to the
pipeline's amplicon references (ama1, msp2, csp, crt, dhfr, dhps, mdr1, k13). Per gene, the
variable sites are chosen WITHOUT the answer in `--blind` mode (positions where the second
base is >= --min-minor of the depth) or, by default, as the positions where the clonal runs
of the mock's own clones differ. Every read that spans all of a gene's sites gives one
haplotype; haplotypes with >= --min-reads reads and >= --min-frac of the phased reads count,
and the estimate is the largest count over genes (bin/count_read_haplotypes.py).

Required (exit status), known-sites mode: clonal runs give 1 and the 2-, 3-, 4-clone mocks
give 2, 3, 4. Known sites are taken from the clonal runs of the clones a mock is known to
contain, which a pipeline run can never do, so a pass here is an UPPER BOUND: it shows the reads
separate clones that are already known, and cannot justify wiring the count into the pipeline.
Only `--blind` (sites chosen from the sample's own reads) is a mode a pipeline run could use,
so the blind result is the one that gates wiring. Blind mode and the fraction series are
reported, never pass/fail.

Usage: tests/coi_public/validate_read_haplotypes.py --data DIR [--blind] [--threads N]
Python 3.8+ standard library; minimap2 on PATH or Docker.
"""
import argparse
import csv
import gzip
import hashlib
import os
import shutil
import subprocess
import sys
import time
import urllib.request
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "bin"))
import count_read_haplotypes as crh  # noqa: E402

GENES = ["ama1", "msp2", "csp", "crt", "dhfr", "dhps", "mdr1", "k13"]
IMAGE = "ghcr.io/cyril-kuma/ampliresist-minimap2-samtools:2.31-1.25"
ENA = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=%s&result=read_run"
       "&fields=fastq_ftp,fastq_md5&format=tsv")


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(acc, data):
    dest = os.path.join(data, acc + ".fastq.gz")
    if os.path.exists(os.path.join(data, acc + ".sam.gz")):
        return dest                  # already aligned; the reads are not needed again
    with urllib.request.urlopen(ENA % acc) as r:
        rec = list(csv.DictReader(r.read().decode().splitlines(), delimiter="\t"))[0]
    for attempt in range(12):
        if os.path.exists(dest) and md5(dest) == rec["fastq_md5"]:
            return dest
        try:
            urllib.request.urlretrieve("http://" + rec["fastq_ftp"].split(";")[0], dest)
        except OSError as e:
            print("retry %s (%s)" % (acc, e), flush=True)
            time.sleep(10 * (attempt + 1))
    sys.exit("could not fetch %s with a matching MD5" % acc)


def references(data):
    path, seqs = os.path.join(data, "amplicon_refs.fa"), {}
    with open(path, "w") as out:
        for g in GENES:
            src = os.path.join(REPO, "assets/references/ref_genomes/PCR_amplicon_seqs/ref_amplicon_%s.fasta" % g)
            seq = "".join(l.strip() for l in open(src) if not l.startswith(">") and l.strip()).upper()
            seqs[g] = seq
            out.write(">%s\n%s\n" % (g, seq))
    return seqs


def align(data, acc, threads):
    sam = os.path.join(data, acc + ".sam.gz")
    if not os.path.exists(sam):
        line = "minimap2 -ax map-ont --secondary=no -t %d amplicon_refs.fa %s.fastq.gz 2>/dev/null | gzip > %s.sam.gz.part" % (threads, acc, acc)
        if shutil.which("minimap2"):
            subprocess.run(["sh", "-c", line], cwd=data, check=True)
        else:
            subprocess.run(["docker", "run", "--rm", "-v", data + ":/w", "-w", "/w", "--entrypoint", "sh", IMAGE, "-c", line], check=True)
        os.replace(sam + ".part", sam)
    return sam


def load(sam):
    by_gene = {}
    for ref, start0, cigar, seq in crh.sam_records(sam):
        by_gene.setdefault(ref, []).append((start0, cigar, seq))
    return by_gene


def column_counts(recs, length):
    cols = [Counter() for _ in range(length + 2)]
    for start0, cigar, seq in recs:
        ref, q = start0 + 1, 0
        for op, n in cigar:
            if op in "M=X":
                for i in range(n):
                    cols[ref + i][seq[q + i].upper()] += 1
                ref += n; q += n
            elif op in "DN":
                ref += n
            elif op in "IS":
                q += n
    return cols


def fixed_bases(by_gene, seqs, min_dp):
    """(gene, pos) -> base for positions a clonal run fixes (major base >= 0.8, depth >= min_dp)."""
    out = {}
    for g, recs in by_gene.items():
        for pos, c in enumerate(column_counts(recs, len(seqs[g])), 0):
            dp = sum(v for k, v in c.items() if k in "ACGT")
            if dp >= min_dp:
                base, n = max(((k, v) for k, v in c.items() if k in "ACGT"), key=lambda kv: kv[1])
                if n / dp >= 0.8:
                    out[(g, pos)] = base
    return out


def blind_sites(recs, length, min_dp, min_minor):
    sites = []
    for pos, c in enumerate(column_counts(recs, length), 0):
        top = sorted(((v, k) for k, v in c.items() if k in "ACGT"), reverse=True)
        dp = sum(v for v, _ in top)
        if dp >= min_dp and len(top) > 1 and top[1][0] / dp >= min_minor:
            sites.append(pos)
    return sites


def estimate(by_gene, sites_by_gene, a):
    best, detail = 0, {}
    for g, sites in sites_by_gene.items():
        if not sites or g not in by_gene:
            continue
        haps = crh.read_alleles(by_gene[g], sites)
        n, supported, k = crh.count_haplotypes(haps, a.min_reads, a.min_frac)
        detail[g] = (len(sites), n, k)
        if n >= a.min_phased:
            best = max(best, k)
    return best, detail


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", required=True)
    ap.add_argument("--blind", action="store_true")
    ap.add_argument("--min-cov", type=int, default=50)
    ap.add_argument("--min-minor", type=float, default=0.15)
    ap.add_argument("--min-reads", type=int, default=10)
    ap.add_argument("--min-frac", type=float, default=0.05)
    ap.add_argument("--min-phased", type=int, default=50)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    data = os.path.abspath(a.data)
    os.makedirs(data, exist_ok=True)
    seqs = references(data)
    rows = list(csv.DictReader(open(os.path.join(HERE, "samples.csv"))))
    loaded = {}
    for r in rows:
        fetch(r["run_accession"], data)
        loaded[r["label"]] = load(align(data, r["run_accession"], a.threads))
    fixed = {r["label"]: fixed_bases(loaded[r["label"]], seqs, a.min_cov) for r in rows if r["role"] == "clonal"}

    print("mode: %s | min_reads %d | min_frac %.2f | min_phased %d" % (
        "blind" if a.blind else "known sites", a.min_reads, a.min_frac, a.min_phased))
    print("%-12s %-22s %-8s %-8s %s" % ("sample", "clones", "expected", "estimate", "per gene (sites/phased reads/haplotypes)"))
    bad = 0
    for r in rows:
        clones = r["clones"].split("+")
        by_gene = loaded[r["label"]]
        if a.blind:
            sites = {g: blind_sites(by_gene[g], len(seqs[g]), a.min_cov, a.min_minor) for g in by_gene}
        else:
            # A clonal run has no variable sites of its own: give it the sites where its clone
            # differs from 3D7 (or Dd2 for 3D7), so it is tested for a false second haplotype.
            ref_clones = clones if len(clones) > 1 else ([clones[0], "3D7"] if clones[0] != "3D7" else ["3D7", "Dd2"])
            known = set.intersection(*[set(fixed[c]) for c in ref_clones])
            known = {k for k in known if len({fixed[c][k] for c in ref_clones}) > 1}
            sites = {g: sorted(p for (gg, p) in known if gg == g) for g in by_gene}
        est, detail = estimate(by_gene, sites, a)
        required = r["role"] in ("clonal", "mock") and not a.blind
        ok = est == int(r["expected_coi"])
        note = ("PASS" if ok else "FAIL") if required else ("(reported) " + ("match" if ok else "differs"))
        bad += bool(required and not ok)
        print("%-12s %-22s %-8s %-8d %s  %s" % (r["label"], r["clones"], r["expected_coi"], est, note,
              " ".join("%s:%d/%d/%d" % (g, *d) for g, d in detail.items())), flush=True)
    print("RESULT:", ("FAIL (%d)" % bad if bad else "PASS") if not a.blind else "reported only")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
