#!/usr/bin/env python3
"""Check kelch13 read phasing against a public two-clone mixture series.

Data: de Cesare et al. 2024, ENA / SRA PRJNA956048 (nanopore amplicons of P.
falciparum lab clones). Clonal controls CamWT, CamC580Y, CamR539T and CamI543T, and
CamC580Y + CamWT mixed at a nominal 0.1, 0.25, 0.5, 0.75 and 0.9 of CamC580Y, each
sequenced on two flowcells (`nomads8`, `nomads16`). Their amplicons are 3-4 kb with
other primers than the DRAG1 panel, and the reads are genomic: this tests the
phasing script on real nanopore reads of known composition, not the DRAG1 assay.

Steps: fetch each run's FASTQ from ENA (MD5 checked), align to the pipeline's kelch13
CDS with `minimap2 -ax map-ont --MD`, sort with samtools, run bin/phase_k13_markers.py,
then pass or fail against the nominal answer. minimap2 and samtools come from PATH,
or from the pipeline's container image through docker.

Expected, per sample:
  * clonal controls: the clone's marker is on >= 0.95 of callable reads (CamWT: none
    of the 23 markers is above 0.05);
  * mixtures: the share of callable codon-580 reads carrying Y is within --tolerance
    (default 0.10, absolute) of the nominal fraction, on each flowcell;
  * no cis combination of two markers is reported anywhere (no clone carries two).

Usage:  tests/k13_phasing_public/run_mixture_check.py --workdir <dir> [--outdir <dir>]
Python 3.8+ standard library only. Downloads about 0.6 GB.
"""
import argparse
import csv
import hashlib
import os
import shutil
import subprocess
import sys
import time
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
IMAGE = "ghcr.io/cyril-kuma/ampliresist-minimap2-samtools:2.31-1.25"
ENA = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA956048&result=read_run"
       "&fields=run_accession,sample_title,library_name,fastq_ftp,fastq_md5&format=tsv")
# sample_title -> (marker carried by the clone, nominal share of that marker)
CLONAL = {"CamWT": (None, 0.0), "CamC580Y": ("C580Y", 1.0),
          "CamR539T": ("R539T", 1.0), "CamI543T": ("I543T", 1.0)}
MIXTURES = {"CamC580Y+WT [%s]" % f: ("C580Y", float(f)) for f in ("0.1", "0.25", "0.5", "0.75", "0.9")}
EXPECT = dict(CLONAL, **MIXTURES)
REF = os.path.join(REPO, "assets/references/ref_genomes/target_gene_cds_seqs/ref_target_gene_cds_seq_k13.fasta")


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def align(work, run, bam):
    """minimap2 | samtools sort in `work`, locally or in the pipeline's container image."""
    shutil.copy(REF, os.path.join(work, "k13.fasta"))
    line = "minimap2 -ax map-ont --MD -t 4 k13.fasta %s.fastq.gz | samtools sort -o %s -" % (run, bam)
    if shutil.which("minimap2") and shutil.which("samtools"):
        subprocess.run(["sh", "-c", line], cwd=work, check=True)
    else:
        subprocess.run(["docker", "run", "--rm", "-v", work + ":/w", "-w", "/w", "--entrypoint", "sh",
                        IMAGE, "-c", line], check=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--outdir", default=None)
    ap.add_argument("--tolerance", type=float, default=0.10)
    a = ap.parse_args()
    work = os.path.abspath(a.workdir)
    out = os.path.abspath(a.outdir or os.path.join(work, "results"))
    os.makedirs(work, exist_ok=True)
    os.makedirs(out, exist_ok=True)

    rows = []
    with urllib.request.urlopen(ENA) as r:
        for row in csv.DictReader(r.read().decode().splitlines(), delimiter="\t"):
            if row["sample_title"] in EXPECT and row["fastq_ftp"]:
                rows.append(row)
    rows.sort(key=lambda r: (r["sample_title"], r["library_name"]))
    print("%d runs selected" % len(rows))

    results, failures = [], 0
    for row in rows:
        run, title = row["run_accession"], row["sample_title"]
        flow = row["library_name"].split("_")[0]
        fq = os.path.join(work, run + ".fastq.gz")
        if not (os.path.exists(fq) and md5(fq) == row["fastq_md5"]):
            for attempt in range(12):       # the archive drops long transfers and rate-limits
                try:
                    urllib.request.urlretrieve("http://" + row["fastq_ftp"].split(";")[0], fq)
                except OSError as e:
                    print("retry %s (%s)" % (run, e), flush=True)
                    time.sleep(10 * (attempt + 1))
                    continue
                if md5(fq) == row["fastq_md5"]:
                    break
            else:
                raise SystemExit("could not fetch %s with a matching MD5" % run)
        bam = os.path.join(work, run + ".k13.sorted.bam")
        if not os.path.exists(bam):
            align(work, run, os.path.basename(bam))
        sample = "%s_%s" % (flow, run)
        prefix = os.path.join(out, sample)
        subprocess.run([sys.executable, os.path.join(REPO, "bin/phase_k13_markers.py"), bam,
                        "--sample", sample, "--prefix", prefix], check=True)
        support = {r["aa_change"]: r for r in csv.DictReader(open(prefix + ".k13_marker_support.tsv"), delimiter="\t")}
        haps = list(csv.DictReader(open(prefix + ".k13_haplotypes.tsv"), delimiter="\t"))
        marker, nominal = EXPECT[title]
        frac = lambda m: float(support[m]["mut_fraction"])
        problems = []
        if marker is None:
            problems += ["%s at %.3f" % (m, frac(m)) for m in support if support[m]["mut_fraction"] != "NA" and frac(m) > 0.05]
            observed = max(frac(m) for m in support)
        else:
            observed = frac(marker)
            if title in CLONAL and observed < 0.95:
                problems.append("clone marker %s only %.3f" % (marker, observed))
            if title in MIXTURES and abs(observed - nominal) > a.tolerance:
                problems.append("observed %.3f vs nominal %.2f" % (observed, nominal))
            others = [m for m in support if m != marker and support[m]["mut_fraction"] != "NA" and frac(m) > 0.05]
            problems += ["spurious %s at %.3f" % (m, frac(m)) for m in others]
        problems += ["cis %s" % h["haplotype"] for h in haps if h["cis_combination"] == "TRUE"]
        failures += bool(problems)
        results.append({"sample": title, "flowcell": flow, "run": run, "marker": marker or "none",
                        "nominal": nominal, "observed": "%.3f" % observed,
                        "callable_reads": support[marker or "C580Y"]["callable_reads"],
                        "phased_reads": haps[0]["phased_reads"], "reads_total": haps[0]["reads_total"],
                        "verdict": "FAIL: " + "; ".join(problems) if problems else "PASS"})
        print(run, title, flow, results[-1]["observed"], results[-1]["verdict"])

    with open(os.path.join(out, "mixture_check.tsv"), "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(results[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(results)
    print("%d of %d samples failed" % (failures, len(results)))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
