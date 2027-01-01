#!/usr/bin/env python3
"""Check kelch13 read phasing against a public two-clone mixture series.

Data: de Cesare et al. 2024, ENA / SRA PRJNA956048 (nanopore amplicons of P.
falciparum lab clones). Clonal controls CamWT, CamC580Y, CamR539T and CamI543T, and
CamC580Y + CamWT mixed at a nominal 0.1, 0.25, 0.5, 0.75 and 0.9 of CamC580Y, each
sequenced on two flowcells (`nomads8`, `nomads16`). Their amplicons are 3-4 kb with
other primers than the DRAG1 panel, and the reads are genomic: this tests the
phasing script on real nanopore reads of known composition, not the DRAG1 assay.

Steps: fetch each run's FASTQ from ENA (MD5 checked), align to the pipeline's kelch13
CDS with `minimap2 -ax map-ont --MD`, sort with samtools, read the marker codons with
bin/phase_k13_markers.py, apply stage 13's kelch13 rules with run_level.R (needs Rscript),
then pass or fail against each clone's known marker. minimap2 and samtools come from PATH,
or from the pipeline's container image through docker.

Expected, per sample (required):
  * clonal controls: the clone's marker is on >= 0.85 of callable reads (CamWT: no marker
    is reported, i.e. none is phased; the largest marker share is printed as observed);
  * markers that every sample of a flowcell carries (run background, bin/_k13_phasing.R)
    are not reported, and no other marker and no cis combination of two markers is reported
    in any sample (no clone carries two). Each flowcell is treated as a run and each sample
    as a field sample of it; there is no negative control in this series;
  * the mixture shares are reproducible: the two flowcells agree within 0.05 for each
    nominal fraction, and the share rises with the nominal fraction.
Reported, not required: how close each mixture share is to its nominal fraction. The first
run of this check found the CamC580Y share 6 to 10 times lower in odds than nominal, the
same on both flowcells (0.01, 0.03, 0.09, 0.23, 0.57 for nominal 0.1 to 0.9), so the
nominal fractions are not a usable oracle for the reads' composition; see the table's
`odds_vs_nominal` column.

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


def series_failures(results):
    """The mixture series' own checks: flowcells agree within 0.05 and the share rises with nominal."""
    series, problems = {}, []
    for r in results:
        if r["sample"] in MIXTURES:
            series.setdefault(r["nominal"], {})[r["flowcell"]] = float(r["observed"])
    for nom, byflow in sorted(series.items()):
        if len(byflow) == 2 and abs(list(byflow.values())[0] - list(byflow.values())[1]) > 0.05:
            problems.append("FAIL replicate: nominal %.2f flowcells differ %s" % (nom, byflow))
    for flow in sorted({f for v in series.values() for f in v}):
        shares = [series[n][flow] for n in sorted(series) if flow in series[n]]
        if shares != sorted(shares):
            problems.append("FAIL not increasing with nominal on %s: %s" % (flow, shares))
    return problems


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--outdir", default=None)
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

    # 1. per run: fetch, align, read the marker codons on each read
    phasing = os.path.join(out, "phasing")
    os.makedirs(phasing, exist_ok=True)
    flows = {}
    meta = []
    for row in rows:
        run, title = row["run_accession"], row["sample_title"]
        flow = row["library_name"].split("_")[0]
        fq = os.path.join(work, run + ".fastq.gz")
        bam = os.path.join(work, run + ".k13.sorted.bam")
        for attempt in range(12):       # the archive drops long transfers and rate-limits
            if os.path.exists(bam) or (os.path.exists(fq) and md5(fq) == row["fastq_md5"]):
                break
            try:
                urllib.request.urlretrieve("http://" + row["fastq_ftp"].split(";")[0], fq)
            except OSError as e:
                print("retry %s (%s)" % (run, e), flush=True)
                time.sleep(10 * (attempt + 1))
        else:
            raise SystemExit("could not fetch %s with a matching MD5" % run)
        if not os.path.exists(bam):
            align(work, run, os.path.basename(bam))
        flows[flow] = flows.get(flow, 0) + 1
        barcode = "barcode%02d" % flows[flow]
        stem = "%s_%s_k13" % (flow, barcode)
        subprocess.run([sys.executable, os.path.join(REPO, "bin/phase_k13_markers.py"), bam,
                        "--sample", stem, "--prefix", os.path.join(phasing, stem)], check=True)
        meta.append({"run": flow, "ont_barcode": barcode, "sample_id": run, "role": "field",
                     "title": title, "accession": run})

    # 2. the run-level rules of stage 13, with each flowcell as a run and every sample a
    #    field sample of it (there is no negative control in this series)
    sheet = os.path.join(out, "samples.csv")
    with open(sheet, "w") as fh:
        w = csv.DictWriter(fh, fieldnames=["run", "ont_barcode", "sample_id", "role"], lineterminator="\n")
        w.writeheader()
        for m in meta:
            w.writerow({k: m[k] for k in w.fieldnames})
    subprocess.run(["Rscript", os.path.join(HERE, "run_level.R"), phasing, sheet, os.path.join(out, "k13")], check=True)
    sup = list(csv.DictReader(open(os.path.join(out, "k13_support.csv"))))
    haps = list(csv.DictReader(open(os.path.join(out, "k13_haplotypes.csv"))))

    # 3. judge each sample against the marker its clone carries
    results, failures = [], 0
    for m in meta:
        title = m["title"]
        marker, nominal = EXPECT[title]
        mine = [r for r in sup if r["sample_id"] == m["sample_id"]]
        by = {r["aa_change"]: r for r in mine}
        frac = lambda k: float(by[k]["mut_fraction"]) if by[k]["mut_fraction"] not in ("NA", "") else 0.0
        hs = [h for h in haps if h["sample_id"] == m["sample_id"]]
        problems = []
        if marker is None:
            observed = max((frac(k) for k in by), default=0.0)
            problems += ["%s above threshold" % k for k in by if by[k]["phased_marker"] == "TRUE"]
        else:
            observed = frac(marker)
            if title in CLONAL and observed < 0.85:
                problems.append("clone marker %s only %.3f" % (marker, observed))
            problems += ["spurious %s reported (%.3f)" % (k, frac(k)) for k in by
                         if k != marker and by[k]["phased_marker"] == "TRUE"]
        problems += ["cis %s" % h["haplotype"] for h in hs if h["cis_combination"] == "TRUE"]
        background = sorted({k for k in by if by[k]["run_background_marker"] == "TRUE"})
        failures += bool(problems)
        results.append({"sample": title, "flowcell": m["run"], "run": m["accession"], "marker": marker or "none",
                        "nominal": nominal, "observed": "%.3f" % observed,
                        "callable_reads": by[marker or "C580Y"]["callable_reads"],
                        "phased_reads": hs[0]["phased_reads"] if hs else "0",
                        "reads_total": hs[0]["reads_total"] if hs else "0",
                        "run_background_markers": ",".join(background) or "none",
                        "odds_vs_nominal": ("%.3f" % ((observed / max(1 - observed, 1e-9)) / (nominal / (1 - nominal)))) if title in MIXTURES else "NA",
                        "verdict": "FAIL: " + "; ".join(problems) if problems else "PASS"})
        print(m["accession"], title, m["run"], results[-1]["observed"], "background=" + results[-1]["run_background_markers"], results[-1]["verdict"], flush=True)

    series_problems = series_failures(results)
    for p in series_problems:
        print(p)

    with open(os.path.join(out, "mixture_check.tsv"), "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(results[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(results)
    print("%d of %d samples failed; %d series checks failed" % (failures, len(results), len(series_problems)))
    return 1 if failures or series_problems else 0


if __name__ == "__main__":
    sys.exit(main())
