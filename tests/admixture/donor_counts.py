#!/usr/bin/env python3
"""Per-strand base counts for fetched reads, made exactly as the pipeline makes them.

For every FASTQ and each of the seven amplicon references this runs, in the pipeline's own
image (the container line of modules/local/07_minimap2_align.nf):

    minimap2 <ext.args of MINIMAP2_ALIGN in conf/modules.config> -t N ref.mmi reads.fastq.gz \\
        | samtools sort -o x.bam - ; samtools index x.bam      (stage 07)
    bin/pileup_base_counts.sh x.bam > <stem>.base_counts.tsv   (stage 12b)

with the index built as stage 06 builds it (minimap2 -x map-ont -d). Nothing is re-written:
the image, the arguments and the counting script are read from the pipeline's own files. The
output names follow the pipeline's, `<flowcell>_<barcode>_<gene>.base_counts.tsv`, so
bin/_panel_calls.R reads them unchanged.

Input is a folder laid out as <flowcell>/fastq_pass/<barcode>/*.fastq.gz: a fetch folder
written by fetch_data.py (--data) or any other (--fastq-dir, used for the synthetic parts).
No manifest is read; a FASTQ must be a real file, not a symlink, so the container can mount it.

  tests/admixture/donor_counts.py --data /data/admixture --out /data/admixture_counts
Use --runner local when minimap2 and samtools are on PATH, --runner docker (default) otherwise.
Python 3.8+ standard library only.
"""
import argparse
import csv
import glob
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))


def read(path):
    with open(os.path.join(REPO, path)) as fh:
        return fh.read()


def pipeline_settings():
    mod = read("modules/local/07_minimap2_align.nf")
    image = re.search(r'container\s+"\$\{params\.container_registry\}/([^"]+)"', mod).group(1)
    registry = re.search(r"container_registry\s*=\s*'([^']+)'", read("nextflow.config")).group(1)
    args = re.search(r"withName:\s*MINIMAP2_ALIGN\s*\{.*?ext\.args\s*=\s*'([^']*)'",
                     read("conf/modules.config"), re.S).group(1)
    idx = re.search(r"minimap2\s+(-x\s+\S+)\s+-t\s+\S+\s+-d", read("modules/local/06_minimap2_index.nf")).group(1)
    refs = {}
    with open(os.path.join(REPO, "assets/references/manifests/reference_manifest.csv")) as fh:
        for r in csv.DictReader(fh):
            refs[r["reference_id"]] = r["reference_path"]
    return {"image": registry + "/" + image, "align_args": args, "index_args": idx, "refs": refs}


def script(cfg, root, fastq, out_dir, stem_prefix, threads):
    """The shell script of one FASTQ; `root` is where the repo is mounted or lives."""
    lines = ["set -euo pipefail", "w=$(mktemp -d)", 'trap \'rm -rf "$w"\' EXIT',
             "export PATH=%s/bin:$PATH" % root]
    for gene, path in sorted(cfg["refs"].items()):
        ref = "%s/%s" % (root, path)
        stem = "%s_%s" % (stem_prefix, gene)
        lines += [
            "minimap2 %s -d $w/%s.mmi %s 2>/dev/null" % (cfg["index_args"], gene, ref),
            "minimap2 %s -t %d $w/%s.mmi %s 2>/dev/null | samtools sort -@ %d -o $w/%s.sorted.bam -"
            % (cfg["align_args"], threads, gene, fastq, threads, gene),
            "samtools index $w/%s.sorted.bam" % gene,
            "pileup_base_counts.sh $w/%s.sorted.bam > %s/%s.base_counts.tsv.part" % (gene, out_dir, stem),
            "mv %s/%s.base_counts.tsv.part %s/%s.base_counts.tsv" % (out_dir, stem, out_dir, stem)]
    return "\n".join(lines)


def run_one(cfg, runner, fastq, out_dir, stem_prefix, threads):
    done = all(os.path.exists("%s/%s_%s.base_counts.tsv" % (out_dir, stem_prefix, g)) for g in cfg["refs"])
    if done:
        return True
    os.makedirs(out_dir, exist_ok=True)
    if runner == "local":
        cmd = ["bash", "-c", script(cfg, REPO, fastq, out_dir, stem_prefix, threads)]
    else:
        fdir = os.path.dirname(os.path.abspath(fastq))
        cmd = ["docker", "run", "--rm", "-v", REPO + ":/repo:ro", "-v", fdir + ":/reads:ro",
               "-v", os.path.abspath(out_dir) + ":/out", cfg["image"], "bash", "-c",
               script(cfg, "/repo", "/reads/" + os.path.basename(fastq), "/out", stem_prefix, threads)]
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    if p.returncode:
        sys.stderr.write("FAILED %s: %s\n" % (stem_prefix, p.stdout[-400:]))
    else:
        sys.stderr.write("OK %s\n" % stem_prefix)
    return p.returncode == 0


def find_fastqs(fastq_dir):
    """(flowcell, barcode, path) for <dir>/<flowcell>/fastq_pass/<barcode>/*.fastq.gz."""
    out = []
    for p in sorted(glob.glob(os.path.join(fastq_dir, "*", "fastq_pass", "*", "*.fastq.gz"))):
        parts = p.split(os.sep)
        out.append((parts[-4], parts[-2], p))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--data", help="fetch folder written by fetch_data.py")
    g.add_argument("--fastq-dir", help="same layout, any reads (used for the synthetic read-level parts)")
    ap.add_argument("--out", required=True, help="where <flowcell>/<stem>.base_counts.tsv files go")
    ap.add_argument("--runner", choices=["docker", "local"], default="docker")
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--print-settings", action="store_true", help="show the image and arguments read from the pipeline, then stop")
    a = ap.parse_args()
    cfg = pipeline_settings()
    if a.print_settings:
        print("image=%s\nminimap2 index=%s\nminimap2 align=%s" % (cfg["image"], cfg["index_args"], cfg["align_args"]))
        return
    items = find_fastqs(a.data or a.fastq_dir)
    if not items:
        sys.exit("no FASTQ found under " + (a.data or a.fastq_dir))
    with ThreadPoolExecutor(a.jobs) as ex:
        res = list(ex.map(lambda it: run_one(cfg, a.runner, it[2], os.path.join(a.out, it[0]),
                                             "%s_%s" % (it[0], it[1]), a.threads), items))
    print("%d/%d FASTQs counted -> %s" % (sum(res), len(res), a.out))
    sys.exit(0 if all(res) else 1)


if __name__ == "__main__":
    main()
