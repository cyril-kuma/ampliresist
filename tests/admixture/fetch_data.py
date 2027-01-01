#!/usr/bin/env python3
"""Fetch the manifest's runs with the public test's fetcher (md5 + read/base-count checks, ENA
first, NCBI as the fallback). Files land where the pipeline expects them, one folder per
flowcell:  <dest>/<flowcell>/fastq_pass/<barcode>/<run accession>.fastq.gz

Select what to fetch with --study, --flowcell (repeatable), --kind and --limit (per flowcell).
Re-running skips files that are already verified. Nothing here is committed.

Usage:
  tests/admixture/fetch_data.py --dest /data/admixture --study PRJEB60231
  tests/admixture/fetch_data.py --dest /data/admixture --flowcell DBS_A --limit 8
Python 3.8+ standard library only.
"""
import argparse
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "drag1_public"))
import fetch_test_data as ft  # noqa: E402


def load(manifest, study=None, flowcells=None, kinds=None, limit=None):
    with open(manifest, newline="") as fh:
        rows = list(csv.DictReader(fh))
    out, per = [], {}
    for r in rows:
        if study and r["study"] != study:
            continue
        if flowcells and r["flowcell"] not in flowcells:
            continue
        if kinds and r["donor_kind"] not in kinds:
            continue
        per[r["flowcell"]] = per.get(r["flowcell"], 0) + 1
        if limit and per[r["flowcell"]] > limit:
            continue
        out.append(r)
    return out


def as_sample(r):
    """A manifest row in the shape fetch_test_data.fetch_sample expects."""
    return {"sample_id": r["sample_label"], "run_name": r["flowcell"], "barcode": r["barcode"],
            "ena_run_accession": r["run_accession"], "fastq_md5": r["fastq_md5"],
            "read_count": r["read_count"], "base_count": r["base_count"]}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", default=os.path.join(HERE, "manifest.csv"))
    ap.add_argument("--dest", required=True)
    ap.add_argument("--study", choices=["PRJEB60231", "PRJNA956048"])
    ap.add_argument("--flowcell", action="append")
    ap.add_argument("--kind", action="append", choices=["field", "lab_line", "lab_mixture"])
    ap.add_argument("--limit", type=int, help="at most this many runs per flowcell")
    ap.add_argument("--source", choices=["auto", "ena", "ncbi"], default="auto")
    ap.add_argument("--retries", type=int, default=3)
    ap.add_argument("--timeout", type=int, default=120)
    a = ap.parse_args()
    rows = load(a.manifest, a.study, a.flowcell, a.kind, a.limit)
    dest = os.path.abspath(a.dest)
    os.makedirs(dest, exist_ok=True)
    ft.log("Fetching %d runs -> %s" % (len(rows), dest))
    ok = [ft.fetch_sample(as_sample(r), dest, a.source, a.retries, a.timeout) for r in rows]
    ft.log("DONE: %d/%d verified" % (sum(ok), len(ok)))
    sys.exit(0 if all(ok) else 1)


if __name__ == "__main__":
    main()
