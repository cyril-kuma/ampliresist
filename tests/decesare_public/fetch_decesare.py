#!/usr/bin/env python3
"""Fetch the public de Cesare et al. 2024 mock-sample reads listed in samples.csv.

de Cesare et al., Nat Commun 15:1420 (doi:10.1038/s41467-024-45688-z), SRA/ENA
PRJNA956048: NOMADS16 long-amplicon nanopore reads of laboratory strains (3D7, Dd2, GB4,
HB3) and of their in-vitro mixtures at known proportions (Supplementary Table 2), all at
10,000 parasites/ul, R10.4.1. Each file is checked against the read and base counts ENA publishes, and for ENA's copy its MD5.

  <dest>/<run accession>.fastq.gz

Usage:  tests/decesare_public/fetch_decesare.py --dest test_data_decesare
Re-running skips verified files. Python 3.8+ standard library only.
"""
import argparse
import csv
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "drag1_public"))
from fetch_test_data import NCBI_URL, download, file_hash, fastq_counts, ena_url, log  # noqa: E402


def verified_counts(path, row):
    try:
        return fastq_counts(path) == (int(row["read_count"]), int(row["base_count"]))
    except (OSError, EOFError):
        return False


def fetch(row, dest, retries, timeout):
    """ENA first (MD5 + read/base counts); when ENA's copy keeps failing, NCBI's (counts only)."""
    acc = row["ena_run_accession"]
    target = os.path.join(dest, acc + ".fastq.gz")
    if os.path.exists(target) and (file_hash(target, "md5") == row["fastq_md5"] or verified_counts(target, row)):
        log("OK (already verified) %s %s" % (row["sample_title"], acc))
        return True
    plans = [("ENA", ena_url(acc).replace("%s.fastq.gz" % acc, "%s_1.fastq.gz" % acc), True),
             ("NCBI", NCBI_URL.format(acc=acc), False)]
    for name, url, check_md5 in plans:
        for attempt in range(1, retries + 1):
            log("  %s %s from %s (attempt %d/%d)" % (row["sample_title"], acc, name, attempt, retries))
            if not download(url, target, timeout):
                time.sleep(min(30, 5 * attempt))
                continue
            if check_md5 and file_hash(target, "md5") != row["fastq_md5"]:
                log("    rejected: md5 differs from ENA's")
                os.remove(target)
                continue
            try:
                counts = fastq_counts(target)
            except (OSError, EOFError) as e:
                log("    rejected: not a complete gzip file (%s)" % e)
                os.remove(target)
                continue
            if counts != (int(row["read_count"]), int(row["base_count"])):
                log("    rejected: %d reads/%d bases != ENA %s/%s" % (counts + (row["read_count"], row["base_count"])))
                os.remove(target)
                continue
            log("OK %s %s (%s)" % (row["sample_title"], acc, name))
            return True
    log("FAILED %s %s" % (row["sample_title"], acc))
    return False


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dest", default=os.path.join(HERE, "..", "..", "test_data_decesare"))
    ap.add_argument("--samples", default=os.path.join(HERE, "samples.csv"))
    ap.add_argument("--retries", type=int, default=3)
    ap.add_argument("--timeout", type=int, default=120)
    a = ap.parse_args()
    os.makedirs(a.dest, exist_ok=True)
    with open(a.samples) as fh:
        rows = list(csv.DictReader(fh))
    ok = all([fetch(r, a.dest, a.retries, a.timeout) for r in rows])
    log("DONE: everything verified" if ok else "FAILED: re-run to retry")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
