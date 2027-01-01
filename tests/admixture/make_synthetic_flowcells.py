#!/usr/bin/env python3
"""Synthetic flowcells for the read-level check (step 7 of the admixture benchmark).

For each real flowcell with enough single-clone donors, build one synthetic flowcell of
about --per-flowcell mixtures, each a barcode of FASTQ reads: n_a reads of donor A plus
n_b reads of donor B from the same real flowcell, minor share n_b / (n_a + n_b), drawn
without replacement with a seed. Every barcode uses a different donor pair, but donors are
reused across barcodes, so alleles are shared between barcodes by construction; that is what
the run-level background check is asked to tolerate.

Besides the pipeline input (runs.csv, samplesheet.xlsx, <run>/fastq_pass/<barcode>/mix.fastq.gz)
it writes each barcode's two donor halves on their own, as parts_a/ and parts_b/ in the same
layout, and mixtures.tsv (the truth). donor_counts.py counts the halves with stage 07's
command; check_readlevel.R adds the two count tables and calls them with nr_panel_calls. That
sum is the count-level prediction of the mixture, because minimap2 aligns each read on its own.

  tests/admixture/make_synthetic_flowcells.py --data <fetch dir> --donors donors.tsv --out <dir>
Python 3.8+ standard library only.
"""
import argparse
import csv
import gzip
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "drag1_public"))
import fetch_test_data as ft  # noqa: E402

SHARES = [0, 1, 2, 3, 5, 7.5, 10, 15, 20, 30, 50]


def read_fastq(path):
    with gzip.open(path, "rt") as fh:
        lines = fh.read().splitlines()
    return ["\n".join(lines[i:i + 4]) + "\n" for i in range(0, len(lines) - len(lines) % 4, 4)]


def write_fastq(path, records):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with gzip.open(path, "wt", compresslevel=1) as fh:
        fh.write("".join(records))


def fastq_path(data, flowcell, barcode):
    d = os.path.join(data, flowcell, "fastq_pass", barcode)
    names = sorted(n for n in os.listdir(d) if n.endswith(".fastq.gz"))
    return os.path.join(d, names[0])


def plan(donors, flowcell, n, totals, seed):
    """n (donor a, donor b, share %, total reads) with distinct ordered pairs."""
    rng = random.Random("%s/%s" % (seed, flowcell))
    ids = sorted(donors)
    pairs = [(a, b) for a in ids for b in ids if a != b]
    rng.shuffle(pairs)
    out = []
    for i, (a, b) in enumerate(pairs[:n]):
        out.append((a, b, SHARES[i % len(SHARES)], totals[(i // len(SHARES)) % len(totals)]))
    return out


def sheet_row(run, barcode, sample, flowcell, note):
    """One sample-sheet row in the pipeline's layout, built by column name from ft.SHEET_COLUMNS."""
    values = {"Sequencing_type": "Admixture_synthetic", "Assay": "DRAG1", "sample_id": sample,
              "patient_id": sample, "ont_multiplex_group": run, "ont_flowcell_no": flowcell,
              "ont_barcode": barcode, "notes": note, "sample_material": "Plasmodium falciparum"}
    return [values.get(c, "") for c in ft.SHEET_COLUMNS]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", required=True, help="fetch folder")
    ap.add_argument("--donors", required=True, help="donors.tsv from select_donors.R")
    ap.add_argument("--out", required=True)
    ap.add_argument("--per-flowcell", type=int, default=24)
    ap.add_argument("--totals", default="8000,16000", help="total reads of a mixture, cycled")
    ap.add_argument("--flowcell", action="append", help="only these real flowcells")
    ap.add_argument("--seed", type=int, default=20260101)
    a = ap.parse_args()
    totals = [int(t) for t in a.totals.split(",")]

    with open(a.donors, newline="") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["ok"] == "TRUE"]
    by_fc = {}
    for r in rows:
        if a.flowcell and r["flowcell"] not in a.flowcell:
            continue
        by_fc.setdefault(r["flowcell"], {})[r["barcode"]] = r
    sheet, truth = [ft.SHEET_COLUMNS], []
    runs = []
    for fc, donors in sorted(by_fc.items()):
        reads = {}
        for bc in donors:
            reads[bc] = read_fastq(fastq_path(a.data, fc, bc))
        usable = {bc for bc in donors if len(reads[bc]) >= max(totals)}
        if len(usable) < 3:
            ft.log("skip %s: %d donors with >= %d reads" % (fc, len(usable), max(totals)))
            continue
        run = "MIX_" + fc
        runs.append(run)
        for i, (da, db, share, total) in enumerate(plan(usable, fc, a.per_flowcell, totals, a.seed)):
            bc = "barcode%02d" % (i + 1)
            rng = random.Random("%s/%s/%s/%s" % (a.seed, fc, da, db))
            n_b = int(round(total * share / 100.0))
            n_a = total - n_b
            ra = rng.sample(reads[da], n_a)
            rb = rng.sample(reads[db], n_b)
            mix = ra + rb
            rng.shuffle(mix)
            write_fastq(os.path.join(a.out, run, "fastq_pass", bc, "mix.fastq.gz"), mix)
            write_fastq(os.path.join(a.out, "parts_a", run, "fastq_pass", bc, "a.fastq.gz"), ra)
            if rb:
                write_fastq(os.path.join(a.out, "parts_b", run, "fastq_pass", bc, "b.fastq.gz"), rb)
            sample = "%s_%s" % (run, bc)
            truth.append([run, bc, sample, fc + "_" + da, fc + "_" + db, share / 100.0, n_a, n_b, total])
            sheet.append(sheet_row(run, bc, sample, fc,
                                   "donors %s + %s at %g%% minor (tests/admixture)" % (da, db, share)))
    if not runs:
        sys.exit("no flowcell had enough donors")
    with open(os.path.join(a.out, "runs.csv"), "w", newline="") as fh:
        fh.write("run_name,sequencing_dir,sequencing_summary\n")
        for r in runs:
            fh.write("%s,%s,\n" % (r, os.path.join(os.path.abspath(a.out), r)))
    ft.write_xlsx(os.path.join(a.out, "samplesheet.xlsx"), "samplesheet", sheet)
    with open(os.path.join(a.out, "mixtures.tsv"), "w") as fh:
        fh.write("run\tbarcode\tsample_id\tdonor_a\tdonor_b\tminor_share\tn_reads_a\tn_reads_b\ttotal_reads\n")
        for t in truth:
            fh.write("\t".join(str(x) for x in t) + "\n")
    ft.log("wrote %d mixtures on %d synthetic flowcells to %s" % (len(truth), len(runs), a.out))


if __name__ == "__main__":
    main()
