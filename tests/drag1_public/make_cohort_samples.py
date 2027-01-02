#!/usr/bin/env python3
"""Write a samples.csv for a group of Girgis et al. 2023 samples from their Supplementary Table 6.

Supplementary Table 6 is the only place that gives each sample's flowcell group and
barcode; the run accession, checksum and read counts then come from ENA (PRJEB60231).
The output has the columns fetch_test_data.py and derive_expected.py read, so the same
tools work on the 4-sample test and on the whole cohort.

  make_cohort_samples.py --sample-type "Dried blood spot" > tests/drag1_public/samples_dbs87.csv

Repeat runs (is_repeat = 1) are left out: the paper's Table 2 counts each sample once
(87 dried blood spots). Table 6 is downloaded from the publisher unless --table6 names a
local copy. Python 3.8+ standard library only.
"""
import argparse
import csv
import datetime
import os
import sys
import tempfile
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from derive_expected import read_xlsx_first_sheet  # noqa: E402

TABLE6_URL = ("https://static-content.springer.com/esm/art%3A10.1038%2Fs41564-023-01516-6/"
              "MediaObjects/41564_2023_1516_MOESM3_ESM.xlsx")
ENA_API = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJEB60231&result=read_run"
           "&fields=run_accession,sample_accession,secondary_sample_accession,read_count,base_count,fastq_md5,fastq_bytes&format=tsv")
COLUMNS = ["run_name", "barcode", "sample_id", "ena_run_accession", "ena_sample_accession",
           "read_count", "base_count", "fastq_md5", "fastq_bytes", "ont_flowcell_group",
           "ont_seq_date", "ont_kit", "collection_site", "sample_type"]


def excel_date(serial):
    return (datetime.date(1899, 12, 30) + datetime.timedelta(days=int(float(serial)))).isoformat()


def build(table6_rows, ena_rows, sample_type):
    """Rows of samples.csv for the non-repeat samples of one sample_type."""
    head = table6_rows[0]
    ena = {r["run_accession"]: r for r in ena_rows}
    out = []
    for raw in table6_rows[1:]:
        r = dict(zip(head, raw))
        if r["sample_type"] != sample_type or r["is_repeat"] == "1":
            continue
        acc = r["ENA_run_accession"]
        e = ena.get(acc)
        if e is None:
            raise SystemExit("%s is in Table 6 but not in ENA PRJEB60231" % acc)
        if e["secondary_sample_accession"] != r["ENA_sample_accession"]:
            raise SystemExit("%s: Table 6 sample %s, ENA sample %s" % (acc, r["ENA_sample_accession"], e["secondary_sample_accession"]))
        out.append({
            "run_name": r["ONT_multiplex_group"].replace(" ", "_"),
            "barcode": r["ONT_barcode"],
            "sample_id": r["sample_id"].replace("_DRAG1_PfMAP", ""),
            "ena_run_accession": acc, "ena_sample_accession": e["sample_accession"],
            "read_count": e["read_count"], "base_count": e["base_count"],
            "fastq_md5": e["fastq_md5"], "fastq_bytes": e["fastq_bytes"],
            "ont_flowcell_group": r["ONT_multiplex_group"], "ont_seq_date": excel_date(r["ONT_seq_date"]),
            "ont_kit": r["ONT_kit"], "collection_site": r["collection_site"], "sample_type": r["sample_type"],
        })
    out.sort(key=lambda x: (x["run_name"], x["barcode"]))
    keys = [(x["run_name"], x["barcode"]) for x in out]
    if len(set(keys)) != len(keys):
        raise SystemExit("two samples share a flowcell group and barcode")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample-type", default="Dried blood spot", choices=["Dried blood spot", "Venous blood"])
    ap.add_argument("--table6", help="a local copy of Supplementary Table 6 (.xlsx)")
    a = ap.parse_args()
    path = a.table6
    with tempfile.TemporaryDirectory() as tmp:
        if not path:
            path = os.path.join(tmp, "table6.xlsx")
            urllib.request.urlretrieve(TABLE6_URL, path)
        t6 = read_xlsx_first_sheet(path)
        with urllib.request.urlopen(ENA_API, timeout=60) as resp:
            lines = resp.read().decode().strip().splitlines()
    ena = [dict(zip(lines[0].split("\t"), l.split("\t"))) for l in lines[1:]]
    rows = build(t6, ena, a.sample_type)
    w = csv.DictWriter(sys.stdout, fieldnames=COLUMNS, lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    sys.stderr.write("%d %s samples in %d flowcell groups\n" % (len(rows), a.sample_type, len({r["run_name"] for r in rows})))


if __name__ == "__main__":
    main()
