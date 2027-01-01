#!/usr/bin/env python3
"""Build tests/admixture/manifest.csv: the public runs the admixture benchmark may use.

Two studies, both ONT amplicon reads on Plasmodium falciparum:

  PRJEB60231  Girgis et al. 2023 (Nat Microbiol 8:2365), the 211 DRAG1 runs: dried blood
              spots on flowcells DBS A-D (R10.4.1) and venous blood on VB A-F (R10.4).
              Flowcell (ONT_multiplex_group) and barcode come from Supplementary Table 6
              (file 41564_2023_1516_MOESM3_ESM.xlsx of the article); checksums and read
              counts from the ENA file report.
  PRJNA956048 de Cesare et al. 2024, lab lines (3D7, Dd2, HB3, GB4, Cambodian lines), lab
              mixtures and field samples on NOMADS primers. ENA gives no barcode, so the
              "flowcell" is the sequencing group, the first three words of the library name (nomads8_flg_mock, nomads8_minion_dbs, nomads16_minion_mock, ...: the primer panel, the device and the sample type), and the barcode is a label
              assigned here in run-accession order; it is never used as a sheet barcode of
              a real run. Runs with zero reads are left out.

donor_kind: field (a field sample, single clone only if select_donors.R says so),
lab_line (single clone by label), lab_mixture (a lab mixture; never a donor).

Needs the network. Usage:
  tests/admixture/build_manifest.py --supplement 41564_2023_1516_MOESM3_ESM.xlsx
  (without --supplement the file is downloaded from the publisher)
Python 3.8+ standard library only.
"""
import argparse
import csv
import os
import re
import sys
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "drag1_public"))
import derive_expected  # noqa: E402  (its xlsx reader; standard library only)

SUPP_URL = ("https://static-content.springer.com/esm/art%3A10.1038%2Fs41564-023-01516-6/"
            "MediaObjects/41564_2023_1516_MOESM3_ESM.xlsx")
ENA = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession={acc}&result=read_run"
       "&fields=run_accession,sample_accession,sample_alias,sample_title,library_name,"
       "read_count,base_count,fastq_md5,fastq_bytes,fastq_ftp&format=tsv")
COLUMNS = ["run_accession", "study", "sample_accession", "sample_label", "flowcell", "barcode",
           "donor_kind", "chemistry", "ont_seq_date", "fastq_url", "fastq_md5", "fastq_bytes",
           "read_count", "base_count", "source"]
LAB_LINE = re.compile(r"^(3D7|Dd2|HB3|GB4|Cam\w+)( \(\d+\))?$")


def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "ampliresist-admixture-manifest"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return r.read()


def ena(acc):
    lines = get(ENA.format(acc=acc)).decode().strip().splitlines()
    head = lines[0].split("\t")
    return {r["run_accession"]: r for r in (dict(zip(head, l.split("\t"))) for l in lines[1:])}


def girgis(supp):
    st6 = derive_expected.read_xlsx_first_sheet(supp)
    head = st6[0]
    e = ena("PRJEB60231")
    rows = []
    for r in st6[1:]:
        if not r:
            continue
        d = dict(zip(head, r))
        acc = d["ENA_run_accession"]
        x = e[acc]
        rows.append({
            "run_accession": acc, "study": "PRJEB60231", "sample_accession": d["ENA_sample_accession"],
            "sample_label": d["sample_id"], "flowcell": d["ONT_multiplex_group"].replace(" ", "_"),
            "barcode": d["ONT_barcode"], "donor_kind": "field", "chemistry": d["ONT_flowcell"],
            "ont_seq_date": d["ONT_seq_date"], "fastq_url": "https://" + x["fastq_ftp"],
            "fastq_md5": x["fastq_md5"], "fastq_bytes": x["fastq_bytes"],
            "read_count": x["read_count"], "base_count": x["base_count"],
            "source": "Girgis 2023 Supplementary Table 6 + ENA"})
    return rows


def decesare():
    e = ena("PRJNA956048")
    rows = []
    for acc, x in sorted(e.items()):
        if int(x["read_count"] or 0) == 0 or not x["fastq_ftp"]:
            continue
        title = x["sample_title"]
        kind = "lab_mixture" if ("+" in title or "[" in title) else \
               "lab_line" if LAB_LINE.match(title) else "field"
        rows.append({
            "run_accession": acc, "study": "PRJNA956048", "sample_accession": x["sample_accession"],
            "sample_label": x["sample_alias"] + " (" + title + ")",
            "flowcell": "_".join(x["library_name"].split("_")[:3]), "barcode": "", "donor_kind": kind,
            "chemistry": "NOMADS primers", "ont_seq_date": "", "fastq_url": "https://" + x["fastq_ftp"],
            "fastq_md5": x["fastq_md5"], "fastq_bytes": x["fastq_bytes"],
            "read_count": x["read_count"], "base_count": x["base_count"],
            "source": "ENA PRJNA956048 (flowcell = sequencing group from the library name, barcode = label)"})
    seen = {}
    for r in rows:
        seen[r["flowcell"]] = seen.get(r["flowcell"], 0) + 1
        r["barcode"] = "barcode%02d" % seen[r["flowcell"]]
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--supplement", help="Girgis Supplementary Table 6 (.xlsx); downloaded when absent")
    ap.add_argument("--out", default=os.path.join(HERE, "manifest.csv"))
    a = ap.parse_args()
    supp = a.supplement
    if not supp:
        supp = a.out + ".supp.xlsx"
        with open(supp, "wb") as fh:
            fh.write(get(SUPP_URL))
    rows = girgis(supp) + decesare()
    if not a.supplement:
        os.remove(supp)
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, COLUMNS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    by = {}
    for r in rows:
        by[(r["study"], r["donor_kind"])] = by.get((r["study"], r["donor_kind"]), 0) + 1
    print("wrote %s: %d runs %s" % (a.out, len(rows), by))


if __name__ == "__main__":
    main()
