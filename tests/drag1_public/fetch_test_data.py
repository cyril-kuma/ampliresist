#!/usr/bin/env python3
"""Fetch everything `-profile test` needs: four published DRAG1 blood-spot samples and the Clair3 model.

Reads: the four samples in tests/drag1_public/samples.csv, from Girgis et al. 2023
(Nat Microbiol 8:2365), ENA study PRJEB60231, ONT R10.4.1, Guppy 6.3.9 SUP. They come
from the European Nucleotide Archive (ENA). When ENA fails or is slow, it falls back
to NCBI's SRA mirror of the same runs. Each file is verified before it is used:

  * from ENA: the file's MD5 must equal ENA's `fastq_md5`;
  * from either source: the decompressed file must hold exactly ENA's `read_count`
    reads and `base_count` bases (NCBI rewrites the header lines, so its MD5 never
    matches ENA's; the counts do).

They are laid out as the pipeline expects, one flowcell per run:

  <dest>/<run_name>/fastq_pass/<barcode>/<ENA run accession>.fastq.gz
  <dest>/runs.csv           --input
  <dest>/samplesheet.xlsx   --samplesheet (sheet 'samplesheet', built from samples.csv)

Clair3 model: the PyTorch files of r1041_e82_400bps_sup_g615 (matching Guppy 6.x SUP
R10.4.1 basecalls) from the Clair3 authors' server (HKU), verified by SHA-256, into
assets/references/clair3_models/r1041_e82_400bps_sup_g615/.

Re-running skips files that are already verified. Nothing here is committed:
<dest> and the model directory are git-ignored.

Usage:
  tests/drag1_public/fetch_test_data.py                  # reads + model
  tests/drag1_public/fetch_test_data.py --source ncbi    # skip ENA
  tests/drag1_public/fetch_test_data.py --only G22DBS25  # one sample (fetch test)
  tests/drag1_public/fetch_test_data.py --skip-model --dest /data/drag1_public

Python 3.8+ standard library only.
"""
import argparse
import csv
import gzip
import hashlib
import os
import shutil
import sys
import time
import urllib.request
import zipfile
from xml.sax.saxutils import escape

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))

ENA_API = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession={acc}"
           "&result=read_run&fields=fastq_ftp,fastq_md5,read_count,base_count&format=tsv")
NCBI_URL = "https://www.ncbi.nlm.nih.gov/Traces/sra-reads-be/fastq?acc={acc}"

# Clair3 2.x PyTorch weights for r1041_e82_400bps_sup_g615. The SHA-256 sums are
# the ones recorded in assets/references/clair3_models/PROVENANCE.md.
CLAIR3_MODEL = "r1041_e82_400bps_sup_g615"
CLAIR3_URL = "https://www.bio8.cs.hku.hk/clair3/clair3_models_rerio_pytorch/" + CLAIR3_MODEL + "/{name}"
CLAIR3_SHA256 = {
    "full_alignment.pt": "e250f4ffddac532db0e351c2a1687c323955fd1eabc36ec52bb7536f22900188",
    "pileup.pt": "295d1306d568066559d1d0642359fd8e693d4b3e268eb2c215f83dca4f9800f9",
}

SHEET_COLUMNS = ["project", "assay", "run_id", "ont_multiplex_group", "ont_seq_date",
                 "ont_flowcell_no", "ont_barcode", "sample_id", "specimen_id", "sample_code",
                 "sample_status", "sample_material", "species", "sibling_species",
                 "bioclimatic_zone", "collection_region", "collection_site", "latitude",
                 "longitude", "patient_id", "status", "notes"]


def log(msg):
    sys.stderr.write(msg + "\n")
    sys.stderr.flush()


def download(url, dest, timeout):
    """Download url to dest (via dest.part). Returns True on success."""
    part = dest + ".part"
    req = urllib.request.Request(url, headers={"User-Agent": "ampliresist-test-fetch"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r, open(part, "wb") as out:
            shutil.copyfileobj(r, out, 1 << 20)
    except Exception as e:  # network errors of every kind: report and let the caller retry
        log("    download failed: %s" % e)
        if os.path.exists(part):
            os.remove(part)
        return False
    os.replace(part, dest)
    return True


def file_hash(path, algo):
    h = hashlib.new(algo)
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fastq_counts(path):
    """(reads, bases) of a gzipped FASTQ; raises on a truncated or corrupt file."""
    reads = bases = 0
    with gzip.open(path, "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                reads += 1
                bases += len(line.rstrip("\n"))
    return reads, bases


def ena_record(acc):
    """ENA's current fastq URL/md5/counts for a run, or None when the API is unreachable."""
    try:
        with urllib.request.urlopen(ENA_API.format(acc=acc), timeout=60) as r:
            lines = r.read().decode().strip().splitlines()
        rec = dict(zip(lines[0].split("\t"), lines[1].split("\t")))
        return rec
    except Exception as e:
        log("    ENA API unreachable (%s); using the URL and checksums in samples.csv" % e)
        return None


def ena_url(acc):
    # ENA's layout: vol1/fastq/<first 6>/<0-padded last digits>/<acc>/<acc>.fastq.gz
    digits = len(acc) - 3
    sub = "" if digits <= 6 else "/" + acc[-(digits - 6):].rjust(3, "0")
    return "https://ftp.sra.ebi.ac.uk/vol1/fastq/%s%s/%s/%s.fastq.gz" % (acc[:6], sub, acc, acc)


def verify(path, s, check_md5):
    """Check a downloaded FASTQ against samples.csv. Returns an error string or ''."""
    if check_md5:
        md5 = file_hash(path, "md5")
        if md5 != s["fastq_md5"]:
            return "md5 %s != ENA %s" % (md5, s["fastq_md5"])
    try:
        reads, bases = fastq_counts(path)
    except (OSError, EOFError) as e:
        return "not a complete gzip file (%s)" % e
    if (reads, bases) != (int(s["read_count"]), int(s["base_count"])):
        return "reads/bases %d/%d != ENA %s/%s" % (reads, bases, s["read_count"], s["base_count"])
    return ""


def fetch_sample(s, dest, source, retries, timeout):
    acc = s["ena_run_accession"]
    bc_dir = os.path.join(dest, s["run_name"], "fastq_pass", s["barcode"])
    target = os.path.join(bc_dir, acc + ".fastq.gz")
    stamp = os.path.join(dest, ".verified", acc)
    if os.path.exists(target) and os.path.exists(stamp):
        with open(stamp) as fh:
            if fh.read().split("\t")[0] == str(os.path.getsize(target)):
                log("OK (already verified) %s %s %s/%s" % (s["sample_id"], acc, s["run_name"], s["barcode"]))
                return True
    os.makedirs(bc_dir, exist_ok=True)
    os.makedirs(os.path.dirname(stamp), exist_ok=True)

    plans = []
    if source in ("auto", "ena"):
        rec = ena_record(acc)
        if rec:
            for k in ("fastq_md5", "read_count", "base_count"):
                if rec.get(k) != s[k]:
                    log("    WARNING: ENA's %s for %s is now %s, samples.csv has %s; the committed "
                        "value is what the expected answer was derived from" % (k, acc, rec.get(k), s[k]))
        url = "https://" + rec["fastq_ftp"] if rec and rec.get("fastq_ftp") else ena_url(acc)
        plans.append(("ENA", url, True))
    if source in ("auto", "ncbi"):
        plans.append(("NCBI", NCBI_URL.format(acc=acc), False))

    for name, url, check_md5 in plans:
        for attempt in range(1, retries + 1):
            log("  %s %s from %s (attempt %d/%d)" % (s["sample_id"], acc, name, attempt, retries))
            t0 = time.time()
            if not download(url, target, timeout):
                time.sleep(min(30, 5 * attempt))
                continue
            err = verify(target, s, check_md5)
            if err:
                log("    rejected: " + err)
                os.remove(target)
                continue
            with open(stamp, "w") as fh:
                fh.write("%d\t%s\t%s\n" % (os.path.getsize(target), name,
                                           "md5+counts" if check_md5 else "counts"))
            log("OK %s %s -> %s/%s/%s (%s, verified by %s, %.0f s)"
                % (s["sample_id"], acc, s["run_name"], s["barcode"], os.path.basename(target),
                   name, "md5 + read/base counts" if check_md5 else "read/base counts", time.time() - t0))
            return True
    log("FAILED %s %s" % (s["sample_id"], acc))
    return False


def col_letter(i):
    s = ""
    i += 1
    while i:
        i, r = divmod(i - 1, 26)
        s = chr(65 + r) + s
    return s


def write_xlsx(path, sheet_name, rows):
    """Minimal one-sheet .xlsx with inline strings (readable by readxl and Excel)."""
    def cell(ref, val):
        if val is None or val == "":
            return ""
        return '<c r="%s" t="inlineStr"><is><t>%s</t></is></c>' % (ref, escape(str(val)))
    body = "".join('<row r="%d">%s</row>' % (r + 1, "".join(cell("%s%d" % (col_letter(c), r + 1), v)
                                                         for c, v in enumerate(row)))
                   for r, row in enumerate(rows))
    files = {
        "[Content_Types].xml":
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
            '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
            '<Default Extension="xml" ContentType="application/xml"/>'
            '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
            '<Override PartName="/xl/worksheets/sheet1.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
            '</Types>',
        "_rels/.rels":
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>'
            '</Relationships>',
        "xl/workbook.xml":
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
            'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
            '<sheets><sheet name="%s" sheetId="1" r:id="rId1"/></sheets></workbook>' % escape(sheet_name),
        "xl/_rels/workbook.xml.rels":
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet1.xml"/>'
            '</Relationships>',
        "xl/worksheets/sheet1.xml":
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
            '<sheetData>%s</sheetData></worksheet>' % body,
    }
    tmp = path + ".part"
    with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as z:
        for name, data in files.items():
            z.writestr(name, data)
    os.replace(tmp, path)


def write_inputs(dest, samples):
    runs = sorted({s["run_name"] for s in samples})
    with open(os.path.join(dest, "runs.csv"), "w", newline="") as fh:
        fh.write("run_name,sequencing_dir,sequencing_summary\n")
        for r in runs:
            fh.write("%s,%s,\n" % (r, os.path.join(dest, r)))
    rows = [SHEET_COLUMNS]
    for s in sorted(samples, key=lambda s: (s["run_name"], s["barcode"])):
        rows.append([
            "Girgis2023_PRJEB60231", "DRAG1", s["run_name"], s["run_name"], s["ont_seq_date"],
            s["ont_flowcell_group"], s["barcode"], s["sample_id"], s["ena_sample_accession"],
            s["sample_id"], "", s["sample_type"], "Plasmodium falciparum", "", "",
            "Upper East", s["collection_site"], "", "", s["sample_id"], "",
            "ENA %s; Girgis et al. 2023 Supplementary Table 6" % s["ena_run_accession"],
        ])
    write_xlsx(os.path.join(dest, "samplesheet.xlsx"), "samplesheet", rows)
    log("wrote %s and %s (%d runs, %d samples)" % (os.path.join(dest, "runs.csv"),
                                                   os.path.join(dest, "samplesheet.xlsx"),
                                                   len(runs), len(samples)))


def fetch_model(model_dir, retries, timeout):
    os.makedirs(model_dir, exist_ok=True)
    ok = True
    for name, sha in sorted(CLAIR3_SHA256.items()):
        target = os.path.join(model_dir, name)
        if os.path.exists(target) and file_hash(target, "sha256") == sha:
            log("OK (already verified) Clair3 %s/%s" % (CLAIR3_MODEL, name))
            continue
        for attempt in range(1, retries + 1):
            log("  Clair3 %s/%s (attempt %d/%d)" % (CLAIR3_MODEL, name, attempt, retries))
            if download(CLAIR3_URL.format(name=name), target, timeout):
                got = file_hash(target, "sha256")
                if got == sha:
                    log("OK Clair3 %s/%s sha256 %s" % (CLAIR3_MODEL, name, sha))
                    break
                log("    rejected: sha256 %s != %s" % (got, sha))
                os.remove(target)
        else:
            log("FAILED Clair3 %s/%s" % (CLAIR3_MODEL, name))
            ok = False
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dest", default=os.path.join(REPO, "test_data_public"),
                    help="where the reads, runs.csv and samplesheet.xlsx go (default: test_data_public/ in the repo)")
    ap.add_argument("--samples", default=os.path.join(HERE, "samples.csv"))
    ap.add_argument("--source", choices=["auto", "ena", "ncbi"], default="auto",
                    help="auto = ENA, then NCBI for any file ENA fails on (default)")
    ap.add_argument("--only", nargs="*", default=[], help="sample_id(s) to fetch (default: all)")
    ap.add_argument("--skip-reads", action="store_true")
    ap.add_argument("--skip-model", action="store_true")
    ap.add_argument("--model-dir", default=os.path.join(REPO, "assets/references/clair3_models", CLAIR3_MODEL))
    ap.add_argument("--retries", type=int, default=3)
    ap.add_argument("--timeout", type=int, default=120, help="seconds without data before a download is retried")
    a = ap.parse_args()

    ok = True
    if not a.skip_reads:
        with open(a.samples) as fh:
            samples = list(csv.DictReader(fh))
        if a.only:
            unknown = set(a.only) - {s["sample_id"] for s in samples}
            if unknown:
                ap.error("not in %s: %s" % (a.samples, ", ".join(sorted(unknown))))
            samples = [s for s in samples if s["sample_id"] in a.only]
        dest = os.path.abspath(a.dest)
        os.makedirs(dest, exist_ok=True)
        log("Reads -> %s (%d samples, source %s)" % (dest, len(samples), a.source))
        results = [fetch_sample(s, dest, a.source, a.retries, a.timeout) for s in samples]
        ok = all(results)
        if ok:
            write_inputs(dest, samples)
    if not a.skip_model:
        ok = fetch_model(a.model_dir, a.retries, a.timeout) and ok
    log("DONE: everything verified" if ok else "FAILED: see the messages above; re-run to retry")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
