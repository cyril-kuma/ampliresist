#!/usr/bin/env python3
"""Derive the public test's expected answer from the reads alone, without the pipeline.

For each sample it aligns the raw FASTQ with minimap2 and counts bases itself, by
walking each alignment's CIGAR string in Python. It shares none of the pipeline's
genotyping code:

  * no `samtools mpileup`, no `bin/pileup_base_counts.sh`, no pipeline BAMs, no R;
  * reads are aligned COMPETITIVELY to all seven amplicons in one index (the
    pipeline aligns every barcode to each amplicon separately); primary and
    supplementary alignments are counted, secondary ones are not (flag 0x104
    clear), so a chimeric read counts once on each amplicon it spans; no MAPQ
    or base-quality filter;
  * a marker's position, REF base and polarity come from the reference FASTA:
    the script checks that the FASTA base at `pos_in_gene_coding` is the
    catalogue's REF, and calls a marker "reference carries the mutant" when the
    3D7 codon, translated here with the standard genetic code, already encodes the
    resistant amino acid named in the marker (dhps A437G; never a synonymous
    marker such as K540K);
  * kelch13 WHO markers are checked per read on whole codons: each read's codon is
    translated and the majority amino acid is the call.

The panel is the catalogue's key markers (`key_snp` TRUE in
assets/resources/DR_variant_info_v2.xlsx), the 17 the pipeline reports.

Majority rule (the documented assay rule, re-implemented): depth = A+C+G+T at the
position (deletions not counted); genotype 1 when ALT/depth >= 0.5, 0 when
REF/depth >= 0.5, otherwise NA; NA when depth < --min-cov.

Outputs, in --outdir:
  expected_panel_calls.tsv   one row per sample x panel marker
  expected_coverage.tsv      one row per sample x amplicon (median depth over the
                             amplicon interval in assets/resources/amplicon_gene_positions.csv)
  expected_k13_who.tsv       one row per sample x WHO kelch13 marker codon

Needs python3 (3.8+, standard library only) and minimap2 on PATH.

Usage:
  derive_expected.py --samples tests/drag1_public/samples.csv \\
      --data-dir test_data_public --outdir tests/drag1_public
  derive_expected.py --fastq G22DBS14=/path/ERR12030121.fastq.gz ... --outdir /tmp/x
"""
import argparse
import csv
import os
import re
import statistics
import subprocess
import sys
import tempfile
import zipfile
import xml.etree.ElementTree as ET

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
AMPLICONS = ["crt", "dhfr", "dhps", "mdr1", "k13", "csp", "msp1"]
MINIMAP2_ARGS = ["-a", "-x", "map-ont", "--secondary=no"]
# Written on every row, so each expected value says where it came from.
DERIVATION = "reads-only: derive_expected.py (minimap2 + CIGAR base count; no pipeline code)"

# Standard genetic code, TCAG order.
_B = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: _AA[16 * i + 4 * j + k]
         for i, a in enumerate(_B) for j, b in enumerate(_B) for k, c in enumerate(_B)}


def read_fasta(path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    raise SystemExit("expected one sequence in " + path)
                name = line[1:].split()[0]
            elif line:
                seq.append(line.upper())
    return name, "".join(seq)


def read_xlsx_first_sheet(path):
    """Rows of the first sheet of an .xlsx, as lists of strings (stdlib only)."""
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(path) as z:
        shared = []
        if "xl/sharedStrings.xml" in z.namelist():
            for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("m:si", ns):
                shared.append("".join(t.text or "" for t in si.iter("{%s}t" % ns["m"])))
        sheet = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
    rows = []
    for r in sheet.find("m:sheetData", ns).findall("m:row", ns):
        cells = {}
        for c in r.findall("m:c", ns):
            col = re.match(r"[A-Z]+", c.get("r")).group(0)
            idx = 0
            for ch in col:
                idx = idx * 26 + ord(ch) - 64
            v = c.find("m:v", ns)
            if c.get("t") == "s":
                val = shared[int(v.text)]
            elif c.get("t") == "inlineStr":
                val = "".join(t.text or "" for t in c.iter("{%s}t" % ns["m"]))
            else:
                val = v.text if v is not None else ""
            cells[idx - 1] = val
        rows.append([cells.get(i, "") for i in range(max(cells) + 1)] if cells else [])
    return rows


def load_references():
    refs = {}   # gene -> (contig, seq)
    with open(os.path.join(REPO, "assets/references/manifests/reference_manifest.csv")) as fh:
        for row in csv.DictReader(fh):
            refs[row["reference_id"]] = read_fasta(os.path.join(REPO, row["reference_path"]))
    missing = set(AMPLICONS) - set(refs)
    if missing:
        raise SystemExit("reference manifest lacks " + ", ".join(sorted(missing)))
    return refs


def load_panel(refs):
    rows = read_xlsx_first_sheet(os.path.join(REPO, "assets/resources/DR_variant_info_v2.xlsx"))
    head = rows[0]
    panel = []
    for r in rows[1:]:
        if not r or not r[0]:
            continue
        d = dict(zip(head, r + [""] * (len(head) - len(r))))
        if d["key_snp"].strip().upper() not in ("TRUE", "1"):
            continue
        gene, pos = d["gene_short_name"], int(float(d["pos_in_gene_coding"]))
        seq = refs[gene][1]
        if seq[pos - 1] != d["snp_ref"]:
            raise SystemExit("%s: FASTA base at %d is %s, catalogue REF is %s"
                             % (d["snp_id"], pos, seq[pos - 1], d["snp_ref"]))
        codon_no = (pos - 1) // 3 + 1
        if codon_no != int(float(d["codon_pos_in_gene"])):
            raise SystemExit("%s: position %d is codon %d, catalogue says %s"
                             % (d["snp_id"], pos, codon_no, d["codon_pos_in_gene"]))
        ref_codon = seq[3 * (codon_no - 1): 3 * codon_no]
        change = d["aa_mut_name"].split("_")[1]               # DHPS_A437G -> A437G
        sensitive_aa, resistant_aa = change[0], change[-1]
        # The reference carries the mutant when its own codon already encodes the
        # resistant amino acid. A synonymous marker (K540K) never does.
        panel.append({
            "snp_id": d["snp_id"], "aa_mut_name": d["aa_mut_name"], "gene": gene,
            "pos": pos, "ref": d["snp_ref"], "alt": d["snp_alt"], "ref_codon": ref_codon,
            "ref_is_mutant": CODON[ref_codon] == resistant_aa != sensitive_aa,
        })
    return panel


def load_k13_who(refs):
    seq = refs["k13"][1]
    out = []
    with open(os.path.join(REPO, "assets/resources/k13_who_artemisinin_partial_resistance_markers.csv")) as fh:
        for row in csv.DictReader(fh):
            m = re.fullmatch(r"([A-Z])(\d+)([A-Z])", row["aa_change"])
            if not m:
                continue
            codon_no = int(m.group(2))
            ref_codon = seq[3 * (codon_no - 1): 3 * codon_no]
            if CODON[ref_codon] != m.group(1):
                raise SystemExit("k13 %s: 3D7 codon %s encodes %s"
                                 % (row["aa_change"], ref_codon, CODON[ref_codon]))
            out.append({"aa_change": row["aa_change"], "classification": row["classification"],
                        "codon": codon_no, "ref_aa": m.group(1), "mut_aa": m.group(3)})
    return out


def load_intervals():
    out = {}
    with open(os.path.join(REPO, "assets/resources/amplicon_gene_positions.csv")) as fh:
        for row in csv.DictReader(fh):
            gene = "k13" if row["gene"] == "kelch13" else row["gene"]
            out[gene] = (int(row["amplicon_start"]), int(row["amplicon_end"]))
    return out


CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def count_sample(fastq, ref_fa, refs, targets, threads):
    """Stream minimap2 SAM; return (base counts, depth diff arrays, k13 codon counts)."""
    contig_gene = {contig: gene for gene, (contig, _) in refs.items()}
    counts = {}      # (gene, pos) -> {'A':n,...,'del':n, 'fwd'/'rev' split kept simple}
    diff = {g: [0] * (len(refs[g][1]) + 2) for g in refs}
    k13_codons = {}  # codon_no -> {aa: n}
    k13_pos = sorted(targets.get("k13_codon_pos", []))
    pos_targets = {g: sorted(p for (gg, p) in targets["positions"] if gg == g) for g in refs}
    cmd = ["minimap2"] + MINIMAP2_ARGS + ["-t", str(threads), ref_fa, fastq]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                            universal_newlines=True, bufsize=1 << 20)
    n_aln = 0
    for line in proc.stdout:
        if line.startswith("@"):
            continue
        f = line.split("\t", 11)
        flag = int(f[1])
        if flag & 0x104 or f[2] == "*":
            continue
        gene = contig_gene[f[2]]
        n_aln += 1
        rpos = int(f[3])           # 1-based leftmost reference position
        seq = f[9]
        qpos = 0
        want = pos_targets[gene]
        k13_here = {} if gene == "k13" else None
        d = diff[gene]
        for n, op in CIGAR_RE.findall(f[5]):
            n = int(n)
            if op in "M=X":
                d[rpos] += 1
                d[rpos + n] -= 1
                for p in want:
                    if rpos <= p < rpos + n:
                        b = seq[qpos + p - rpos].upper()
                        c = counts.setdefault((gene, p), {"A": 0, "C": 0, "G": 0, "T": 0, "del": 0})
                        if b in c:
                            c[b] += 1
                if k13_here is not None:
                    for p in k13_pos:
                        if rpos <= p < rpos + n:
                            k13_here[p] = seq[qpos + p - rpos].upper()
                rpos += n
                qpos += n
            elif op in "DN":
                for p in want:
                    if rpos <= p < rpos + n:
                        counts.setdefault((gene, p), {"A": 0, "C": 0, "G": 0, "T": 0, "del": 0})["del"] += 1
                rpos += n
            elif op in "IS":
                qpos += n
        if k13_here:
            for codon_no in targets["k13_codons"]:
                p0 = 3 * (codon_no - 1) + 1
                cod = "".join(k13_here.get(p0 + i, "") for i in range(3))
                if len(cod) == 3 and cod in CODON:
                    aa = k13_codons.setdefault(codon_no, {})
                    aa[CODON[cod]] = aa.get(CODON[cod], 0) + 1
    if proc.wait() != 0:
        raise SystemExit("minimap2 failed on " + fastq)
    return counts, diff, k13_codons, n_aln


def majority(depth, ref_n, alt_n, min_cov):
    if depth < min_cov or depth == 0:
        return "NA"
    if alt_n / depth >= 0.5:
        return "1"
    if ref_n / depth >= 0.5:
        return "0"
    return "NA"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--samples", help="samples.csv (with --data-dir): run_name, barcode, sample_id, ena_run_accession")
    ap.add_argument("--data-dir", help="directory laid out by fetch_test_data.py")
    ap.add_argument("--fastq", nargs="*", default=[], help="SAMPLE=path.fastq.gz pairs (ad hoc mode)")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--min-cov", type=int, default=50)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()

    jobs = []   # (sample_id, run_name, barcode, accession, fastq)
    if a.samples:
        if not a.data_dir:
            ap.error("--samples needs --data-dir")
        with open(a.samples) as fh:
            for r in csv.DictReader(fh):
                fq = os.path.join(a.data_dir, r["run_name"], "fastq_pass", r["barcode"],
                                  r["ena_run_accession"] + ".fastq.gz")
                jobs.append((r["sample_id"], r["run_name"], r["barcode"], r["ena_run_accession"], fq))
    for pair in a.fastq:
        sid, fq = pair.split("=", 1)
        jobs.append((sid, "", "", "", fq))
    if not jobs:
        ap.error("give --samples/--data-dir or --fastq")
    for j in jobs:
        if not os.path.isfile(j[4]):
            raise SystemExit("missing FASTQ: " + j[4])

    refs = load_references()
    panel = load_panel(refs)
    k13_who = load_k13_who(refs)
    intervals = load_intervals()
    k13_codons = sorted({m["codon"] for m in k13_who})
    targets = {
        "positions": {(m["gene"], m["pos"]) for m in panel},
        "k13_codons": k13_codons,
        "k13_codon_pos": [3 * (c - 1) + 1 + i for c in k13_codons for i in range(3)],
    }

    os.makedirs(a.outdir, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        ref_fa = os.path.join(tmp, "amplicons.fa")
        with open(ref_fa, "w") as fh:
            for g in AMPLICONS:
                contig, seq = refs[g]
                fh.write(">%s\n%s\n" % (contig, seq))

        panel_rows, cov_rows, k13_rows = [], [], []
        for sid, run, bc, acc, fq in jobs:
            counts, diff, k13c, n_aln = count_sample(fq, ref_fa, refs, targets, a.threads)
            sys.stderr.write("%s: %d primary + supplementary alignments\n" % (sid, n_aln))
            base = {"sample_id": sid, "run_name": run, "barcode": bc, "ena_run_accession": acc}
            for m in panel:
                c = counts.get((m["gene"], m["pos"]), {"A": 0, "C": 0, "G": 0, "T": 0, "del": 0})
                depth = c["A"] + c["C"] + c["G"] + c["T"]
                ref_n, alt_n = c[m["ref"]], c[m["alt"]]
                gt = majority(depth, ref_n, alt_n, a.min_cov)
                if gt == "NA":
                    res = "NA"
                else:
                    res = str(int(gt == "1") ^ int(m["ref_is_mutant"]))
                alt_frac = alt_n / depth if depth else 0.0
                panel_rows.append(dict(base, snp_id=m["snp_id"], aa_mut_name=m["aa_mut_name"],
                                       gene=m["gene"], pos=m["pos"], ref=m["ref"], alt=m["alt"],
                                       ref_codon_3d7=m["ref_codon"],
                                       ref_is_mutant=str(m["ref_is_mutant"]).upper(),
                                       depth=depth, A=c["A"], C=c["C"], G=c["G"], T=c["T"],
                                       deletions=c["del"], ref_count=ref_n, alt_count=alt_n,
                                       alt_frac="%.4f" % alt_frac,
                                       expected_genotype=gt, expected_resistant=res,
                                       derivation=DERIVATION))
            for g in AMPLICONS:
                lo, hi = intervals.get(g, (1, len(refs[g][1])))
                d, run_depth, depths = diff[g], 0, []
                for p in range(1, hi + 1):
                    run_depth += d[p]
                    if p >= lo:
                        depths.append(run_depth)
                cov_rows.append(dict(base, amplicon=g, interval="%d-%d" % (lo, hi),
                                     median_depth=int(statistics.median(depths)),
                                     min_depth=min(depths), derivation=DERIVATION))
            for m in k13_who:
                aa = k13c.get(m["codon"], {})
                tot = sum(aa.values())
                top = max(aa, key=aa.get) if aa else "NA"
                k13_rows.append(dict(base, aa_change=m["aa_change"], classification=m["classification"],
                                     codon=m["codon"], ref_aa=m["ref_aa"], mut_aa=m["mut_aa"],
                                     codon_depth=tot, ref_aa_reads=aa.get(m["ref_aa"], 0),
                                     mut_aa_reads=aa.get(m["mut_aa"], 0), majority_aa=top,
                                     derivation=DERIVATION))

    for name, rows in (("expected_panel_calls.tsv", panel_rows),
                       ("expected_coverage.tsv", cov_rows),
                       ("expected_k13_who.tsv", k13_rows)):
        with open(os.path.join(a.outdir, name), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        sys.stderr.write("wrote %s (%d rows)\n" % (os.path.join(a.outdir, name), len(rows)))


if __name__ == "__main__":
    main()
