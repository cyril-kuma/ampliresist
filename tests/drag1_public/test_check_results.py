#!/usr/bin/env python3
"""Self-test of check_results.py on synthetic pipeline outputs built from the expected tables.

A faithful copy of the expected answer must PASS; each injected fault must FAIL the
check meant to catch it. No reads, containers or Nextflow needed.

Usage: python3 tests/drag1_public/test_check_results.py
"""
import csv
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
EXPECTED = os.path.join(HERE, "expected")
GENES = ["crt", "dhfr", "dhps", "mdr1", "k13", "csp", "msp1"]
MSP1_MIN_COV = 50


def read_tsv(name):
    with open(os.path.join(EXPECTED, name), newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def build(outdir, flip=None, drop=None, depth_x=None, low_cov=None, k13_hit=None,
          k13_class="validated", csp_change=None, csp_incomplete=None, csp_incomplete_mixed=None,
          msp1_extra=None, msp1_none=False):
    res = os.path.join(outdir, "04_resistance")
    os.makedirs(os.path.join(res, "02_genotype_calls"))
    os.makedirs(os.path.join(res, "01_coverage_qc"))
    with open(os.path.join(res, "02_genotype_calls", "t_panel_read_calls.csv"), "w", newline="") as fh:
        w = csv.writer(fh, quoting=csv.QUOTE_NONNUMERIC)
        w.writerow(["run", "ont_barcode", "sample_id", "snp_id", "aa_mut_name", "depth",
                    "alt_frac", "genotype", "resistant"])
        for r in read_tsv("expected_panel_calls.tsv"):
            key = (r["sample_id"], r["snp_id"])
            if key == drop:
                continue
            g, res_call, depth = r["expected_genotype"], r["expected_resistant"], int(r["depth"])
            if key == flip:
                g, res_call = "1", "1"
            if key == depth_x:
                depth *= 3
            w.writerow([r["run_name"], r["barcode"], r["sample_id"], r["snp_id"], r["aa_mut_name"],
                        depth, r["alt_frac"], "NA" if g == "NA" else int(g),
                        "NA" if res_call == "NA" else int(res_call)])
    samples = sorted({r["sample_id"] for r in read_tsv("expected_panel_calls.tsv")})
    with open(os.path.join(res, "02_genotype_calls", "t_csp_ctd_aa_changes_long.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sample_id", "codon_no", "change"])
        for s in samples:
            w.writerow([s, 301, "S301N"])
            w.writerow([s, 300, "synonymous"])      # synonymous codons are not amino-acid changes
        if csp_change:
            w.writerow([csp_change[0], csp_change[1], "%s%d%s" % ("N", csp_change[1], "K")])
    with open(os.path.join(res, "02_genotype_calls", "t_csp_ctd_haplotypes_samplerows.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sample_id", "status", "codons_uncalled", "haplotype", "mixed_codons"])
        for s in samples:
            if s == csp_incomplete:
                w.writerow([s, "incomplete", 2, "NA", csp_incomplete_mixed or "NA"])
                continue
            hap = "S301N"
            if csp_change and s == csp_change[0]:
                hap = "%s+%s" % (hap, "N%dK" % csp_change[1]) if csp_change[1] > 301 else "N%dK+%s" % (csp_change[1], hap)
            w.writerow([s, "called", 0, hap, "NA"])
    cov = read_tsv("expected_coverage.tsv")
    with open(os.path.join(res, "01_coverage_qc", "t_coverage_by_run_sample.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sample_id"] + ["%s_coverage_%s" % (g, s) for g in GENES for s in ("median", "above_threshold")])
        for s in sorted({c["sample_id"] for c in cov}):
            row = [s]
            for g in GENES:
                med = [c["median_depth"] for c in cov if c["sample_id"] == s and c["amplicon"] == g][0]
                ok = float(med) >= MSP1_MIN_COV if g == "msp1" else True
                row += [med, "FALSE" if low_cov == (s, g) or not ok else "TRUE"]
            w.writerow(row)
    msp1_up = [c["sample_id"] for c in cov if c["amplicon"] == "msp1" and float(c["median_depth"]) >= MSP1_MIN_COV]
    with open(os.path.join(res, "02_genotype_calls", "t_msp1_nref_genotype_calls_long.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sample_id", "snp_id", "Pos", "genotype"])
        for s in ([] if msp1_none else msp1_up) + ([msp1_extra] if msp1_extra else []):
            w.writerow([s, "msp1_1000_AG", 1000, 1])
    with open(os.path.join(res, "02_genotype_calls", "t_k13_variant_info.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sample_id", "snp_id", "aa_mut", "k13_marker_classification"])
        # A non-WHO kelch13 variant is allowed; it must not trip the paper check.
        w.writerow(["G22DBS22", "k13_1100_AG", "K367R", "not_listed"])
        if k13_hit:
            w.writerow([k13_hit, "k13_1741_GA", "C580Y", k13_class])


def run_check(outdir):
    p = subprocess.run([sys.executable, os.path.join(HERE, "check_results.py"), "--outdir", outdir],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    failed = {line.split()[1] for line in p.stdout.splitlines() if line.startswith("FAIL")}
    return p.returncode, failed, p.stdout


CASES = [
    ("faithful copy passes", {}, 0, set()),
    ("crt K76T flipped to resistant", {"flip": ("G22DBS22", "crt_227_AC")}, 1, {"majority", "paper"}),
    ("dhps A437G call flipped", {"flip": ("G22DBS47", "dhps_1310_GC")}, 1, {"majority"}),
    ("a panel row missing", {"drop": ("G22DBS25", "dhps_1837_GT")}, 1, {"panel"}),
    ("depth three times too high", {"depth_x": ("G22DBS84", "mdr1_551_AT")}, 1, {"depth"}),
    ("csp below threshold", {"low_cov": ("G22DBS25", "csp")}, 1, {"coverage"}),
    ("csp change outside residues 288-362", {"csp_change": ("G22DBS25", 200)}, 1, {"csp"}),
    ("csp change inside residues 288-362 passes", {"csp_change": ("G22DBS25", 350)}, 0, set()),
    ("csp haplotype incomplete though coverage is fine", {"csp_incomplete": "G22DBS84"}, 1, {"csp"}),
    ("csp haplotype incomplete in a mixed infection passes",
     {"csp_incomplete": "G22DBS84", "csp_incomplete_mixed": "298"}, 0, set()),
    ("msp1 of the venous mock sample below threshold", {"low_cov": ("G22B015_V1", "msp1")}, 1, {"coverage"}),
    ("msp1 calls for a sample without msp1 reads", {"msp1_extra": "G22DBS22"}, 1, {"msp1"}),
    ("no msp1 calls for the venous mock sample", {"msp1_none": True}, 1, {"msp1"}),
    ("WHO kelch13 validated marker reported", {"k13_hit": "G22DBS47"}, 1, {"paper"}),
    ("WHO kelch13 candidate marker reported",
     {"k13_hit": "G22DBS84", "k13_class": "candidate_or_associated"}, 1, {"paper"}),
]


def samples_mismatch_stops():
    """An expected answer whose samples are not in --samples must stop the check, not skip Table 2 for them."""
    with tempfile.TemporaryDirectory() as tmp:
        build(tmp)
        p = subprocess.run([sys.executable, os.path.join(HERE, "check_results.py"), "--outdir", tmp,
                            "--samples", os.path.join(HERE, "samples_dbs87.csv")],
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    ok = p.returncode != 0 and "not in" in p.stdout and "PASS" not in p.stdout
    print("%s  expected samples missing from --samples stop the check (exit %d)" % ("ok  " if ok else "FAIL", p.returncode))
    return ok


def main():
    bad = 0
    for name, kw, want_rc, want_failed in CASES:
        with tempfile.TemporaryDirectory() as tmp:
            build(tmp, **kw)
            rc, failed, out = run_check(tmp)
        ok = rc == want_rc and failed == want_failed
        print("%s  %s (exit %d, failed: %s)" % ("ok  " if ok else "FAIL", name, rc, ", ".join(sorted(failed)) or "none"))
        if not ok:
            bad += 1
            print(out)
    if not samples_mismatch_stops():
        bad += 1
    print("\n%d/%d cases behave as expected" % (len(CASES) + 1 - bad, len(CASES) + 1))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
