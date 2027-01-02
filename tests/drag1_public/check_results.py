#!/usr/bin/env python3
"""Pass/fail check of a `-profile test` run against answers that do not come from the pipeline.

Two independent sources, labelled in tests/drag1_public/expected/ on every row:

  reads-only  expected_panel_calls.tsv, expected_coverage.tsv, expected_k13_who.tsv:
              written by derive_expected.py from the same public reads with its own
              alignment and base counting (minimap2 + a CIGAR walk in Python; no
              samtools mpileup, no pipeline BAMs, no pipeline R code).
  paper       paper_table2_navrongo_dbs.tsv: Girgis et al. 2023 Table 2, Navrongo DBS
              column (n = 87). The four dried-blood-spot test samples are among those 87, so a marker
              the paper found in 0 of 87 must not have a resistant majority in any of
              them; nor may any carry a WHO-classified kelch13 marker.

Checks (each prints PASS or FAIL with the cells that differ):
  1. outputs     the stage 12-13 tables exist, one of each
  2. panel rows  exactly one row per test sample x key panel marker (5 x 17), nothing else
  3. majority    `genotype` (1 = non-reference majority, 0, NA) equals the reads-only
                 majority call in every cell, and `resistant` equals the reads-only
                 call with polarity applied (the 3D7 reference carries dhps A437G)
  4. depth       the pipeline's read depth at each marker is within a factor of
                 --depth-tolerance of the reads-only depth (catches swapped samples or
                 a wrong position even when the call happens to agree)
  5. coverage    every test sample passes the coverage threshold on crt, dhfr, dhps,
                 mdr1, k13 and csp, as the reads-only medians (all >= 235x) say it must;
                 msp1 passes the threshold exactly where the reads-only median does
                 (the venous-blood mock sample, whose reads carry msp1) and fails it
                 where that median is below it (the dried blood spots, msp1 not amplified)
  6. msp1        the msp1 calls table is written, and lists records only for samples
                 whose msp1 reads pass the threshold, and at least one for each of them
  7. paper       no zero-count marker of Table 2 is resistant in any dried blood spot, and
                 the kelch13 table lists no WHO-classified marker for them. Table 2 is
                 the Navrongo DBS column, so it does not bear on the venous mock sample
  8. reads vs paper  the reads-only answer itself satisfies the paper's constraints
                 (a sanity check on the expected answer, independent of the run)
  9. csp         the csp C-terminal tables: one haplotype row per test sample, each read
                 completely (coverage above threshold; incomplete only in a sample that also shows mixed
                 codons, since a mixed infection leaves a codon with no majority base uncalled), each
                 haplotype equal to its amino-acid changes, and no amino-acid change outside
                 residues 288-362, the range Girgis et al. 2023 report for Ghana

Exit status 0 only when every check passes.

Usage:
  tests/drag1_public/check_results.py --outdir results_test
  tests/drag1_public/check_results.py --outdir results_dbs87 --expected-dir tests/drag1_public/expected_dbs87 \\
      --samples tests/drag1_public/samples_dbs87.csv
Python 3.8+ standard library only.
"""
import argparse
import csv
import glob
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
GENES = ["crt", "dhfr", "dhps", "mdr1", "k13", "csp"]
CSP_PAPER_RANGE = (288, 362)   # Girgis et al. 2023: no csp variant outside these residues
MSP1_MIN_COV = 50     # the production default of --min_cov, which the test profile states


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_csv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def norm_call(v):
    """Pipeline CSV values to '1' / '0' / 'NA' (R writes NA, TRUE/FALSE or 1/0)."""
    v = (v or "").strip().strip('"')
    if v in ("", "NA", "NaN"):
        return "NA"
    if v.upper() == "TRUE":
        return "1"
    if v.upper() == "FALSE":
        return "0"
    return str(int(float(v)))


class Report:
    def __init__(self):
        self.failed = []

    def result(self, name, problems, ok_msg):
        if problems:
            self.failed.append(name)
            print("FAIL  %-15s %d problem(s)" % (name, len(problems)))
            for p in problems[:40]:
                print("        " + p)
            if len(problems) > 40:
                print("        ... and %d more" % (len(problems) - 40))
        else:
            print("PASS  %-15s %s" % (name, ok_msg))


def find_one(outdir, pattern, rep, name):
    hits = sorted(glob.glob(os.path.join(outdir, pattern)))
    if len(hits) != 1:
        return None, "%s: expected exactly one file matching %s, found %d" % (name, pattern, len(hits))
    return hits[0], None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", required=True, help="the run's --outdir (results_test for -profile test)")
    ap.add_argument("--expected-dir", default=os.path.join(HERE, "expected"))
    ap.add_argument("--samples", default=os.path.join(HERE, "samples.csv"))
    ap.add_argument("--min-cov", type=float, default=MSP1_MIN_COV,
                    help="the run's --min_cov (default 50, as in the test profile)")
    ap.add_argument("--depth-tolerance", type=float, default=1.1,
                    help="allowed ratio between pipeline and reads-only depth (default 1.1)")
    a = ap.parse_args()
    rep = Report()

    exp_panel = read_tsv(os.path.join(a.expected_dir, "expected_panel_calls.tsv"))
    exp_cov = read_tsv(os.path.join(a.expected_dir, "expected_coverage.tsv"))
    exp_k13 = read_tsv(os.path.join(a.expected_dir, "expected_k13_who.tsv"))
    paper = read_tsv(os.path.join(HERE, "expected", "paper_table2_navrongo_dbs.tsv"))
    samples = sorted({r["sample_id"] for r in exp_panel})
    # Table 2 is about Navrongo dried blood spots only; the venous mock sample is outside it.
    sheet = read_csv(a.samples)
    unlisted = sorted(set(samples) - {r["sample_id"] for r in sheet})
    if unlisted:
        sys.exit("%d sample(s) of %s are not in %s (%s): pass the --samples list the expected answer was derived "
                 "from, or the Table 2 checks would skip them" % (len(unlisted), a.expected_dir, a.samples, ", ".join(unlisted[:5])))
    dbs = {r["sample_id"] for r in sheet if r["sample_type"] == "Dried blood spot"}
    zero_markers = {r["aa_mut_name"] for r in paper
                    if r["navrongo_dbs_mutant"] == "0" and r["aa_mut_name"] != "K13_WHO"}
    print("Checking %s against %d reads-only panel cells (%d samples) and %d paper zero-count markers + kelch13"
          % (a.outdir, len(exp_panel), len(samples), len(zero_markers)))

    # 1. outputs ------------------------------------------------------------
    res = os.path.join(a.outdir, "04_resistance")
    problems, files = [], {}
    for key, pattern in (("panel", "02_genotype_calls/*_panel_read_calls.csv"),
                         ("k13", "02_genotype_calls/*_k13_variant_info.csv"),
                         ("csp_haps", "02_genotype_calls/*_csp_ctd_haplotypes_samplerows.csv"),
                         ("csp_changes", "02_genotype_calls/*_csp_ctd_aa_changes_long.csv"),
                         ("coverage", "01_coverage_qc/*_coverage_by_run_sample*.csv")):
        path, err = find_one(res, pattern, rep, key)
        if err:
            problems.append(err)
        files[key] = path
    path, err = find_one(res, "02_genotype_calls/*_msp1_nref_genotype_calls_long.csv", rep, "msp1")
    if err:
        problems.append(err)
    files["msp1"] = path
    rep.result("outputs", problems, "found " + ", ".join(
        os.path.relpath(p, a.outdir) for p in files.values() if p))
    if problems:
        print("\nRESULT: FAIL (outputs missing; is --outdir the run's output folder?)")
        sys.exit(1)

    # 2. panel rows ----------------------------------------------------------
    panel = read_csv(files["panel"])
    got = {}
    dups = []
    for r in panel:
        k = (r["sample_id"], r["snp_id"])
        if k in got:
            dups.append("%s %s appears more than once" % k)
        got[k] = r
    want = {(r["sample_id"], r["snp_id"]): r for r in exp_panel}
    problems = dups[:]
    problems += ["missing: %s %s" % k for k in sorted(set(want) - set(got))]
    problems += ["unexpected: %s %s" % k for k in sorted(set(got) - set(want))]
    rep.result("panel rows", problems, "%d rows = %d samples x %d markers"
               % (len(got), len(samples), len(want) // max(1, len(samples))))

    # 3. majority calls ------------------------------------------------------
    problems = []
    n = 0
    for k, e in sorted(want.items()):
        g = got.get(k)
        if g is None:
            continue
        n += 1
        pg, pr = norm_call(g.get("genotype")), norm_call(g.get("resistant"))
        if pg != e["expected_genotype"] or pr != e["expected_resistant"]:
            problems.append("%s %-12s %-11s pipeline genotype=%s resistant=%s (alt_frac %s) | reads-only genotype=%s resistant=%s (alt_frac %s)"
                            % (k[0], e["aa_mut_name"], k[1], pg, pr, g.get("alt_frac"),
                               e["expected_genotype"], e["expected_resistant"], e["alt_frac"]))
    n_mut = sum(1 for e in want.values() if e["expected_resistant"] == "1")
    n_na = sum(1 for e in want.values() if e["expected_genotype"] == "NA")
    rep.result("majority", problems, "%d/%d cells agree (%d resistant, %d NA by the no-majority rule)"
               % (n, len(want), n_mut, n_na))

    # 4. depth ---------------------------------------------------------------
    problems = []
    worst = 1.0
    for k, e in sorted(want.items()):
        g = got.get(k)
        if g is None:
            continue
        pd, ed = float(g["depth"]), float(e["depth"])
        ratio = (pd / ed) if ed else float("inf")
        dev = max(ratio, 1 / ratio) if ratio > 0 else float("inf")
        worst = max(worst, dev)
        if dev > a.depth_tolerance:
            problems.append("%s %s pipeline depth %d vs reads-only %d" % (k[0], k[1], pd, ed))
    rep.result("depth", problems, "pipeline depth within x%.2f of reads-only everywhere (tolerance x%.2f)"
               % (worst, a.depth_tolerance))

    # 5. coverage ------------------------------------------------------------
    cov = {r["sample_id"]: r for r in read_csv(files["coverage"])}
    problems = []
    msp1_up = set()
    for e in exp_cov:
        if e["amplicon"] not in GENES + ["msp1"]:
            continue
        s, gene = e["sample_id"], e["amplicon"]
        row = cov.get(s)
        if row is None:
            problems.append("%s: no row in %s" % (s, os.path.basename(files["coverage"])))
            continue
        flag = norm_call(row.get("%s_coverage_above_threshold" % gene))
        want_flag = "1"
        if gene == "msp1":
            want_flag = "1" if float(e["median_depth"]) >= a.min_cov else "0"
            if want_flag == "1":
                msp1_up.add(s)
        if flag != want_flag:
            problems.append("%s %s: pipeline coverage_above_threshold=%s (expected %s), median %s; reads-only median %s"
                            % (s, gene, row.get("%s_coverage_above_threshold" % gene), want_flag,
                               row.get("%s_coverage_median" % gene), e["median_depth"]))
    problems = sorted(set(problems))
    rep.result("coverage", problems, "all %d samples above threshold on %s; msp1 above it in %s only"
               % (len(samples), ", ".join(GENES), ", ".join(sorted(msp1_up)) or "no sample"))

    # 6. msp1 calls ---------------------------------------------------------
    recs = {}
    for r in read_csv(files["msp1"]):
        recs[r["sample_id"]] = recs.get(r["sample_id"], 0) + 1
    problems = ["%s: %d msp1 record(s) but its msp1 reads are below the threshold" % (s, n)
                for s, n in sorted(recs.items()) if s not in msp1_up]
    problems += ["%s: msp1 reads pass the threshold but the msp1 table has no record" % s
                 for s in sorted(msp1_up) if s not in recs]
    rep.result("msp1", problems, "%d msp1 records, all in %s"
               % (sum(recs.values()), ", ".join(sorted(recs)) or "no sample"))

    # 7. paper constraints on the pipeline output ---------------------------
    problems = []
    for k, g in sorted(got.items()):
        if k[0] in dbs and g["aa_mut_name"] in zero_markers and norm_call(g.get("resistant")) == "1":
            problems.append("%s %s resistant, but Table 2 has 0/87 Navrongo DBS" % (k[0], g["aa_mut_name"]))
    # Stage 13 writes the WHO catalogue's class (validated, candidate_or_associated)
    # or "not_listed"; any listed class is a WHO marker.
    for r in read_csv(files["k13"]):
        cls = (r.get("k13_marker_classification") or "").strip().lower()
        if r["sample_id"] in dbs and cls not in ("", "na", "not_listed"):
            problems.append("%s kelch13 %s (%s), but Table 2 has no kelch13 marker in Navrongo DBS"
                            % (r["sample_id"], r.get("aa_mut") or r.get("snp_id"), cls))
    rep.result("paper", problems, "no zero-count Table 2 marker resistant and no WHO kelch13 marker in %d dried blood spots"
               % len(dbs))

    # 8. reads-only answer vs paper -----------------------------------------
    problems = []
    for e in exp_panel:
        if e["sample_id"] in dbs and e["aa_mut_name"] in zero_markers and e["expected_resistant"] == "1":
            problems.append("reads-only: %s %s resistant" % (e["sample_id"], e["aa_mut_name"]))
    for e in exp_k13:
        if e["sample_id"] in dbs and e["majority_aa"] != e["ref_aa"]:
            problems.append("reads-only: %s kelch13 %s majority %s" % (e["sample_id"], e["aa_change"], e["majority_aa"]))
    rep.result("reads vs paper", problems, "the reads-only answer agrees with Table 2's zero counts and kelch13")

    # 9. csp C-terminal haplotypes ------------------------------------------
    problems = []
    haps = {r["sample_id"]: r for r in read_csv(files["csp_haps"])}
    for sid in samples:
        h = haps.get(sid)
        if h is None:
            problems.append("%s: no row in the csp haplotype table" % sid)
        elif h["status"] != "called" or h["haplotype"] in ("", "NA"):
            # A codon with no base at half the reads or more is uncalled by design, as in a mixed
            # infection; the table lists mixed codons only among the called ones, so an incomplete
            # row is a fault only when the sample shows no mixing at all.
            mixed = [c for c in (h.get("mixed_codons") or "").split("+") if c and c != "NA"]
            if not mixed:
                problems.append("%s: csp haplotype not read completely (status %s, %s codons uncalled, none mixed), "
                                "though its csp coverage is above threshold" % (sid, h["status"], h.get("codons_uncalled")))
    aa_changes = {}
    for r in read_csv(files["csp_changes"]):
        if r["sample_id"] not in samples or r["change"] == "synonymous":
            continue
        aa_changes.setdefault(r["sample_id"], []).append(r["change"])
        codon = int(r["codon_no"])
        if not CSP_PAPER_RANGE[0] <= codon <= CSP_PAPER_RANGE[1]:
            problems.append("%s csp %s is outside residues %d-%d, where the paper reports every variant"
                            % (r["sample_id"], r["change"], CSP_PAPER_RANGE[0], CSP_PAPER_RANGE[1]))
    for sid, h in sorted(haps.items()):
        if sid in samples and h["status"] == "called":
            want = "+".join(sorted(aa_changes.get(sid, []), key=lambda c: int(re.sub(r"\D", "", c)))) or "3D7"
            if h["haplotype"] != want:
                problems.append("%s csp haplotype %s differs from its changes %s" % (sid, h["haplotype"], want))
    n_ch = sum(len(v) for v in aa_changes.values())
    n_inc = sum(1 for sid in samples if sid in haps and haps[sid]["status"] != "called")
    rep.result("csp", problems, "%d samples, %d read completely over the C-terminal window and %d incomplete, each in a sample with mixed codons; "
               "%d amino-acid changes, all within residues %d-%d"
               % (len(samples), len(samples) - n_inc, n_inc, n_ch, CSP_PAPER_RANGE[0], CSP_PAPER_RANGE[1]))

    print()
    if rep.failed:
        print("RESULT: FAIL (%s)" % ", ".join(rep.failed))
        sys.exit(1)
    print("RESULT: PASS (all %d checks)" % 9)


if __name__ == "__main__":
    main()
