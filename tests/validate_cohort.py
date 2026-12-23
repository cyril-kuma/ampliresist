#!/usr/bin/env python3
"""Post-run validation of a pooled-cohort result.

A green Nextflow run only means every process exited 0. It says nothing about
whether the science is right: this pipeline has already shipped, with exit code 0,
(a) a coverage table whose sample_id column contained gene names, and (b) a
15,625-row cartesian blow-up caused by a control that is re-sequenced on every
flowcell. These are the checks that would have caught both.

Everything is derived from the inputs -- there are no hardcoded cohort sizes, so
this works for 96 samples or 6,000.

    tests/validate_cohort.py --outdir ../05_results/v2 \
                             --input assets/runs.csv \
                             --samplesheet assets/samplesheet.xlsx \
                             [--expect-control-call PC:C580Y] \
                             [--baseline <old per-run 04_downstream dir>]
"""
import argparse
import collections
import csv
import pathlib
import sys

# The single control-ID list shared with the R stages (bin/_controls.R).
CONTROL_FILE = (pathlib.Path(__file__).resolve().parent.parent
                / "assets" / "resources" / "control_ids.txt")


def load_control_ids(path=CONTROL_FILE):
    lines = (ln.strip() for ln in pathlib.Path(path).read_text().splitlines())
    return {ln for ln in lines if ln and not ln.startswith("#")}


CONTROL_IDS = load_control_ids()
# "PC" is accepted as a control (it is in control_ids.txt), but its identity is
# still to be confirmed by the lab, so nothing here asserts what it genotypes as.
GENES = {"crt", "dhfr", "dhps", "mdr1", "k13", "csp", "msp1"}

fails = []


def check(ok, msg):
    print(("  PASS  " if ok else "  FAIL  ") + msg)
    if not ok:
        fails.append(msg)


def read_csv(p):
    with open(p) as fh:
        return list(csv.DictReader(fh))


def one(d, pat):
    hits = sorted(pathlib.Path(d).glob(pat))
    if not hits:
        sys.exit(f"MISSING: {d}/{pat}")
    return hits[0]


def base_id(s):
    # Trim: a sheet cell "PC " is still the positive control.
    return s.split("__", 1)[0].strip()


def is_control(sample_id):
    return base_id(sample_id) in CONTROL_IDS


def kh2_controls(sample_ids):
    """Distinct base ids of the KH2 (k13 C580Y) controls present."""
    return {b for b in map(base_id, sample_ids) if b in CONTROL_IDS and "KH2" in b}


def clean(v):
    """A workbook cell as the R stages see it: text, surrounding whitespace removed."""
    return "" if v is None else str(v).strip()


def parse_control_calls(specs):
    """--expect-control-call SAMPLE_ID:AA_MUT, repeatable -> {sample_id: {aa_mut}}."""
    out = {}
    for spec in specs:
        sid, sep, mut = spec.partition(":")
        if not sep or not sid.strip() or not mut.strip():
            sys.exit(f"--expect-control-call wants SAMPLE_ID:AA_MUT (e.g. PC:C580Y), got {spec!r}")
        out.setdefault(sid.strip(), set()).add(mut.strip())
    return out


def expected_cohort(samplesheet, runs_csv, sheet):
    """Cohort size = sample-sheet rows whose ont_multiplex_group is in --input.

    Derived, never hardcoded: the whole point is that this scales with the run.
    """
    import openpyxl
    runs = {clean(r["run_name"]) for r in read_csv(runs_csv)}
    wb = openpyxl.load_workbook(samplesheet, read_only=True, data_only=True)
    rows = list(wb[sheet].iter_rows(values_only=True))
    hdr = [clean(h) for h in rows[0]]
    gi, si = hdr.index("ont_multiplex_group"), hdr.index("sample_id")
    # Trimmed as the R stages trim them: a run name "RUN1 " is still RUN1.
    members = [(clean(r[gi]), clean(r[si])) for r in rows[1:] if clean(r[gi]) in runs]
    return runs, members


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--input", required=True)
    ap.add_argument("--samplesheet", required=True)
    ap.add_argument("--sheet", default="samplesheet")
    ap.add_argument("--baseline", help="optional: an older per-run 04_downstream dir to compare scale against")
    ap.add_argument("--expect-control-call", action="append", default=[], metavar="SAMPLE_ID:AA_MUT",
                    help="a positive control and the k13 call it must make in every run it was "
                         "sequenced on, e.g. PC:C580Y once the lab has confirmed what PC is "
                         "(repeatable; the KH2 C580Y check always runs)")
    a = ap.parse_args()
    expected_calls = parse_control_calls(a.expect_control_call)

    res = pathlib.Path(a.outdir) / "04_resistance"
    runs, members = expected_cohort(a.samplesheet, a.input, a.sheet)
    n_expected = len(members)
    n_controls = sum(1 for _, s in members if is_control(s))
    n_field = n_expected - n_controls

    print("=" * 78)
    print(f"COHORT: {len(runs)} run(s), {n_expected} sequencing instances "
          f"({n_field} field + {n_controls} control)")
    print("=" * 78)

    # --- 1. coverage table -------------------------------------------------
    print("\n1. COVERAGE TABLE")
    cov = read_csv(one(res / "01_coverage_qc", "*coverage_by_run_sample*.csv"))
    ids = [r["sample_id"] for r in cov]
    print(f"  rows: {len(cov)}   e.g. {ids[:4]}")

    check(not (set(ids) & GENES),
          "sample_id holds sample names, not gene names")

    # Scales with the cohort: one row per sample, never more. Fewer is legitimate
    # (a barcode below --min_barcode_dir_size, e.g. an empty negative control).
    check(len(cov) <= n_expected,
          f"coverage rows <= cohort size, i.e. no merge fan-out "
          f"({len(cov)} <= {n_expected})")

    dupes = [k for k, v in collections.Counter(ids).items() if v > 1]
    check(not dupes, f"sample_id is unique in the coverage table {dupes[:3] or ''}")

    dropped = n_expected - len(cov)
    if dropped:
        print(f"  note: {dropped} instance(s) produced no coverage "
              f"(expected for an empty negative control)")

    # --- 2. frequencies ----------------------------------------------------
    print("\n2. FREQUENCIES")
    freq = read_csv(one(res / "03_frequencies", "drug_resistance_frequencies_*.csv"))
    nc = [int(r["n_callable"]) for r in freq if r["n_callable"] not in ("", "NA")]
    check(bool(nc) and max(nc) > 0,
          f"at least one marker is callable (max n_callable={max(nc) if nc else 0})")

    totals = {int(r["n_total"]) for r in freq if r["n_total"]}
    check(totals == {n_field},
          f"n_total == field-sample count, i.e. controls excluded ({totals} vs {n_field})")

    # Callability is a property of the CODON, not the gene: a gene can hold both a
    # well-covered marker and a masked one (e.g. by the run background check) with
    # n_callable = 0. Keying a dict on gene silently kept whichever SNP came last, so MDR1 reported 0
    # callable when mdr1_256_AT is callable in every sample. Report the best-covered
    # marker per gene, and name any masked ones rather than letting them overwrite.
    by_gene = {}
    for r in freq:
        if r["n_callable"] in ("", "NA"):
            continue
        g = r["gene"]
        by_gene[g] = max(by_gene.get(g, 0), int(r["n_callable"]))
    masked = [r["SNP"] for r in freq
              if r["n_callable"] in ("", "NA", "0") or r.get("callable") == "not_callable"]
    print(f"  n_callable by gene (best-covered marker): {by_gene}")
    if masked:
        print(f"  not callable in any sample (uncovered, or masked by the run background check): {masked}")
    check(all(v <= n_field for v in by_gene.values()),
          "no gene reports more callable samples than exist")

    # --- 3. controls -------------------------------------------------------
    print("\n3. CONTROLS")
    k13 = read_csv(one(res / "02_genotype_calls", "*k13_variant_info.csv"))
    val = [r for r in k13 if r.get("k13_marker_classification") == "validated"]
    ctrl_hits = {r["sample_id"] for r in val if is_control(r["sample_id"])}
    field_hits = {r["sample_id"] for r in val if not is_control(r["sample_id"])}
    print(f"  k13 rows: {len(k13)};  WHO-validated calls: {len(val)}")
    for s in sorted(ctrl_hits)[:6]:
        print(f"    control {s}")

    # The KH2 control MUST call C580Y.
    pos = kh2_controls(s for _, s in members)
    if pos:
        check(any(r["aa_mut"] == "C580Y" and base_id(r["sample_id"]) in pos for r in val),
              f"KH2 control {'/'.join(sorted(pos))} calls k13 C580Y")
    else:
        print("  (no KH2 control in this cohort - skipping the C580Y check)")

    # Controls named with --expect-control-call: each sequencing instance must make
    # the call. All k13 rows count, not only WHO-validated ones.
    for ctrl in sorted(expected_calls):
        inst = sorted(s for _, s in members if base_id(s) == ctrl)
        if not inst:
            check(False, f"expected control {ctrl} is in the cohort (--expect-control-call)")
            continue
        for mut in sorted(expected_calls[ctrl]):
            hits = {r["sample_id"] for r in k13
                    if base_id(r["sample_id"]) == ctrl and clean(r.get("aa_mut")) == mut}
            check(len(hits) >= len(inst),
                  f"control {ctrl} calls k13 {mut} ({len(hits)} of {len(inst)} sequencing instance(s))")

    if field_hits:
        print(f"  {len(field_hits)} FIELD sample(s) carry a validated ART-R marker: "
              f"{sorted(field_hits)[:5]}")

    # --- 4. run-level background check -------------------------------------
    print("\n4. RUN BACKGROUND CHECK")
    qc_files = sorted((res / "02_genotype_calls").glob("*_run_qc.csv"))
    check(bool(qc_files), "run-level background check table (*_run_qc.csv) is present")
    for r in (read_csv(qc_files[0]) if qc_files else []):
        print(f"  {r['run']}: {r['status']}  (max share {r['max_share']}; {r['reasons'] or 'no notes'})")
        check(r["status"] != "FAIL",
              f"run {r['run']} passes the background check (genotypes safe to read per sample)")
        if r["status"] == "NOT_ASSESSABLE":
            print(f"  note: run {r['run']} could not be assessed; its genotypes are unchecked")

    # --- 5. optional scale comparison against a known-good per-run baseline --
    if a.baseline:
        print("\n5. SCALE vs BASELINE")
        base = pathlib.Path(a.baseline)
        # Older outputs may hold only the stage 15 copy of this table.
        legacy = base / "04_summary/tables/summary_drug_resistance_frequencies_.csv"
        old = read_csv(legacy if legacy.exists() else
                       one(base / "03_frequencies", "drug_resistance_frequencies_*.csv"))
        old_gene = {r["gene"]: int(r["n_callable"])
                    for r in old if r["n_callable"] not in ("", "NA")}
        print(f"  baseline n_callable: {old_gene}")
        print("  NOTE: a clean integer multiple across runs is NOT proof of correctness -")
        print("        it is exactly what duplicated input data looks like.")
        for g in sorted(set(old_gene) & set(by_gene)):
            if old_gene[g]:
                print(f"    {g:5} baseline={old_gene[g]:>4}  cohort={by_gene[g]:>4}  "
                      f"x{by_gene[g] / old_gene[g]:.1f}")

    print()
    print("=" * 78)
    print("RESULT:", "ALL CHECKS PASSED" if not fails else f"{len(fails)} CHECK(S) FAILED")
    for f in fails:
        print("   FAILED:", f)
    print("=" * 78)
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
