#!/usr/bin/env python3
"""Offline tests of the admixture benchmark's Python tools (no download, no container).

  python3 tests/admixture/test_admixture.py
"""
import csv
import os
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "drag1_public"))
import donor_counts  # noqa: E402
import fetch_data  # noqa: E402
import make_synthetic_flowcells as msf  # noqa: E402


def manifest():
    with open(os.path.join(HERE, "manifest.csv"), newline="") as fh:
        return list(csv.DictReader(fh))


class ManifestTest(unittest.TestCase):
    def setUp(self):
        self.rows = manifest()
        self.girgis = [r for r in self.rows if r["study"] == "PRJEB60231"]

    def test_girgis_has_the_211_drag1_runs_on_ten_flowcells(self):
        self.assertEqual(len(self.girgis), 211)
        self.assertEqual({r["flowcell"] for r in self.girgis},
                         {"DBS_A", "DBS_B", "DBS_C", "DBS_D", "VB_A", "VB_B", "VB_C", "VB_D", "VB_E", "VB_F"})
        self.assertEqual(sum(r["flowcell"].startswith("DBS") for r in self.girgis), 88)

    def test_flowcell_and_barcode_identify_one_run(self):
        for rows in (self.girgis, self.rows):
            keys = [(r["flowcell"], r["barcode"]) for r in rows]
            self.assertEqual(len(keys), len(set(keys)))
            self.assertEqual(len({r["run_accession"] for r in rows}), len(rows))

    def test_every_row_can_be_verified_after_download(self):
        for r in self.rows:
            self.assertRegex(r["fastq_md5"], r"^[0-9a-f]{32}$", r["run_accession"])
            self.assertGreater(int(r["read_count"]), 0, r["run_accession"])
            self.assertGreater(int(r["base_count"]), 0, r["run_accession"])
            self.assertTrue(r["fastq_url"].startswith("https://ftp.sra.ebi.ac.uk/"), r["run_accession"])
            self.assertIn(r["donor_kind"], ("field", "lab_line", "lab_mixture"))

    def test_the_public_test_samples_agree_with_supplementary_table_6(self):
        by_acc = {r["run_accession"]: r for r in self.rows}
        with open(os.path.join(HERE, "..", "drag1_public", "samples.csv"), newline="") as fh:
            for s in csv.DictReader(fh):
                m = by_acc[s["ena_run_accession"]]
                self.assertEqual((m["fastq_md5"], m["read_count"]), (s["fastq_md5"], s["read_count"]))
                # A standalone mock sample (run_name MOCK_*) relabels a run that also sits on a real flowcell.
                if not s["run_name"].startswith("MOCK_"):
                    self.assertEqual((m["flowcell"], m["barcode"]), (s["run_name"], s["barcode"]))

    def test_decesare_lab_lines_are_labelled_by_sample_title(self):
        lines = [r for r in self.rows if r["donor_kind"] == "lab_line"]
        self.assertTrue(lines)
        for r in lines:
            self.assertRegex(r["sample_label"], r"\((3D7|Dd2|HB3|GB4|Cam\w+)( \(\d+\))?\)$")
        for r in self.rows:
            if r["donor_kind"] == "lab_mixture":
                self.assertRegex(r["sample_label"], r"[+\[]")


class ToolsTest(unittest.TestCase):
    def test_fetch_filters_and_reuses_the_public_fetcher_shape(self):
        rows = fetch_data.load(os.path.join(HERE, "manifest.csv"), flowcells=["DBS_A"], limit=3)
        self.assertEqual(len(rows), 3)
        s = fetch_data.as_sample(rows[0])
        for k in ("sample_id", "run_name", "barcode", "ena_run_accession", "fastq_md5", "read_count", "base_count"):
            self.assertIn(k, s)

    def test_donor_counts_reads_the_pipeline_own_settings(self):
        cfg = donor_counts.pipeline_settings()
        self.assertTrue(cfg["image"].endswith("/ampliresist-minimap2-samtools:2.31-1.25"))
        self.assertEqual(cfg["align_args"], "-ax map-ont --MD")
        self.assertEqual(cfg["index_args"], "-x map-ont")
        self.assertEqual(sorted(cfg["refs"]), ["crt", "csp", "dhfr", "dhps", "k13", "mdr1", "msp1"])
        sh = donor_counts.script(cfg, "/repo", "/reads/x.fastq.gz", "/out", "DBS_A_barcode01", 2)
        self.assertIn("minimap2 -ax map-ont --MD -t 2", sh)
        self.assertIn("pileup_base_counts.sh", sh)
        self.assertIn("/out/DBS_A_barcode01_dhps.base_counts.tsv", sh)

    def test_synthetic_sheet_row_lines_up_with_the_pipeline_columns(self):
        row = msf.sheet_row("MIX_DBS_A", "barcode03", "MIX_DBS_A_barcode03", "DBS_A", "note")
        self.assertEqual(len(row), len(msf.ft.SHEET_COLUMNS))
        r = dict(zip(msf.ft.SHEET_COLUMNS, row))
        self.assertEqual((r["ont_multiplex_group"], r["ont_barcode"], r["sample_id"]),
                         ("MIX_DBS_A", "barcode03", "MIX_DBS_A_barcode03"))

    def test_synthetic_plan_uses_distinct_pairs_and_every_share(self):
        p = msf.plan({"barcode%02d" % i for i in range(1, 9)}, "DBS_A", 24, [8000, 16000], 1)
        self.assertEqual(len(p), 24)
        self.assertEqual(len({(a, b) for a, b, _, _ in p}), 24)
        self.assertTrue(all(a != b for a, b, _, _ in p))
        self.assertEqual({s for _, _, s, _ in p}, set(msf.SHARES))
        self.assertEqual(p, msf.plan({"barcode%02d" % i for i in range(1, 9)}, "DBS_A", 24, [8000, 16000], 1))


if __name__ == "__main__":
    unittest.main(verbosity=1)
