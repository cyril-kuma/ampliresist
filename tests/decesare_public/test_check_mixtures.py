#!/usr/bin/env python3
"""Unit tests for check_mixtures.py on synthetic alignments: no reads, no minimap2, no network."""
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check_mixtures as cm  # noqa: E402


def sam(flag, pos, cigar, seq):
    return "r\t%d\tref\t%d\t60\t%s\t*\t0\t0\t%s\t*\n" % (flag, pos, cigar, seq)


def counts_for(fractions, n=200):
    """Reads over positions 1-4: position p holds base `alt` in fraction fractions[p] of n reads."""
    c = {}
    for p, (ref, alt, f) in enumerate(fractions, start=1):
        k = round(n * f)
        c[p] = {ref: n - k, alt: k} if k else {ref: n}
    return c


# Four positions; each clone has one private base (pos 1 -> A, pos 2 -> C, pos 3 -> G, pos 4 -> T), two clones
# share the rest, so each position identifies exactly one clone. Three copies of each so the median has 3 positions.
ALLELES = {
    "X": {1: "A", 2: "T", 3: "T", 4: "T", 5: "A", 6: "A", 7: "T", 8: "T", 9: "T", 10: "T"},
    "Y": {1: "T", 2: "C", 3: "T", 4: "T", 5: "T", 6: "T", 7: "C", 8: "T", 9: "C", 10: "T"},
    "Z": {1: "T", 2: "T", 3: "G", 4: "T", 5: "T", 6: "T", 7: "T", 8: "G", 9: "T", 10: "G"},
}


class CountBases(unittest.TestCase):
    def test_cigar_walk_and_flags(self):
        lines = ["@HD\tVN:1.6\n",
                 sam(0, 3, "2M1D2M", "ACGT"),      # positions 3,4 then 6,7
                 sam(2048, 3, "4M", "TTTT"),        # supplementary: ignored
                 sam(256, 3, "4M", "TTTT"),         # secondary: ignored
                 sam(4, 3, "4M", "TTTT"),           # unmapped flag: ignored
                 sam(16, 2, "1S2M1I1M", "GACTG")]   # 2,3 then insertion, then 4
        c = cm.count_bases(lines)
        self.assertEqual(c[3], {"A": 1, "C": 1})
        self.assertEqual(c[4], {"C": 1, "G": 1})
        self.assertEqual(c[6], {"G": 1})
        self.assertNotIn(5, c)

    def test_clone_alleles_needs_depth_and_majority(self):
        c = {1: {"A": 95, "T": 5}, 2: {"A": 60, "T": 40}, 3: {"A": 9}}
        self.assertEqual(cm.clone_alleles(c, 50, 0.8), {1: "A"})


class Estimate(unittest.TestCase):
    def test_private_alleles(self):
        p = cm.private_alleles(ALLELES)
        self.assertEqual(p["X"], {1: "A", 5: "A", 6: "A"})
        self.assertEqual(p["Y"], {2: "C", 7: "C", 9: "C"})
        self.assertEqual(set(p["Z"]), {3, 8, 10})

    def test_missing_call_removes_position(self):
        a = {c: dict(v) for c, v in ALLELES.items()}
        del a["Z"][1]
        self.assertNotIn(1, cm.private_alleles(a)["X"])

    def _mix(self, px, py, pz):
        c = {}
        for pos in range(1, 11):
            d = {}
            for clone, prop in (("X", px), ("Y", py), ("Z", pz)):
                b = ALLELES[clone][pos]
                d[b] = d.get(b, 0) + round(1000 * prop)
            c[pos] = d
        return c

    def test_estimate_reads_each_clone_at_its_private_positions(self):
        priv = cm.private_alleles(ALLELES)
        est = cm.estimate(self._mix(0.25, 0.75, 0.0), priv, 100)
        self.assertAlmostEqual(est["X"][0], 0.25)
        self.assertAlmostEqual(est["Y"][0], 0.75)
        self.assertAlmostEqual(est["Z"][0], 0.0)
        self.assertEqual(cm.judge({"X": 0.25, "Y": 0.75}, est, 0.06, 0.9, 0.2), [])

    def test_judge_flags_each_fault(self):
        args = (0.06, 0.9, 0.2)
        ok = {"X": (0.5, 5), "Y": (0.5, 5), "Z": (0.0, 5)}
        self.assertEqual(cm.judge({"X": 0.5, "Y": 0.5}, ok, *args), [])
        # a clone published at 0.5 that the reads do not see
        self.assertTrue(cm.judge({"X": 0.5, "Y": 0.5}, dict(ok, Y=(0.01, 5)), *args))
        # a 0.1 minor clone below the noise floor is allowed: it cannot be told from noise
        self.assertEqual(cm.judge({"X": 0.9, "Y": 0.1}, dict(ok, X=(0.95, 5), Y=(0.04, 5)), *args), [])
        # a clone that is not in the sample
        self.assertTrue(any("not in the sample" in p for p in cm.judge({"X": 0.5, "Y": 0.5}, dict(ok, Z=(0.2, 5)), *args)))
        # a clonal run that does not read as its clone
        self.assertTrue(cm.judge({"X": 1.0}, {"X": (0.7, 5), "Y": (0.0, 5), "Z": (0.0, 5)}, *args))
        # too few private positions: not judged either way
        self.assertEqual(cm.judge({"X": 0.5, "Y": 0.5}, dict(ok, Z=(None, 1)), *args), [])

    def test_series_must_rise(self):
        self.assertEqual(cm.series_problems([(0.5, 0.2), (0.1, 0.05), (0.9, 0.7)]), [])
        self.assertEqual(len(cm.series_problems([(0.1, 0.05), (0.5, 0.04), (0.9, 0.7)])), 1)


if __name__ == "__main__":
    unittest.main()
