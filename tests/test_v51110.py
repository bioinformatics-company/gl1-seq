"""5.11.10, for the paper's fifth review. (1) The alphabet rule checks literal sequence only: REF and
the ALT alleles that are sequence; '.', '*', symbolic alleles, breakends and single breakends are
valid VCF and pass. (2) The intervals left out of every method's evaluable subset come from the
evaluation's own inputs, the original analysis' calls and full recomputation's; a method's own
records outside the alphabet are set aside from its call set and listed against it, and do not
enlarge the shared exclusion. No external program is needed."""
import os
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "bench", "home"))
sys.path.insert(0, os.path.join(ROOT, "bench", "v4"))

import campaign as CA  # noqa: E402
import evaluate as EV  # noqa: E402
import report60 as R60  # noqa: E402


class LiteralAlleles(unittest.TestCase):
    def test_valid_alt_syntax_is_not_taken_for_letters(self):
        # VCF 4.3, section 1.6.1: '*', '.', symbolic alleles, breakends and single breakends
        for alt in ("*", ".", "<DEL>", "<*>", "<NON_REF>", "C<ctg1>", "G]17:198982]", "]13:123456]T", "C[2:321682[",
                    "[17:198983[A", "C.", ".C", "A,<*>", "T,*"):
            self.assertFalse(EV.outside_alphabet("C", alt), alt)

    def test_ambiguity_codes_in_sequence_are_outside(self):
        self.assertTrue(EV.outside_alphabet("TGTGBG", "TG"))        # HG002's record: B, one of GRCh38's codes
        self.assertTrue(EV.outside_alphabet("A", "R"))
        self.assertTrue(EV.outside_alphabet("A", "AY,<*>"))          # a literal allele beside a symbolic one
        self.assertFalse(EV.outside_alphabet("acgtn", "ACGTN,a"))    # case does not matter; N is allowed
        self.assertTrue(EV.literal_allele("ACGT"))
        self.assertFalse(EV.literal_allele("."))

    def test_the_rule_names_what_it_does_not_check(self):
        for word in ("literal ALT", "symbolic", "single breakend", "'*'"):
            self.assertIn(word, EV.ALPHABET_RULE)


class SharedExclusion(unittest.TestCase):
    def evals(self):
        span = lambda p: {"records": 1, "examples": ["chr3:%d" % p], "spans": [["chr3", p - 1, p + 5]]}  # noqa: E731
        full = {"rtg_input": {"outside_alphabet": span(16902879)}}
        return {"full": full,
                "gl1seq": dict(full, identical_to_full=True),
                "original": {"rtg_input": {"outside_alphabet": span(16902879)}},
                "crossmap_vcf": {"rtg_input": {"outside_alphabet": span(50000000)}},   # a method's own record
                "leviosam2": {"rtg_input": {"outside_alphabet": {"records": 0, "examples": [], "spans": []}}},
                "airlift": {"error": "not run"}}

    def test_only_the_source_and_the_baseline_feed_it(self):
        extra, by_set = CA.common_exclusion(self.evals())
        self.assertEqual(sorted(set(extra)), [("chr3", 16902878, 16902884)])
        self.assertNotIn(("chr3", 49999999, 50000005), extra)
        self.assertTrue(by_set["full"]["in_shared_exclusion"])
        self.assertTrue(by_set["original"]["in_shared_exclusion"])
        self.assertFalse(by_set["crossmap_vcf"]["in_shared_exclusion"])     # listed, against the method
        self.assertEqual(by_set["crossmap_vcf"]["records"], 1)
        self.assertNotIn("airlift", by_set)
        self.assertEqual(CA.COMMON_EXCLUSION_SETS, ("full", "original"))

    def test_the_unassessable_set_takes_only_those_spans(self):
        import tempfile
        extra, _ = CA.common_exclusion(self.evals())
        with tempfile.TemporaryDirectory() as d:
            un = EV.unassessable(os.path.join(d, "none"), "", pad=10, extra_spans=extra)
        self.assertEqual(un["outside_alphabet"], 1)
        self.assertEqual(un["_by"], {"chr3": [[16902868, 16902894]]})

    def test_the_report_says_which_call_sets_feed_it(self):
        ups = [{"sample": "HG002", "update": "grc-v2", "label": "",
                "calls_accuracy": {"full": {"rtg_input": {"outside_alphabet": {"records": 1, "examples": ["chr3:16902879 TGTGBG>TG"]}}},
                                   "crossmap_vcf": {"rtg_input": {"outside_alphabet": {"records": 2, "examples": ["chr1:5 R>A"]}}}}}]
        rows = R60.alphabet_rows(ups)
        text = "\n".join(R60.alphabet_lines(rows))
        self.assertIn("in the shared exclusion", text)
        self.assertIn("| full, scored | 1 | yes |", text)
        self.assertIn("no, against the method", text)
        self.assertIn("original analysis' calls and in full recomputation's", text)


if __name__ == "__main__":
    unittest.main()
