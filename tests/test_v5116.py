"""5.11.6, for the paper's third review: one policy for call records outside the VCF alphabet (REF or
ALT with a character other than A, C, G, T or N, as when bcftools call copies one of GRCh38's IUPAC
codes into REF). They are set aside before any lift-over tool reads the calls and before scoring,
counted and listed, and left out of every method's evaluable subset; the exclusion is reported per
stratum and per partner interval. No external program is needed."""
import gzip
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "bench", "home"))
sys.path.insert(0, os.path.join(ROOT, "bench", "v4"))

import arms as A  # noqa: E402
import campaign as CA  # noqa: E402
import evaluate as EV  # noqa: E402
import report as RP  # noqa: E402,F401
import report60 as R60  # noqa: E402

HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"


def vcf(path, records, gz=False):
    op = gzip.open if gz else open
    with op(path, "wt") as f:
        f.write(HEAD)
        for nm, pos, ref, alt, gt in records:
            f.write("%s\t%d\t.\t%s\t%s\t50\t.\t.\tGT\t%s\n" % (nm, pos, ref, alt, gt))
    return path


def vcfeval_dir(d, tpb=(), fn=(), tp=(), fp=()):
    os.makedirs(d, exist_ok=True)
    for name, recs in (("tp-baseline.vcf.gz", tpb), ("fn.vcf.gz", fn), ("tp.vcf.gz", tp), ("fp.vcf.gz", fp)):
        vcf(os.path.join(d, name), recs, gz=True)
    return d


class Alphabet(unittest.TestCase):
    def test_which_records_are_outside(self):
        self.assertTrue(EV.outside_alphabet("TGTGBG", "TG"))        # HG002's record: B, one of GRCh38's codes
        self.assertTrue(EV.outside_alphabet("A", "C,M"))
        self.assertTrue(EV.outside_alphabet("", "A"))
        self.assertFalse(EV.outside_alphabet("ACGTN", "A"))
        self.assertFalse(EV.outside_alphabet("acgt", "a"))           # case does not matter
        for alt in ("<DEL>", "*", ".", "G]17:198982]", "A,<NON_REF>"):
            self.assertFalse(EV.outside_alphabet("G", alt), alt)

    def test_the_filter_copies_the_rest_and_lists_what_it_set_aside(self):
        with tempfile.TemporaryDirectory() as d:
            src = vcf(os.path.join(d, "a.vcf"), [("chr3", 16902879, "TGTGBG", "TG", "0/1"),
                                                 ("chr3", 16903000, "A", "G", "1/1"),
                                                 ("chr4", 10, "C", "R", "0/1")])
            dst = os.path.join(d, "b.vcf")
            r = EV.alphabet_filter(src, dst)
            self.assertEqual((r["records_in"], r["records"], r["records_out"]), (3, 2, 1))
            self.assertEqual(r["examples"][0], "chr3:16902879 TGTGBG>TG")
            self.assertEqual(r["spans"][0], ["chr3", 16902878, 16902884])
            self.assertTrue(r["spans_complete"])
            with open(dst) as f:
                body = [x for x in f if not x.startswith("#")]
            self.assertEqual(len(body), 1)
            self.assertIn("16903000", body[0])
            only = EV.alphabet_filter(src, None)                     # counted only
            self.assertEqual(only["records"], 2)

    def test_the_check_before_rtg_sets_them_aside_apart_from_the_genotype_rule(self):
        with tempfile.TemporaryDirectory() as d:
            src = vcf(os.path.join(d, "a.vcf"), [("chr3", 5, "TGTGBG", "TG", "0/1"),
                                                 ("chr3", 50, "A", "G", "1/2"),       # names an ALT it lacks
                                                 ("chr3", 90, "A", "G", "0/1")])
            r = EV._valid_for_rtg(src, os.path.join(d, "b.vcf"))
            self.assertEqual((r["records_kept"], r["records_left_out"]), (1, 1))
            self.assertEqual(r["outside_alphabet"]["records"], 1)
            self.assertEqual(r["outside_alphabet"]["spans"], [["chr3", 4, 10]])
            self.assertIn("set aside", r["outside_alphabet"]["rule"])

    def test_a_copy_for_rtg_made_under_another_policy_is_made_again(self):
        self.assertEqual(EV.RTG_POLICY, "5.11.6")
        self.assertIn("outside_alphabet", CA.RTG_INPUT_KEYS)
        self.assertIn("policy", CA.RTG_INPUT_KEYS)


class Exclusion(unittest.TestCase):
    def test_the_records_outside_the_alphabet_join_the_exclusion(self):
        with tempfile.TemporaryDirectory() as d:
            selfd = vcfeval_dir(os.path.join(d, "self"), fn=[("chr1", 100, "A", "G", "0/1")])
            u = EV.unassessable(selfd, None, pad=10, extra_spans=[["chr3", 16902878, 16902884], ["chr3", 16902878, 16902884]])
            self.assertEqual((u["records"], u["outside_alphabet"]), (1, 1))
            self.assertTrue(EV._covers(u["_by"], "chr3", 16902870, 16902871))       # within the pad
            self.assertFalse(EV._covers(u["_by"], "chr3", 16902860, 16902861))

    def test_counts_per_interval_say_what_the_exclusion_takes_out(self):
        with tempfile.TemporaryDirectory() as d:
            dd = vcfeval_dir(os.path.join(d, "e"), tpb=[("chr21", 105, "A", "G", "0/1"), ("chr21", 205, "A", "G", "0/1")],
                             fn=[("chr21", 210, "C", "T", "0/1")], tp=[("chr21", 105, "A", "G", "0/1")], fp=[])
            excl = {"chr21": [[200, 220]]}
            rows = EV.per_interval_counts(dd, [("chr21", 100, 150), ("chr21", 190, 300)], excl)
            self.assertEqual(rows[0]["excluded"], {"tp_baseline": 0, "fn": 0, "tp_call": 0, "fp": 0})
            self.assertEqual(rows[1]["tp_baseline"], 1)
            self.assertEqual(rows[1]["excluded"]["tp_baseline"], 1)
            self.assertEqual(rows[1]["excluded"]["fn"], 1)
            self.assertNotIn("excluded", EV.per_interval_counts(dd, [("chr21", 100, 150)])[0])


class LiftInput(unittest.TestCase):
    def test_a_finished_arm_whose_input_held_none_stands(self):
        kept, why = CA.lift_input_decision({"wall_s": 30.0}, {"records": 0, "records_in": 4955575})
        self.assertIsNone(why)
        self.assertEqual(kept["input_policy"]["set_aside"], 0)
        self.assertTrue(kept["input_policy"]["checked_after_the_run"])
        self.assertEqual(kept["wall_s"], 30.0)

    def test_a_finished_arm_whose_input_held_some_runs_again(self):
        kept, why = CA.lift_input_decision({"wall_s": 30.0}, {"records": 1, "records_in": 4955575})
        self.assertIsNone(kept)
        self.assertIn("1 records outside the VCF alphabet", why)

    def test_the_arm_record_of_what_was_set_aside(self):
        ip = A.input_policy({"result": {"rule": EV.ALPHABET_RULE, "records_in": 9, "records": 1, "examples": ["chr3:5 TGTGBG>TG"]}})
        self.assertEqual((ip["records_in"], ip["set_aside"], ip["policy"]), (9, 1, "5.11.6"))


class Report(unittest.TestCase):
    def test_the_alphabet_section(self):
        ups = [{"sample": "HG002", "update": "grc-v2", "label": "",
                "calls_accuracy": {"full": {"rtg_input": {"outside_alphabet": {"records": 1, "examples": ["chr3:16902879 TGTGBG>TG"]}}},
                                   "original": {"rtg_input": {"outside_alphabet": {"records": 1, "examples": ["chr3:16902879 TGTGBG>TG"]}}}},
                "arms": {"bcftools_liftover": {"input_policy": {"set_aside": 1, "examples": ["chr3:16902879 TGTGBG>TG"]}},
                         "crossmap_vcf": {"input_policy": {"set_aside": 0, "examples": []}}}}]
        rows = R60.alphabet_rows(ups)
        self.assertEqual(rows[0]["checked"], 4)
        self.assertEqual(len(rows), 4)
        text = "\n".join(R60.alphabet_lines(rows))
        self.assertIn("Records outside the VCF alphabet", text)
        self.assertIn("bcftools_liftover, input to the tool", text)
        self.assertIn("chr3:16902879 TGTGBG>TG", text)
        none = "\n".join(R60.alphabet_lines(R60.alphabet_rows([{"sample": "NA12878", "update": "grc-v2", "calls_accuracy": {
            "full": {"rtg_input": {"outside_alphabet": {"records": 0}}}}}])))
        self.assertIn("None of them held such a record", none)

    def test_the_exclusion_by_stratum_and_by_interval(self):
        d = {"sample": "HG002", "update": "grc-v2",
             "unassessable": {"records": 0, "outside_alphabet": 1, "fn": 0, "fp": 0, "by_kind": {}, "intervals": 1, "bases": 26,
                              "pad": 10, "bed": "/w/strata/unassessable.bed"},
             "evaluable": {},
             "exclusion": {"truth": {"partner_loci": {"bases": 600465, "bases_excluded": 26, "benchmark_variants": 372,
                                                      "benchmark_excluded": 1, "calls_excluded": 1}}},
             "partner_loci": {"annotation": None,
                              "intervals": [{"sequence": "chr21", "start": 0, "end": 10, "genes": []}],
                              "truths": {"truth": {"evaluated_bed": "/w/t.bed", "evaluated_bases": 10,
                                                   "evaluated_intervals": [["chr21", 0, 10]], "bases_excluded": [4],
                                                   "arms": {"full": {"rows": [{"tp_baseline": 2, "fn": 1, "fp": 0,
                                                                               "excluded": {"tp_baseline": 1, "fn": 0, "tp_call": 1, "fp": 0}}]}}}}}}
        text = "\n".join(R60.accuracy_detail_lines([d]))
        self.assertIn("1 records outside the VCF alphabet", text)
        self.assertIn("What the exclusion takes out of each stratum", text)
        self.assertIn("1 (0.27%)", text)
        self.assertIn("| 1, 4 |", text)


if __name__ == "__main__":
    unittest.main()
