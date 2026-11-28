"""5.11.5, for the paper's second review: the arms a configuration written by an earlier release
does not name (lift-over tools on normalised input, the wide region re-mapping with gl1-seq's call
plan), the records rtg vcfeval cannot assess and the scores without them, the partner loci interval
by interval with their genes, and the audits bounded by class and by the sampling design. No
external program is needed."""
import gzip
import json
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
import report as RP  # noqa: E402
import report60 as R60  # noqa: E402

HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"


def vcf_gz(path, records):
    with gzip.open(path, "wt") as f:
        f.write(HEAD)
        for nm, pos, ref, alt, gt in records:
            f.write("%s\t%d\t.\t%s\t%s\t50\t.\t.\tGT\t%s\n" % (nm, pos, ref, alt, gt))
    return path


def vcfeval_dir(d, tpb=(), fn=(), tp=(), fp=()):
    os.makedirs(d, exist_ok=True)
    for name, recs in (("tp-baseline.vcf.gz", tpb), ("fn.vcf.gz", fn), ("tp.vcf.gz", tp), ("fp.vcf.gz", fp)):
        vcf_gz(os.path.join(d, name), recs)
    return d


class LaterArms(unittest.TestCase):
    def test_a_configuration_of_5_11_0_gets_the_new_arms_after_their_bases(self):
        C = {"competitor_arms": ["leviosam2", "crossmap_bam", "crossmap_vcf", "bcftools_liftover", "region_remap", "region_remap_wide"],
             "cohort_arms": {"HG002": ["full", "gl1seq", "leviosam2", "crossmap_vcf", "bcftools_liftover", "region_remap",
                                       "region_remap_wide"], "HG005": ["full", "gl1seq"]}}
        CA.add_later_arms(C)
        # (5.11.7 adds AirLift after LevioSAM2: tests/test_v5117.py)
        self.assertEqual(C["competitor_arms"], ["leviosam2", "airlift", "crossmap_bam", "crossmap_vcf", "crossmap_vcf_norm",
                                                "bcftools_liftover", "bcftools_liftover_norm", "region_remap", "region_remap_wide",
                                                "region_remap_wide_evidence"])
        self.assertIn("region_remap_wide_evidence", C["cohort_arms"]["HG002"])
        self.assertEqual(C["cohort_arms"]["HG005"], ["full", "gl1seq"])
        CA.add_later_arms(C)                                  # twice changes nothing
        self.assertEqual(C["competitor_arms"].count("crossmap_vcf_norm"), 1)

    def test_a_configuration_can_keep_its_arms(self):
        C = {"later_arms": False, "competitor_arms": ["crossmap_vcf"]}
        CA.add_later_arms(C)
        self.assertEqual(C["competitor_arms"], ["crossmap_vcf"])

    def test_the_new_arms_are_known_everywhere(self):
        for arm in ("crossmap_vcf_norm", "bcftools_liftover_norm", "region_remap_wide_evidence"):
            self.assertIn(arm, CA.ARMS)
            self.assertTrue(callable(getattr(A, "arm_" + arm)))
        self.assertIn("crossmap_vcf_norm", CA.VCF_ONLY)
        self.assertIn("bcftools_liftover_norm", CA.VCF_ONLY)
        self.assertNotIn("region_remap_wide_evidence", CA.VCF_ONLY)
        self.assertTrue(A.rejected_file("/w", "crossmap_vcf_norm").endswith("crossmap_vcf_norm.lifted.vcf.unmap"))
        self.assertTrue(A.rejected_file("/w", "bcftools_liftover_norm").endswith("bcftools_liftover_norm.rejected.vcf"))
        self.assertIsNone(A.rejected_file("/w", "region_remap"))

    def test_bcftools_norm_summary_line(self):
        t = "Lines   total/split/joined/realigned/removed/skipped:\t4979274/52318/0/389002/0/0\n"
        self.assertEqual(A._norm_lines(t), {"total": 4979274, "split": 52318, "joined": 0, "realigned": 389002, "removed": 0, "skipped": 0})
        self.assertIsNone(A._norm_lines("nothing here"))


class Unassessable(unittest.TestCase):
    def setUp(self):
        self.t = tempfile.mkdtemp()

    def test_counts_kinds_overlaps_and_intervals(self):
        calls = vcf_gz(os.path.join(self.t, "calls.vcf.gz"), [
            ("chr1", 100, "A", "G", "0/1"),
            ("chr1", 200, "CAAA", "C", "0/1"),         # a deletion over 200..203
            ("chr1", 202, "A", "T", "1/1"),             # an SNV inside it: they overlap
            ("chr1", 500, "G", "T,C", "1/2"),
            ("chr2", 50, "T", "TA", "0/1")])
        d = vcfeval_dir(os.path.join(self.t, "self"), fn=[("chr1", 200, "CAAA", "C", "0/1"), ("chr1", 500, "G", "T,C", "1/2")],
                        fp=[("chr1", 202, "A", "T", "1/1")])
        u = EV.unassessable(d, calls, pad=10)
        by = u.pop("_by")
        self.assertEqual(u["records"], 3)
        self.assertEqual((u["fn"], u["fp"]), (2, 1))
        self.assertEqual(u["by_kind"], {"snv": 1, "indel": 1, "multiallelic": 1, "other": 0})
        self.assertEqual(u["overlapping_another_record"], 2)
        # 199..203 and 201..202 widened by 10 merge; 499..500 widened stands apart
        self.assertEqual(by, {"chr1": [[189, 213], [489, 510]]})
        self.assertEqual(u["bases"], 24 + 21)

    def test_scores_without_the_unassessable_intervals(self):
        d = vcfeval_dir(os.path.join(self.t, "arm"), tpb=[("chr1", 100, "A", "G", "0/1"), ("chr1", 300, "C", "T", "0/1")],
                        fn=[("chr1", 205, "A", "T", "0/1"), ("chr1", 900, "G", "A", "0/1")],
                        tp=[("chr1", 100, "A", "G", "0/1"), ("chr1", 300, "C", "T", "0/1")],
                        fp=[("chr1", 202, "A", "C", "0/1")])
        whole = EV.vcfeval_counts(d)
        self.assertEqual((whole["tp_baseline"], whole["fn"], whole["fp"]), (2, 2, 1))
        part = EV.vcfeval_counts(d, {"chr1": [[189, 213]]})
        self.assertEqual((part["tp_baseline"], part["fn"], part["tp_call"], part["fp"]), (2, 1, 2, 0))
        self.assertAlmostEqual(part["precision"], 1.0)
        self.assertAlmostEqual(part["recall"], 2 / 3)
        self.assertIsNone(EV.vcfeval_counts(os.path.join(self.t, "absent")))

    def test_a_record_spanning_into_an_excluded_interval_is_left_out(self):
        self.assertTrue(EV._covers({"c": [[10, 20]]}, "c", 5, 11))
        self.assertFalse(EV._covers({"c": [[10, 20]]}, "c", 5, 10))
        self.assertTrue(EV._covers({"c": [[10, 20], [30, 40]]}, "c", 15, 35))
        self.assertFalse(EV._covers({"c": [[10, 20], [30, 40]]}, "c", 20, 30))
        self.assertFalse(EV._covers({}, "c", 0, 100))


class PartnerLoci(unittest.TestCase):
    def setUp(self):
        self.t = tempfile.mkdtemp()

    def test_counts_per_interval(self):
        d = vcfeval_dir(os.path.join(self.t, "pl"), tpb=[("chr21", 43050001, "A", "G", "0/1")],
                        fn=[("chr21", 43060001, "C", "T", "0/1"), ("chr21", 34400001, "G", "A", "1/1")],
                        tp=[("chr21", 43050001, "A", "G", "0/1")], fp=[("chr21", 34400101, "T", "C", "0/1")])
        ivs = [("chr21", 34382940, 34492415), ("chr21", 43043888, 43173753), ("chr1", 0, 10)]
        rows = EV.per_interval_counts(d, ivs)
        self.assertEqual([(r["tp_baseline"], r["fn"], r["fp"]) for r in rows], [(0, 1, 1), (1, 1, 0), (0, 0, 0)])
        self.assertAlmostEqual(rows[1]["recall"], 0.5)
        self.assertIsNone(rows[2]["recall"])

    def test_genes_of_each_interval(self):
        gtf = os.path.join(self.t, "a.gtf.gz")
        with gzip.open(gtf, "wt") as f:
            f.write("##description: test\n")
            f.write('chr21\tHAVANA\tgene\t43092956\t43107570\t.\t-\t.\tgene_id "G1"; gene_type "protein_coding"; gene_name "U2AF1";\n')
            f.write('chr21\tHAVANA\tgene\t43053191\t43076943\t.\t-\t.\tgene_id "G2"; gene_type "protein_coding"; gene_name "CBS";\n')
            f.write('chr21\tHAVANA\tgene\t43100000\t43101000\t.\t+\t.\tgene_id "G3"; gene_type "lncRNA"; gene_name "LNC1";\n')
            f.write('chr21\tHAVANA\texon\t43092956\t43093000\t.\t-\t.\tgene_id "G1"; gene_type "protein_coding"; gene_name "U2AF1";\n')
            f.write('chr5\tHAVANA\tgene\t1\t100\t.\t+\t.\tgene_id "G4"; gene_type "protein_coding"; gene_name "ELSE";\n')
        ivs = [("chr21", 43043888, 43173753), ("chr21", 1, 2)]
        self.assertEqual(EV.genes_in(gtf, ivs), [["U2AF1", "CBS"], []])
        self.assertEqual(sorted(EV.genes_in(gtf, ivs, kinds=())[0]), ["CBS", "LNC1", "U2AF1"])
        self.assertEqual(EV.genes_in(None, ivs), [[], []])


class AuditClasses(unittest.TestCase):
    def rec(self, sample="NA12878", update="grc-v2", label="", reused=373955400, local=72293000, foot=10273199,
            audited=112077, audited_vanish=82518, differing=0):
        return {"sample": sample, "update": update, "label": label, "arms": {"gl1seq": {
            "classify": {"pairs": 379067602, "reused": reused, "local_reused": local, "local_footprint_reused": foot,
                         "vanish_reused": {"footprint": 0, "isolated": 0}, "audited": audited, "audited_vanish": audited_vanish,
                         "audit_fraction": 0.0001, "audit_vanish_fraction": 0.001},
            "merge": {"audit": {"pairs": audited, "differing_pairs": differing}}}}}

    def test_each_class_and_the_design_bound(self):
        ac = R60.audit_classes([self.rec()], {"main_sample": "NA12878", "cohort": []})
        x = ac["rows"][0]
        self.assertEqual(x["pop2"], 72293000 + 10273199)
        self.assertEqual(x["pop1"], 373955400 - 82566199)
        self.assertEqual((x["aud1"], x["aud2"]), (112077 - 82518, 82518))
        self.assertAlmostEqual(x["upper1"], 1 - 0.05 ** (1 / 29559), places=12)
        self.assertAlmostEqual(x["upper2"], 1 - 0.05 ** (1 / 82518), places=12)
        v1, v2 = 1 - 0.025 ** (1 / 29559), 1 - 0.025 ** (1 / 82518)
        self.assertAlmostEqual(x["combined_upper"], (x["pop1"] * v1 + x["pop2"] * v2) / 373955400, places=12)
        # the design bound lies between the two class bounds at 97.5% and above the naive pooled one
        self.assertGreater(x["combined_upper"], 1 - 0.05 ** (1 / 112077))
        self.assertLess(x["combined_upper"], v1)

    def test_pooled_per_class_counts_each_trial_once(self):
        ups = [self.rec(), self.rec(label=".rep2"), self.rec(update="grc-v1", label=".e6"), self.rec(sample="HG002")]
        ac = R60.audit_classes(ups, {"main_sample": "NA12878", "cohort": ["HG002"]})
        self.assertEqual(ac["pooled"]["runs"], 3)
        self.assertEqual(ac["pooled"]["class2"]["audited"], 3 * 82518)
        lines = "\n".join(R60.audit_class_lines(ac))
        self.assertIn("Audits by class", lines)
        self.assertIn("A single pooled binomial over both classes would assume one failure rate", lines)

    def test_a_difference_that_cannot_be_split_gives_no_class_bound(self):
        ac = R60.audit_classes([self.rec(differing=2)], {"main_sample": "NA12878"})
        x = ac["rows"][0]
        self.assertIsNone(x["diff1"])
        self.assertIsNone(x["combined_upper"])

    def test_the_e8_section_draws_no_bound_over_both_classes(self):
        o = {"generated": "now", "config": {"work": "/w"}, "updates": [], "rows": [],
             "audits": {"runs": 9, "audited_pairs": 680449, "differing_pairs": 0, "upper95_rate": 4.4e-6, "repeated_runs_left_out": 21}}
        text = RP.markdown(o)
        self.assertIn("## E8: audits pooled", text)
        self.assertNotIn("4.4e-06", text)
        self.assertIn("no single bound", text)


class DetailLines(unittest.TestCase):
    def test_the_report_section(self):
        d = {"sample": "NA12878", "update": "grc-v2",
             "unassessable": {"records": 3, "fn": 2, "fp": 1, "by_kind": {"snv": 1, "indel": 2}, "overlapping_another_record": 2,
                              "intervals": 2, "bases": 45, "pad": 10, "bed": "/w/strata/unassessable.bed"},
             "evaluable": {"full": {"truth": {"all": {"tp_baseline": 10, "fn": 1, "tp_call": 10, "fp": 1, "precision": 10 / 11,
                                                      "recall": 10 / 11, "f1": 10 / 11}}},
                           "gl1seq": {"identical_to_full": True}},
             "partner_loci": {"annotation": "/d/gencode.v46.basic.annotation.gtf.gz",
                              "intervals": [{"sequence": "chr21", "start": 43043888, "end": 43173753, "genes": ["CBS", "U2AF1"]}],
                              "truths": {"truth": {"evaluated_bed": "/w/strata/t.partner_loci.bed", "evaluated_bases": 100,
                                                   "evaluated_intervals": [["chr21", 43043888, 43173753]],
                                                   "arms": {"original": {"rows": [{"tp_baseline": 2, "fn": 8, "fp": 0}]},
                                                            "full": {"rows": [{"tp_baseline": 10, "fn": 0, "fp": 1}]}}}}}}
        text = "\n".join(R60.accuracy_detail_lines([d]))
        self.assertIn("What the accuracy scores rest on", text)
        self.assertIn("2/8, 0", text)
        self.assertIn("CBS, U2AF1", text)
        self.assertIn("recall 100.0%", text)
        self.assertIn("Exact arms", text)
        self.assertIn("(2 in the baseline, 1 among the calls): 1 snv, 2 indel.", text)
        self.assertIn("protein-coding genes from GENCODE (gencode.v46.basic.annotation.gtf.gz)", text)

    def test_nothing_unassessable_and_no_annotation(self):
        d = {"sample": "SIM", "update": "grc-v2",
             "unassessable": {"records": 0, "fn": 0, "fp": 0, "by_kind": {"snv": 0, "indel": 0}, "intervals": 0, "bases": 0,
                              "pad": 10, "bed": "/w/strata/unassessable.bed"},
             "evaluable": {},
             "partner_loci": {"annotation": None,
                              "intervals": [{"sequence": "chr21", "start": 0, "end": 10, "genes": []}],
                              "truths": {"truth": {"evaluated_bed": "/w/t.bed", "evaluated_bases": 10,
                                                   "evaluated_intervals": [["chr21", 0, 10]],
                                                   "arms": {"full": {"rows": [{"tp_baseline": 1, "fn": 0, "fp": 0}]}}}}}}
        text = "\n".join(R60.accuracy_detail_lines([d]))
        self.assertIn("matched every record", text)
        self.assertNotIn("): .", text)
        self.assertIn("no gene annotation was fetched", text)


if __name__ == "__main__":
    unittest.main()
