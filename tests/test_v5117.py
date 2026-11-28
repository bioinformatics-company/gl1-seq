"""5.11.7, for the paper's third review: AirLift as an arm of the campaign (bench/v4/airlift.py, its
region steps written again from its scripts at commit 038a558, and arms.arm_airlift), full
recomputation's BAM made again for an arm added after it was removed, and the final pass (go.sh
--final: run.sh --final, final_report.py). No external program is needed."""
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

import airlift as AL  # noqa: E402
import arms as A  # noqa: E402
import campaign as CA  # noqa: E402
import final_report as FR  # noqa: E402
import report60 as R60  # noqa: E402

MASK_PLAN = {"sequences": [
    {"name": "c", "old_len": 10000, "new_len": 10000, "changed": True, "pieces": [[0, 4000, 0], [5000, 10000, 5000]]},
    {"name": "d", "old_len": 500, "new_len": 500, "changed": False}]}


def chain_of(plan, d):
    p = os.path.join(d, "exact.chain")
    AL.exact_chain(plan, p)
    return p


class ExactChain(unittest.TestCase):
    def test_a_masked_interval_is_a_gap_on_both_sides(self):
        with tempfile.TemporaryDirectory() as d:
            p = chain_of(MASK_PLAN, d)
            with open(p) as f:
                text = f.read()
            self.assertIn("chain 9000 c 10000 + 0 10000 c 10000 + 0 10000 1\n4000\t1000\t1000\n5000\n", text)
            self.assertIn("chain 500 d 500 + 0 500 d 500 + 0 500 2\n500\n", text)

    def test_touching_pieces_are_one_block_and_a_moved_piece_its_own_chain(self):
        plan = {"sequences": [{"name": "c", "old_len": 300, "new_len": 300, "changed": True,
                               "pieces": [[0, 50, 0], [50, 100, 50], [100, 200, 200], [200, 300, 100]]}]}
        with tempfile.TemporaryDirectory() as d:
            r = AL.exact_chain(plan, os.path.join(d, "x.chain"))
            with open(os.path.join(d, "x.chain")) as f:
                text = f.read()
            self.assertEqual(r["chains"], 2)
            self.assertIn("chain 200 c 300 + 0 300 c 300 + 0 200 1\n100\t100\t0\n100\n", text)   # 0-100 then 200-300 -> 100-200
            self.assertIn("chain 100 c 300 + 100 200 c 300 + 200 300 2\n100\n", text)


class Chaining(unittest.TestCase):
    """5.11.8: the chains a chaining tool would make. v60's rearrangement moves 200 kb of chr1 (old
    50.0-50.2 Mb to new 79.8-80.0 Mb), deletes 20 kb and inserts 5 kb. Taken in output order, the
    rest of chr1 hung on the moved piece's chain, and 29.8 Mb of unchanged old bases became one gap
    of it, which AirLift's script reads as changed."""
    PIECES = [[0, 50000000, 0], [50000000, 79800000, 50200000], [79800000, 80000000, 50000000],
              [80000000, 80100000, 80000000], [80100000, 80380000, 80120000], [80385000, 248941422, 80400000]]

    def test_the_main_chain_first_and_the_moved_piece_alone(self):
        groups = AL.colinear_groups([tuple(p) for p in self.PIECES])
        self.assertEqual([len(g) for g in groups], [5, 1])
        self.assertEqual(groups[1], [(79800000, 80000000, 50000000)])

    def test_the_rearrangement_changes_221_kb_for_airlift_not_30_mb(self):
        plan = {"sequences": [{"name": "chr1", "old_len": 248956422, "new_len": 248941422, "changed": True, "pieces": self.PIECES}]}
        with tempfile.TemporaryDirectory() as d:
            regions, _ = AL.updated_regions(chain_of(plan, d), 150, 6)
        self.assertEqual(regions["chr1"], [[49999844, 50200155], [79999844, 80000155], [80099844, 80120155], [80399844, 80400155]])
        self.assertEqual(AL.bases(regions, True), 221248)

    def test_pieces_in_order_are_one_chain_whatever_their_number(self):
        many = [(i * 10, i * 10 + 9, i * 10 + 1) for i in range(20000)]
        self.assertEqual(len(AL.colinear_groups(many)), 1)
        self.assertEqual(AL.colinear_groups([]), [])


class Regions(unittest.TestCase):
    def test_updated_regions_follow_2_get_updated_regions_bed(self):
        with tempfile.TemporaryDirectory() as d:
            regions, sizes = AL.updated_regions(chain_of(MASK_PLAN, d), 150, 6)
            self.assertEqual(regions, {"c": [[3844, 5155]], "d": []})
            self.assertEqual(AL.faidx_regions(regions), ["c:3844-5155"])
            self.assertEqual(sizes["c"], 10000)

    def test_a_gap_with_no_old_bases_and_the_edges(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "x.chain")
            with open(p, "w") as f:
                f.write("chain 1 c 1000 + 0 1000 c 1010 + 0 1010 1\n100\t0\t10\n890\t5\t5\n5\n\n")
            regions, _ = AL.updated_regions(p, 150, 6)
            # [100, 99] and [990, 994], widened by 156 within the sequence (0 and 999), kept apart
            self.assertEqual(regions["c"], [[0, 255], [834, 999]])

    def test_merging_keeps_regions_that_share_one_base_apart_as_the_script_does(self):
        self.assertEqual(AL._merge_strict([[0, 10], [10, 20]]), [[0, 10], [10, 20]])
        self.assertEqual(AL._merge_strict([[0, 10], [9, 20]]), [[0, 20]])
        self.assertEqual(AL._merge_touching([[0, 10], [10, 20]]), [[0, 20]])

    def test_similar_regions_group_by_name_and_merge_like_mergebed(self):
        sam = ["@SQ\tSN:c\tLN:10000\n",
               "c:3844-5155\t0\tc\t3844\t37\t1312M\t*\t0\t0\tA\t*\n",
               "c:100-200\t0\tc\t8001\t37\t50M2D49M\t*\t0\t0\tA\t*\n",
               "c:100-200\t0\tc\t8102\t37\t100M\t*\t0\t0\tA\t*\n",         # touches the one before: merged
               "x_y_z_w_v\t16\tc\t20\t0\t10M\t*\t0\t0\tA\t*\n",
               "lost\t4\t*\t0\t0\t*\t*\t0\t0\tA\t*\n"]
        groups, merged, cnt = AL.similar_regions(sam)
        self.assertEqual(groups["c:3844-5155___"], {"c": [[3843, 5155]]})
        self.assertEqual(groups["c:100-200___"], {"c": [[8000, 8201]]})
        self.assertEqual(AL.group_of("x_y_z_w_v"), "x_y_z_w")
        self.assertEqual(merged["c"], [[19, 29], [3843, 5155], [8000, 8201]])
        self.assertEqual(cnt["placements"], 4)

    def test_retired_regions_follow_get_retired_regions(self):
        with tempfile.TemporaryDirectory() as d:
            p = chain_of(MASK_PLAN, d)
            # the masked region's sequence placed on itself: nothing is retired
            self.assertEqual(AL.retired_regions({"c": [[3843, 5155]]}, p, 150)["c"], [])
            # placed elsewhere: the middle of the gap is retired (inclusive bounds)
            self.assertEqual(AL.retired_regions({"c": [[8000, 9312]]}, p, 150)["c"], [[4150, 4849]])
            self.assertEqual(AL.retired_regions({}, p, 150)["d"], [])

    def test_the_hole_after_the_last_block_counts_only_after_another_hole(self):
        with tempfile.TemporaryDirectory() as d:
            p1, p2 = os.path.join(d, "a.chain"), os.path.join(d, "b.chain")
            with open(p1, "w") as f:
                f.write("chain 1 c 10000 + 0 4000 c 4000 + 0 4000 1\n4000\n\n")
            with open(p2, "w") as f:
                f.write("chain 1 c 10000 + 0 4000 c 3000 + 0 3000 1\n1000\t2000\t1000\n1000\n\n")
            self.assertEqual(AL.retired_regions({}, p1, 150)["c"], [])                  # [4150, 9999] is left out, as there
            self.assertEqual(AL.retired_regions({}, p2, 150)["c"], [[1150, 2849], [4150, 9999]])


class Selection(unittest.TestCase):
    def test_inside_is_extract_reads_test(self):
        ins = AL.Inside({"c": [[100, 300]]})
        self.assertIn(("c", 99, 299), ins)
        self.assertNotIn(("c", 98, 200), ins)
        self.assertNotIn(("c", 150, 300), ins)
        self.assertNotIn(("d", 150, 200), ins)
        two = AL.Inside({"c": [[100, 200], [150, 400]]})
        self.assertIn(("c", 160, 390), two)
        self.assertNotIn(("c", 120, 390), two)

    def test_similar_regions_choose_by_mapq_or_cigar_and_retired_regions_choose_all(self):
        S = AL.Selector({"g": {"c": [[100, 1000]]}}, {"c": [[2000, 3000]]}, 150)
        for line in ("r1\t99\tc\t201\t60\t150M\t=\t400\t300\tA\tI\n",
                     "r2\t99\tc\t301\t5\t150M\t=\t400\t300\tA\tI\n",
                     "r3\t163\tc\t401\t60\t100M50S\t=\t400\t300\tA\tI\n",
                     "r4\t83\tc\t2101\t60\t150M\t=\t400\t300\tA\tI\n",
                     "r5\t69\tc\t301\t0\t*\t=\t301\t0\tA\tI\n",
                     "r6\t99\tc\t951\t0\t150M\t=\t400\t300\tA\tI\n"):
            S.add(line)
        self.assertEqual(sorted(S.names), ["r2", "r3", "r4"])
        res = S.result()
        self.assertEqual(res["pairs_by_first_reason"], {"similar": 2, "retired": 1})
        self.assertEqual(res["records"]["read"], 5)

    def test_region_bed_widens_by_a_base_and_keeps_the_reference_order(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "r.bed")
            n = AL.region_bed(p, [{"c": [[100, 200]], "b": [[5, 10]]}, {"c": [[199, 300]]}], ["b", "c"])
            with open(p) as f:
                self.assertEqual(f.read(), "b\t4\t11\nc\t99\t301\n")
            self.assertEqual(n, 2)

    def test_fastremap_unlifted_names_lose_the_mate_suffix(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "u")
            with open(p, "w") as f:
                f.write("chr\t0\t0\tq1.1\nc\t5\t155\tq1.2\nc\t9\t20\tsingle\n")
            self.assertEqual(list(AL.unlifted_names([p])), ["q1", "q1", "single"])

    def test_ref_span(self):
        self.assertEqual(AL.ref_span("10S50M2D3I20M5H"), 72)
        self.assertEqual(AL.ref_span("*"), 0)


class Emit(unittest.TestCase):
    def test_the_arms_header_comes_first_then_the_lifted_records_as_text(self):
        import subprocess
        with tempfile.TemporaryDirectory() as d:
            hdr = os.path.join(d, "h.sam")
            with open(hdr, "w") as f:
                f.write("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr2\tLN:9\n@SQ\tSN:chr1\tLN:9\n")
            fake = [sys.executable, "-c", "import sys; assert sys.argv[1:] == ['view', sys.argv[2]]; "
                                          "print('r1\\t0\\tchr1\\t1\\t60\\t4M\\t*\\t0\\t0\\tACGT\\tIIII')"]
            job = os.path.join(d, "c0000.json")
            with open(job, "w") as f:
                json.dump({"samtools": fake, "prefix": os.path.join(d, "c0000"), "header": hdr}, f)
            out = subprocess.run([sys.executable, "-I", os.path.join(ROOT, "bench", "v4", "airlift_chunk.py"), "emit", job],
                                 capture_output=True, text=True)
            self.assertEqual(out.returncode, 0, out.stderr)
            self.assertEqual(out.stdout.splitlines(), ["@HD\tVN:1.6\tSO:unsorted", "@SQ\tSN:chr2\tLN:9", "@SQ\tSN:chr1\tLN:9",
                                                      "r1\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII"])


class Campaign(unittest.TestCase):
    def test_a_configuration_of_an_earlier_release_gets_airlift_after_leviosam2(self):
        C = {"home": "/h", "competitor_arms": ["leviosam2", "crossmap_bam", "crossmap_vcf"],
             "cohort_arms": {"HG002": ["full", "gl1seq", "leviosam2", "crossmap_vcf"]}, "competitors": {"rtg": "/r"}}
        CA.add_later_arms(C)
        self.assertEqual(C["competitor_arms"][:3], ["leviosam2", "airlift", "crossmap_bam"])
        self.assertEqual(C["cohort_arms"]["HG002"][2:4], ["leviosam2", "airlift"])
        self.assertEqual(C["airlift_updates"], ["grc-v2", "rearrange"])
        self.assertEqual(C["competitors"]["fastremap"], "/h/v4airlift/bin/FastRemap")
        self.assertTrue(C["restore_full_bam"])
        self.assertIn("airlift", CA.ARMS)

    def test_airlift_programs_given_as_argument_lists_count_as_installed(self):
        X = type("X", (), {})()
        X.C = {"competitors": {"fastremap": [sys.executable, "x.py"], "bwa": [sys.executable], "seqtk": "/nonexistent/seqtk"}}
        self.assertEqual(A.airlift_missing(X), "seqtk not installed")
        X.C["competitors"]["seqtk"] = sys.executable
        self.assertIsNone(A.airlift_missing(X))
        self.assertEqual(A.tool_cmd(["a", 1]), ["a", "1"])


class Report(unittest.TestCase):
    UP = {"sample": "NA12878", "update": "grc-v2", "label": "",
          "arms": {"full": {"wall_s": 7200.0},
                   "airlift": {"wall_s": 3600.0, "pairs": {"fraction_differing": 0.01, "fraction_placement_or_mapping": 0.002},
                               "exactness": {"exact": False},
                               "airlift": {"read_length": {"read_length": 150}, "max_errors": 6,
                                           "preparation": {"wall_s": 120.0, "bwa_index_s": 3000.0,
                                                           "steps": {"updated": {"result": {"regions": 12, "bases": 1241509}},
                                                                     "regions": {"result": {"bases": 1240000, "retired_regions": 3,
                                                                                            "retired_bases": 4000}}}},
                                           "pairs": {"pairs": 2500000, "chosen_by_region": 90000, "unlifted_only": 2400000}}}},
          "calls_accuracy": {"airlift": {"vs_full": {"f1": 0.991}, "vs_truth": {"f1": 0.97}}},
          "full_restored": {"bam": "/w/full_restored/full.bam", "step": "x", "wall_s": 5000.0, "bam_equal_to_first_run": True,
                            "digests": {"bam": {}}}}

    def test_the_airlift_section(self):
        out = {"updates": [self.UP]}
        rows = R60.airlift_rows([self.UP])
        self.assertEqual(rows[0]["read_length"], 150)
        text = "\n".join(R60.airlift_lines(rows, [{"run": "NA12878 rearrange", "wall_s": 5000.0, "bam_equal_to_first_run": True}]))
        self.assertIn("## AirLift (5.11.7)", text)
        self.assertIn("150, 6", text)
        self.assertIn("12 (1,241,509)", text)
        self.assertIn("90,000, 2,400,000, 2,500,000", text)
        self.assertIn("+ bwa index, made once: 50.0 min", text)
        self.assertIn("| NA12878 rearrange | 83.3 min | yes |", text)
        self.assertEqual(R60.airlift_lines([], []), [])
        self.assertTrue(out)

    def test_the_final_report_names_what_the_paper_cannot_cite(self):
        with tempfile.TemporaryDirectory() as d:
            res = os.path.join(d, "results")
            os.makedirs(res)
            up = dict(self.UP, arms=dict(self.UP["arms"], leviosam2={"error": "Traceback\nStepError: lift failed"},
                                         crossmap_bam={"skipped": "crossmap is not installed"}))
            with open(os.path.join(res, "update_NA12878_grc-v2.json"), "w") as f:
                json.dump(up, f)
            with open(os.path.join(res, "v4_campaign.json"), "w") as f:
                json.dump({"rows": [{"sample": "NA12878", "update": "grc-v2", "label": "", "arm": "full", "wall_s": 7200.0},
                                    {"sample": "NA12878", "update": "grc-v2", "label": "", "arm": "airlift", "wall_s": 3600.0,
                                     "speedup": 2.0, "alignments_identical": False, "calls_equal": False, "f1_vs_full": 0.991}],
                           "airlift": R60.airlift_rows([up]), "alphabet": [{"checked": 4}]}, f)
            text = FR.build({"work": d, "campaign": "v60", "main_sample": "NA12878", "headline_update": "grc-v2"})
            self.assertIn("1 update runs; 2 arms finished, 1 failed, 1 left out.", text)
            self.assertIn("| NA12878 grc-v2 | leviosam2 | StepError: lift failed |", text)
            self.assertIn("| crossmap_bam | crossmap is not installed | 1 |", text)
            self.assertIn("| airlift | 60.0 min | 2.00 | NO |", text)
            self.assertIn("none in any call set or lift-over input", text)
            self.assertIn("NA12878 grc-v2 leviosam2: failed (StepError: lift failed)", text)
            self.assertIn("E3 cohort: no result file", text)


class Scripts(unittest.TestCase):
    def test_go_sh_has_the_final_pass_and_run_sh_keeps_downloads(self):
        with open(os.path.join(ROOT, "bench", "v4", "go.sh")) as f:
            go = f.read()
        with open(os.path.join(ROOT, "bench", "v4", "run.sh")) as f:
            run = f.read()
        self.assertIn('--final) STAGES="--final"; export GSQ_PREFETCH=no ;;', go)
        self.assertIn("The campaign is still running: start the final pass when it has ended", go)
        self.assertIn("pilot e1 e12 e3", run)
        self.assertIn("final_report.py", run)
        self.assertIn("${GSQ_DOWNLOADS:-$HOME/Downloads}", run)
        with open(os.path.join(ROOT, "bench", "v4", "setup.sh")) as f:
            self.assertIn('"bwa=0.7.18" "fastremap-bio=1.0.0" "seqtk=1.4"', f.read())


if __name__ == "__main__":
    unittest.main()
