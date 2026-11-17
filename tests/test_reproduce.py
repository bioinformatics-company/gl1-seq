"""bench/reproduce.py's comparator must fail unless every recorded exact field is reproduced."""
import importlib.util
import os
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("reproduce", os.path.join(HERE, "..", "bench", "reproduce.py"))
R = importlib.util.module_from_spec(spec)
spec.loader.exec_module(R)

RECORDED = {"updates": {"U": {"NA12878": {"pairs": 10, "pairs_reused": 7, "alignments": {
    "reused_pairs_differing_from_full_remap": 0}, "calls": {"merged_equals_full_every_field": True}, "remap_s": 1.5}},
    "V": {"simulated": {"pairs": 99}}}}


class TestCompare(unittest.TestCase):
    def test_identical(self):
        r = R.compare(RECORDED, RECORDED)
        self.assertTrue(r["reproduced"])
        self.assertEqual((r["fields_expected"], r["fields_equal"]), (5, 5))

    def test_empty_or_missing_fails(self):
        self.assertFalse(R.compare({}, RECORDED)["reproduced"])
        self.assertFalse(R.compare({}, {})["reproduced"])                  # nothing compared
        partial = {"updates": {"U": {"NA12878": {"pairs": 10}}}}
        r = R.compare(partial, RECORDED, only=("NA12878",))
        self.assertFalse(r["reproduced"])
        self.assertEqual(r["fields_missing"], 3)

    def test_difference_fails_and_times_are_not_compared(self):
        changed = {"updates": {"U": {"NA12878": dict(RECORDED["updates"]["U"]["NA12878"], remap_s=9.9)}}}
        self.assertTrue(R.compare(changed, RECORDED, only=("NA12878",))["reproduced"])
        changed["updates"]["U"]["NA12878"]["pairs_reused"] = 8
        r = R.compare(changed, RECORDED, only=("NA12878",))
        self.assertFalse(r["reproduced"])
        self.assertEqual(r["fields_differing"], [("/updates/U/NA12878/pairs_reused", 8, 7)])


if __name__ == "__main__":
    unittest.main()
