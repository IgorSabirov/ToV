import json
from pathlib import Path
import sys
import unittest

ROOT=Path(__file__).resolve().parents[1]
EXP=ROOT/"experiments"/"EXP-mfpt-projection-closure"
sys.path.insert(0,str(EXP))
from r135_extended_audit import run_audit  # noqa: E402
PINNED=json.loads((EXP/"R135_EXTENDED_AUDIT.json").read_text(encoding="utf-8"))


class R135ExtendedAudit(unittest.TestCase):
    @classmethod
    def setUpClass(cls): cls.actual=run_audit()

    def test_recomputed_receipt(self): self.assertEqual(self.actual,PINNED)

    def test_exhaustive_event_identity(self):
        x=self.actual["exhaustive"]
        self.assertEqual(x["words_tested"],3279)
        self.assertEqual(x["event_count_mismatches"],0)
        self.assertEqual(x["second_interaction_length_mismatches"],0)

    def test_two_channel_reduction_on_raw_ternary_domain(self):
        x=self.actual["exhaustive"]; r=self.actual["seeded_random"]
        self.assertEqual(x["single_vs_two_channel_full_state_mismatches"],0)
        self.assertEqual(x["mask_support_violations"],0)
        self.assertEqual(x["maximum_mask_value_seen"],3)
        self.assertEqual(r["single_vs_two_channel_full_state_mismatches"],0)
        self.assertTrue(self.actual["channel2_activation_positive_control"]["distinguishes_second_channel"])
        self.assertEqual(self.actual["channel2_activation_positive_control"]["two_channel_interaction_masks"],[12])

    def test_800_random_words_and_later_orbits(self):
        r=self.actual["seeded_random"]
        self.assertEqual(r["words_tested"],800)
        self.assertEqual(r["formula_vs_F2_length_mismatches"],0)
        later=self.actual["later_step_observation"]
        self.assertTrue(later["A_B_equal_length_after_F3"])
        self.assertTrue(later["A_B_different_length_after_F4"])

    def test_bounded_21_21_search(self):
        s=self.actual["small_integer_21_21_search"]
        self.assertEqual(s["cyclic"]["candidate_vectors_tested"],117649)
        self.assertEqual(s["cyclic"]["vectors_returning_21_21"],406)
        self.assertEqual(s["linear_nonoverlap"]["vectors_returning_21_21"],198)
        self.assertEqual(s["linear_overlap"]["vectors_returning_21_21"],208)


if __name__=="__main__": unittest.main()
