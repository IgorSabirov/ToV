import sys
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments" / "EXP-mfpt-projection-closure"
sys.path.insert(0, str(EXP))

from r135_counting_scope_audit import run_audit  # noqa: E402

REFERENCE = EXP / "prior" / "R135_REFERENCE.json"


class R135CountingScopeAudit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.audit = run_audit(REFERENCE)

    def test_long_pair_low_order_blindness_and_four_point_separation(self):
        long = self.audit["long_pair"]
        self.assertEqual(long["displaced_three_point"],
                         {"equal": 576, "total": 576, "all_equal": True})
        self.assertEqual(long["displaced_four_point"],
                         {"equal": 10272, "total": 13824, "all_equal": False})
        self.assertEqual(long["contiguous_kgram_equality"],
                         {"1": True, "2": True, "3": True, "4": False})
        obs = long["observables"]
        self.assertEqual([x["M_plus"] for x in obs], [4, 2])
        self.assertEqual([x["M_minus"] for x in obs], [0, 0])
        self.assertEqual([x["N2121"] for x in obs], [2, 1])
        self.assertEqual([x["L2"] for x in obs], [23, 24])

    def test_short_pair_is_not_full_displaced_triple_control(self):
        short = self.audit["short_pair"]
        self.assertEqual(short["displaced_three_point"],
                         {"equal": 22, "total": 64, "all_equal": False})
        self.assertEqual(short["N011_offsets_013"], [1, 0])
        self.assertTrue(short["reflection_plus_cyclic_rotation"])
        obs = short["observables"]
        self.assertEqual([x["M_plus"] for x in obs], [1, 1])
        self.assertEqual([x["M_minus"] for x in obs], [1, -1])
        self.assertEqual([x["L2"] for x in obs], [8, 7])

    def test_binary_alphabet_does_not_force_Mminus_to_zero(self):
        control = self.audit["binary_Mminus_counterexample"]
        obs = control["observables"]
        self.assertEqual(control["word"], "11212122")
        self.assertEqual((obs["N1212"], obs["N2121"]), (2, 1))
        self.assertEqual((obs["M_plus"], obs["M_minus"]), (3, 1))
        self.assertTrue(all(control["binary_reduction_identities"].values()))

    def test_Mplus_counts_period_two_orbit_not_arbitrary_alternation(self):
        control = self.audit["Mplus_period_two_scope_control"]
        self.assertEqual(control["word"], "012012")
        self.assertEqual(control["observables"]["M_plus"], 0)
        self.assertAlmostEqual(
            control["graph_invariants"]["J_w"], 3**0.5 / 2, places=12
        )

    def test_J_and_I_are_structurally_blind_on_R131_24_for_distinct_reasons(self):
        graph = self.audit["long_pair"]["graph_invariants"]
        for item in graph:
            self.assertAlmostEqual(item["J_w"], 0.0, places=12)
            self.assertAlmostEqual(item["I_w"], 0.0, places=12)
            self.assertAlmostEqual(item["mean_trace"][0], -0.5, places=12)
            self.assertAlmostEqual(item["mean_trace"][1], 0.0, places=12)
        self.assertAlmostEqual(graph[0]["mean_trace"][0], graph[1]["mean_trace"][0], places=14)
        self.assertAlmostEqual(graph[0]["mean_trace"][1], graph[1]["mean_trace"][1], places=14)

    def test_M_invariance_under_cyclic_relabeling(self):
        relabel = self.audit["cyclic_relabel_M_controls"]
        self.assertTrue(relabel["all_three_relabels_equal"])
        self.assertEqual(relabel["relabelled_Mplus_Mminus"],
                         [[4, 0], [4, 0], [4, 0]])

    def test_four_forward_shift_trace_has_length_condition(self):
        traces = self.audit["four_forward_shift_trace_without_closure"]
        self.assertEqual(traces, {
            "L4_word_2121": 2.0,
            "L8_word_21210000": 0.0,
            "L24_first_witness": 0.0,
        })


if __name__ == "__main__":
    unittest.main()
