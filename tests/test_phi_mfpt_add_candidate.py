import sys
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from closure.phi_mfpt_add_candidate import run_candidate_audit  # noqa: E402


class PhiMfptAddCandidateTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.audit = run_candidate_audit()

    def test_signed_grade_word_matches_oriented_bare_bohr_word_in_split_regime(self):
        comparison = self.audit["bare_bohr_comparison"]
        c36 = comparison["profile_36"]
        c63 = comparison["profile_63"]
        self.assertEqual(c36["bare"]["word"], "022211")
        self.assertEqual(c63["bare"]["word"], "011122")
        self.assertEqual(c36["dominant_pair"]["signed_grade_word"], "022211")
        self.assertEqual(c63["dominant_pair"]["signed_grade_word"], "011122")
        self.assertEqual(c36["group_mass_word"], "022211")
        self.assertEqual(c63["group_mass_word"], "011122")
        # The unsigned |i-j| distance code from the initial sketch loses
        # orientation and therefore cannot distinguish the reversed profiles.
        self.assertEqual(c36["dominant_pair"]["unsigned_site_distance_word"], "200101")
        self.assertEqual(c63["dominant_pair"]["unsigned_site_distance_word"], "200101")

    def test_near_resonance_is_an_explicit_failure_of_hard_symbol_assignment(self):
        control = self.audit["bare_bohr_comparison"]["near_resonance_3_3p01"]
        self.assertEqual(control["bare"]["word"], "022211")
        self.assertEqual(control["spectral_group_mass"]["word"], "022121")
        self.assertLess(control["spectral_group_mass"]["minimum_grade_confidence"], 0.6)

    def test_spectral_words_distinguish_reversed_profiles(self):
        self.assertEqual(
            [x["word"] for x in self.audit["profile_36"]],
            ["022211"] * 6,
        )
        self.assertEqual(
            [x["word"] for x in self.audit["profile_63_fixed_boundary"]],
            ["011122"] * 6,
        )

    def test_Z3_coherence_grade_dimensions_are_exact(self):
        self.assertEqual(self.audit["coherence_grade_sector_dimensions"], [2, 5, 5])

    def test_PQ_boundary_enters_and_exits_only_grades_one_and_two(self):
        incidence = self.audit["P_Q_boundary_incidence"]
        expected_ports = [0.0, (6 ** 0.5) * 0.25, (6 ** 0.5) * 0.25]
        for actual, expected in zip(incidence["L_PQ_grade_frobenius"], expected_ports):
            self.assertAlmostEqual(actual, expected, places=12)
        for actual, expected in zip(incidence["L_QP_grade_frobenius"], expected_ports):
            self.assertAlmostEqual(actual, expected, places=12)
        root2J = (2 ** 0.5) * 0.25
        expected_V = [
            [0.0, root2J, root2J],
            [root2J, 0.0, 2.0 * root2J],
            [root2J, 2.0 * root2J, 0.0],
        ]
        for row, expected_row in zip(incidence["Q_offgrade_frobenius_matrix"], expected_V):
            for actual, expected in zip(row, expected_row):
                self.assertAlmostEqual(actual, expected, places=12)

    def test_word_is_confident_on_the_declared_profiles(self):
        for name in ("profile_36", "profile_63_fixed_boundary"):
            for record in self.audit[name]:
                self.assertGreaterEqual(record["minimum_grade_confidence"], 0.98)
                self.assertGreater(record["minimum_adjacent_positive_frequency_gap"], 1e-9)

    def test_exact_gamma_shift_makes_the_word_gamma_independent(self):
        self.assertTrue(self.audit["gamma_invariance"]["profile_36_word_constant"])
        self.assertTrue(self.audit["gamma_invariance"]["profile_63_word_constant"])
        self.assertLess(self.audit["gamma_shift_identity_max_residual"], 1e-12)

    def test_full_reflection_is_equivariant_under_grade_involution(self):
        result = self.audit["reflection_equivariance"]
        self.assertTrue(result["holds"])
        self.assertEqual(result["profile_36_word"], "022211")
        self.assertEqual(result["full_reflection_word"], "011122")

    def test_actual_pinned_ADD_engine_separates_the_orbits(self):
        orbit_36 = self.audit["profile_36"][2]["add_orbit"]
        orbit_63 = self.audit["profile_63_fixed_boundary"][2]["add_orbit"]
        self.assertEqual(
            [x["word"] for x in orbit_36],
            ["022211", "022310", "0230300", "030210200"],
        )
        self.assertEqual(
            [x["word"] for x in orbit_63],
            ["011122", "11122", "1123", "1303"],
        )
        self.assertEqual([x["length"] for x in orbit_36], [6, 6, 7, 9])
        self.assertEqual([x["length"] for x in orbit_63], [6, 5, 4, 4])

    def test_R135_current_carries_orientation_while_Mplus_Mminus_do_not(self):
        x36 = self.audit["profile_36"][2]
        x63 = self.audit["profile_63_fixed_boundary"][2]
        self.assertEqual((x36["initial_M_plus"], x36["initial_M_minus"]), (0, 0))
        self.assertEqual((x63["initial_M_plus"], x63["initial_M_minus"]), (0, 0))
        self.assertAlmostEqual(x36["initial_J_w"], -(3 ** 0.5) / 4, places=12)
        self.assertAlmostEqual(x63["initial_J_w"], +(3 ** 0.5) / 4, places=12)

    def test_endpoint_Feshbach_E0_is_diagonal_shift_not_J_eff(self):
        values = self.audit["endpoint_feshbach_E0_diagonal_mismatch"]
        expected = (0.25 ** 2) * 3.0 / (3.0 * 6.0 - 0.25 ** 2)
        self.assertAlmostEqual(values["profile_36"], expected, places=14)
        self.assertAlmostEqual(values["profile_63"], expected, places=14)

    def test_initial_R135_four_motif_counts_do_not_yet_carry_the_signal(self):
        for name in ("profile_36", "profile_63_fixed_boundary"):
            record = self.audit[name][2]
            self.assertEqual(record["initial_M_plus"], 0)
            self.assertEqual(record["initial_M_minus"], 0)

    def test_local_detuning_perturbations_keep_the_mode_code(self):
        robustness = self.audit["local_detuning_robustness"]
        self.assertEqual(
            [x["word"] for x in robustness],
            ["022211", "022211", "022211", "022211", "011122", "011122"],
        )
        self.assertGreaterEqual(
            min(x["minimum_grade_confidence"] for x in robustness), 0.98
        )

    def test_same_ADD_word_cannot_represent_gamma_dependent_MFPT_ratio(self):
        values = self.audit["existing_MFPT_ratio_T63_over_T36"]
        self.assertEqual(values["gamma_0p01"], 2.0527402331519795)
        self.assertEqual(values["gamma_1"], 0.7510355601726716)
        self.assertNotAlmostEqual(values["gamma_0p01"], values["gamma_1"])


if __name__ == "__main__":
    unittest.main()
