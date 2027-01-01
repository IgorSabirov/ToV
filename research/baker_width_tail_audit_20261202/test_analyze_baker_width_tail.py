#!/usr/bin/env python3
"""Regression tests for the Baker width-tail endpoint audit."""
import unittest

from analyze_baker_width_tail import (
    DATA,
    TARGET_D_FM,
    build_analysis,
    fold_even_profile,
    integrate_radial,
    read_grace_set,
    verify_inputs,
)


class BakerWidthTailAuditTests(unittest.TestCase):
    def test_all_upstream_input_hashes(self):
        hashes = verify_inputs()
        self.assertEqual(len(hashes), 5)
        self.assertTrue(all(x["status"] == "PASS" for x in hashes.values()))

    def test_target_full_width_measured_endpoint(self):
        rows = read_grace_set(
            DATA / "Ex_FULL_d0.9fm_scaling_normfact.agr", "G0.S0"
        )
        r, e, s = fold_even_profile(rows)
        result = integrate_radial(r, e, s, append_zero_node=False)
        self.assertAlmostEqual(result["width_fm"], 0.2403294140296118, places=12)
        self.assertAlmostEqual(result["sqrt_sigma_eff_GeV"], 0.4649849453559453, places=12)

    def test_target_full_width_next_zero_node_hypothesis(self):
        rows = read_grace_set(
            DATA / "Ex_FULL_d0.9fm_scaling_normfact.agr", "G0.S0"
        )
        r, e, s = fold_even_profile(rows)
        result = integrate_radial(r, e, s, append_zero_node=True)
        self.assertAlmostEqual(result["r_max_fm"], 2.280454, places=6)
        self.assertAlmostEqual(result["width_fm"], 0.1647758973913812, places=12)
        self.assertAlmostEqual(result["width_diagonal_error_fm"], 0.10508255220244363, places=12)
        self.assertAlmostEqual(result["sqrt_sigma_eff_GeV"], 0.4649958138239982, places=12)

    def test_np_target_width_is_a_control(self):
        rows = read_grace_set(
            DATA / "Ex_NP_d0.9fm_scaling_normfact.agr", "G0.S0"
        )
        r, e, s = fold_even_profile(rows)
        raw = integrate_radial(r, e, s, append_zero_node=False)
        zero = integrate_radial(r, e, s, append_zero_node=True)
        self.assertAlmostEqual(raw["width_fm"], 0.5749862823162002, places=12)
        self.assertAlmostEqual(zero["width_fm"], 0.5682359476712935, places=12)

    def test_all_ten_scaling_profiles_are_included(self):
        result = build_analysis()
        self.assertEqual(len(result["scaling_profiles"]["full"]), 5)
        self.assertEqual(len(result["scaling_profiles"]["np"]), 5)
        self.assertEqual(
            result["scaling_profiles"]["full"]["G0.S0"]["d_fm"], TARGET_D_FM
        )

    def test_author_integrated_full_width_is_read_from_grace(self):
        result = build_analysis()
        row = result["target_comparison"]["full"]
        self.assertAlmostEqual(row["author_width_fm"], 0.158464, places=12)
        self.assertAlmostEqual(row["author_width_error_fm"], 0.05371, places=12)
        self.assertAlmostEqual(row["author_sqrt_sigma_eff_GeV"], 0.464997, places=12)

    def test_np_3d_grid_is_not_claimed(self):
        result = build_analysis()
        status = result["np_3d_grid_availability"]
        self.assertEqual(status["status"], "NOT_FOUND_IN_ARXIV_ANCILLARY_INDEX")
        self.assertFalse(status["available_target_distance_data"]["has_seven_longitudinal_slices"])

    def test_candidate_typo_is_not_promoted_to_fact(self):
        result = build_analysis()
        candidate = result["candidate_typo"]
        self.assertEqual(candidate["status"], "HYPOTHESIS_NOT_VERIFIED")
        self.assertFalse(candidate["confirmed_publication_typo"])


if __name__ == "__main__":
    unittest.main()
