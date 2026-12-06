import math
import sys
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments" / "EXP-mfpt-projection-closure"
sys.path.insert(0, str(EXP))

from asymptotic_boundary_frequency_audit import boundary_detunings

from two_level_threshold import (
    chebyshev_u,
    feshbach_endpoint_coupling,
    high_dephasing_ratio,
    mfpt_full,
    mfpt_two_level_feshbach,
    persistent_gamma_threshold,
)


class TwoLevelThresholdTests(unittest.TestCase):
    def test_n2_is_exact_and_has_zero_threshold(self):
        for gamma in (1e-3, .1, 10.):
            self.assertAlmostEqual(
                mfpt_full(2, 6., 1., gamma, .7),
                mfpt_two_level_feshbach(2, 6., 1., gamma, .7),
                places=12,
            )
        result = persistent_gamma_threshold(2, 6., 1., .7)
        self.assertEqual(result["gamma_thr"], 0.0)
        self.assertEqual(result["status"], "EXACT_TWO_LEVEL_IDENTICAL")

    def test_mediator_determinant_feshbach_couplings(self):
        expected = {2: 1., 3: 1/6, 4: 1/35, 5: 1/204}
        for n, target in expected.items():
            self.assertAlmostEqual(feshbach_endpoint_coupling(n, 6., 1.), target, places=13)

    def test_chebyshev_determinant_identity(self):
        self.assertAlmostEqual(chebyshev_u(2, 3.0), 35.0, places=13)
        self.assertAlmostEqual(feshbach_endpoint_coupling(4, 6., 1.), 1/35, places=13)

    def test_exact_high_dephasing_ratio_formula(self):
        self.assertAlmostEqual(high_dephasing_ratio(3, math.sqrt(3), 1.), 1., places=13)
        self.assertAlmostEqual(
            high_dephasing_ratio(4, math.sqrt(1 + math.sqrt(6)), 1.), 1., places=13
        )
        self.assertAlmostEqual(high_dephasing_ratio(3, 6., 1.), 1/12, places=13)

    def test_no_finite_tail_threshold_if_asymptote_outside_band(self):
        result = persistent_gamma_threshold(4, 6., 1., 1.)
        self.assertEqual(result["status"], "NO_FINITE_PERSISTENT_THRESHOLD_ASYMPTOTIC_MISMATCH")
        self.assertTrue(math.isinf(result["gamma_thr"]))

    def test_tuned_n3_threshold_is_refined(self):
        result = persistent_gamma_threshold(3, math.sqrt(3.), 1., 1., grid_points=601)
        self.assertEqual(result["status"], "NUMERICAL_PERSISTENT_TAIL_ESTIMATE")
        self.assertAlmostEqual(result["gamma_thr"], 7.0777936758, places=6)
        self.assertTrue(result["grid_tail_inside_band"])


    def test_exact_Rinf_boundary_is_resolved_by_subleading_terms(self):
        delta_lower = boundary_detunings(4, 0.9)[0]
        inside = persistent_gamma_threshold(
            4, delta_lower, 1.0, 1.0, grid_points=601
        )
        self.assertEqual(inside["status"], "BOUNDARY_ASYMPTOTIC_APPROACH_FROM_INSIDE")
        self.assertTrue(inside["high_dephasing_tail_exists"])
        self.assertTrue(inside["boundary_asymptotic"]["tail_side"].startswith("INSIDE"))
        self.assertTrue(math.isfinite(inside["gamma_thr"]))

        delta_upper = boundary_detunings(4, 1.1)[0]
        outside = persistent_gamma_threshold(
            4, delta_upper, 1.0, 1.0, grid_points=601
        )
        self.assertEqual(
            outside["status"],
            "NO_FINITE_PERSISTENT_THRESHOLD_BOUNDARY_ASYMPTOTIC_MISMATCH",
        )
        self.assertFalse(outside["high_dephasing_tail_exists"])
        self.assertTrue(math.isinf(outside["gamma_thr"]))

if __name__ == "__main__":
    unittest.main()
