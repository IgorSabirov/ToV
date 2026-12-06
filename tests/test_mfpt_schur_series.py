import json
import sys
from pathlib import Path
import unittest
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments" / "EXP-mfpt-projection-closure"
sys.path.insert(0, str(EXP))
from schur_series import (
    run_schur_series_audit, sigma4_analytic, sigma4_rational_equal_endpoints
)


class SchurSeriesAudit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = run_schur_series_audit()

    def test_all_registered_assertions_pass(self):
        self.assertEqual([k for k, v in self.result["assertions"].items() if not v], [])

    def test_audit_payload_is_json_serializable(self):
        self.assertTrue(all(type(value) is bool for value in self.result["assertions"].values()))
        json.dumps(self.result, ensure_ascii=False, sort_keys=True)

    def test_reference_rational_coefficients(self):
        x = self.result["reference_case"]["exact_rational_coefficients"]
        self.assertEqual(x, {
            "a": "-41/1690", "b": "-41/1690", "c": "-21040/1742221",
            "d": "1408/134017", "e": "-621/103090",
        })

    def test_rational_special_case_matches_general_formula(self):
        for d1, d2, gamma, kappa in ((3, 6, 2, 1), (6, 3, 0.01, 1), (1, 1.5, 2, 1)):
            _, coeff = sigma4_analytic([0, d1, d2, 0], gamma, kappa)
            rational = sigma4_rational_equal_endpoints(d1, d2, gamma, kappa)
            for key in coeff:
                self.assertAlmostEqual(coeff[key], rational[key], places=11)

    def test_nonzero_terminal_energy_is_in_formula(self):
        base, _ = sigma4_analytic([0, 3, 6, 0], 0.01, 1)
        shifted, _ = sigma4_analytic([0, 3, 6, 2], 0.01, 1)
        self.assertGreater(np.max(np.abs(base - shifted)), 1e-3)
        self.assertAlmostEqual(shifted[0, 3], 0.0, places=14)

    def test_nearest_and_nonlocal_decomposition(self):
        x = self.result["reference_case"]
        m = np.asarray(x["Sigma4"])
        n, f = x["nearest_corrections"], x["nonlocal_corrections"]
        for ij, val in (
            ((0, 1), n["01"]), ((1, 2), n["12"]), ((2, 3), n["23"]),
            ((0, 2), f["02"]), ((1, 3), f["13"]),
        ):
            self.assertAlmostEqual(m[ij], val, places=14)
        self.assertEqual(m[0, 3], 0.0)

    def test_finite_J_Metzler_roots_converge(self):
        rows = self.result["metzler_thresholds"]["finite_J_sweep"]
        for profile, tol in (([3, 6], 1e-6), ([6, 3], 5e-7)):
            selected = [x for x in rows if x["profile"] == profile]
            self.assertLess(abs(selected[-1]["difference"]), tol)


if __name__ == "__main__":
    unittest.main()
