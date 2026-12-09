import importlib.util
import json
import sys
from pathlib import Path
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments" / "EXP-mfpt-projection-closure"
sys.path.insert(0, str(EXP))

# Load the experiment's check.py by absolute path. A top-level module called
# "check" is also used by tools/check.py, so importing by bare name can depend
# on unittest discovery order and resolve to the wrong file.
_spec = importlib.util.spec_from_file_location(
    "mfpt_projection_closure_check", EXP / "check.py"
)
if _spec is None or _spec.loader is None:
    raise ImportError(f"Cannot load experiment check.py from {EXP}")
_check = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = _check
_spec.loader.exec_module(_check)
build = _check.build

from memory_kernel import effective_population_operator
from laplace_memory_sweep import (
    public_laplace_memory_summary,
    run_laplace_memory_sweep,
)


class LaplaceMemorySweepTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        reference = json.loads(
            (EXP / "REFERENCE_RESULTS.json").read_text(encoding="utf-8")
        )
        cls.tail_reference = reference["memory_kernel_audit"]["numerical_robustness"][
            "gamma_1_profile_63_kernel_tail_reference"
        ]
        cls.tail_tolerance = reference["memory_kernel_audit"]["numerical_robustness"][
            "absolute_assertion_tolerance"
        ]
        cls.result = run_laplace_memory_sweep(
            build,
            reference["roots"]["gamma_1"],
            reference["roots"]["gamma_2"],
        )
        cls.summary = public_laplace_memory_summary(cls.result)

    def test_all_registered_assertions_pass(self):
        failed = [
            key for key, value in self.result["assertions"].items()
            if not value
        ]
        self.assertEqual(failed, [])

    def test_frequency_scan_contains_full_complex_matrices(self):
        rows = self.result["_leff_rows"]
        self.assertEqual(len(rows), 984)
        self.assertEqual(
            sum(row["axis"] == "positive_real" for row in rows), 496
        )
        self.assertEqual(
            sum(row["axis"] == "positive_imaginary" for row in rows), 488
        )
        for row in rows:
            values = [
                row[f"Leff_{i}{j}_{part}"]
                for i in range(4) for j in range(4)
                for part in ("re", "im")
            ]
            self.assertTrue(np.all(np.isfinite(values)))

    def test_frequency_matrix_anchors_are_full_4x4_complex(self):
        anchors = self.summary["frequency_scan"]["anchor_matrices"]
        self.assertEqual(len(anchors), 12)
        for anchor in anchors:
            real = np.asarray(anchor["Leff_real_4x4"])
            imag = np.asarray(anchor["Leff_imag_4x4"])
            self.assertEqual(real.shape, (4, 4))
            self.assertEqual(imag.shape, (4, 4))
            self.assertTrue(np.all(np.isfinite(real)))
            self.assertTrue(np.all(np.isfinite(imag)))

    def test_zero_frequency_anchor_is_the_static_schur_operator(self):
        row = next(
            x for x in self.summary["frequency_scan"]["anchor_matrices"]
            if x["profile"] == "36"
            and x["gamma_label"] == "gamma_1"
            and x["axis"] == "positive_real"
            and x["u_over_lambda_full"] == 0.0
        )
        L = build((3, 6), row["gamma"])[1]
        matrix = np.asarray(row["Leff_real_4x4"]) + 1j * np.asarray(
            row["Leff_imag_4x4"]
        )
        expected = effective_population_operator(L, 0.0)
        self.assertLess(np.linalg.norm(matrix - expected, 2), 1e-12)

    def test_low_gamma_slow_Q_profile_has_resolved_tail_anchor(self):
        row = next(
            x for x in self.summary["time_scan"]["anchor_norms"]
            if x["profile"] == "63"
            and x["gamma_label"] == "gamma_1"
            and abs(x["t_over_tau_full"] - 1.0) < 1e-9
        )
        # The committed numerical-robustness record documents run-to-run
        # variation up to the stated absolute tolerance (not eight fixed decimals).
        self.assertAlmostEqual(
            row["K_norm_ratio_to_K0"], self.tail_reference,
            delta=self.tail_tolerance,
        )
        self.assertGreaterEqual(
            row["K_envelope_ratio_to_K0"],
            row["K_norm_ratio_to_K0"],
        )

    def test_second_mfpt_root_is_deep_in_the_short_memory_regime(self):
        rows = [
            x for x in self.summary["time_scan"]["anchor_norms"]
            if x["gamma_label"] == "gamma_2"
            and abs(x["t_over_tau_full"] - 1.0) < 1e-9
        ]
        self.assertEqual(len(rows), 2)
        self.assertLess(max(x["K_norm_ratio_to_K0"] for x in rows), 1e-170)

    def test_laplace_transform_crosscheck_is_numerically_closed(self):
        errors = [
            value["relative_matrix_error"]
            for profile in self.summary["laplace_integral_crosscheck"].values()
            for value in profile.values()
        ]
        self.assertLess(max(errors), 1e-8)


if __name__ == "__main__":
    unittest.main()
