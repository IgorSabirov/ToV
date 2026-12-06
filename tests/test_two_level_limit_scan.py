import sys
from pathlib import Path
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments" / "EXP-mfpt-projection-closure"
sys.path.insert(0, str(EXP))

from two_level_limit_scan import (
    _effective_from_spectrum,
    _kernel_spectrum,
    build_chain_liouvillian,
    endpoint_effective_operator,
    endpoint_memory_kernel,
    feshbach_endpoint_hamiltonian,
    run_two_level_limit_scan,
)


class EndpointTwoLevelLimitTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = run_two_level_limit_scan("fast", include_raw=False)

    def test_fast_scan_assertions_pass(self):
        self.assertTrue(all(self.result["assertions"].values()))

    def test_n2_is_exactly_the_two_level_reference(self):
        rows = [row for row in self.result["case_summaries"] if row["N"] == 2]
        self.assertEqual(len(rows), 2)
        for row in rows:
            self.assertEqual(row["L_eff_s0_relative_error"], 0.0)
            self.assertEqual(row["L_eff_max_relative_error_on_frequency_grid"], 0.0)
            self.assertEqual(row["K_normalized_shape_max_distance_on_time_grid"], 0.0)
            self.assertAlmostEqual(row["K_N0_over_K_20"], 1.0, places=14)

    def test_feshbach_coupling_obeys_mediator_determinant_recurrence(self):
        delta = 6.0
        expected = {2: 1.0, 3: 1.0 / 6.0, 4: 1.0 / 35.0, 5: 1.0 / 204.0}
        for n, target in expected.items():
            H, _ = build_chain_liouvillian(n, delta, 0.01, 0.005)
            H_eff = feshbach_endpoint_hamiltonian(H)
            self.assertAlmostEqual(abs(H_eff[0, 1]), target, places=13)

    def test_spectral_resolvent_matches_direct_schur_solve(self):
        n, delta, gamma = 8, 6.0, 0.01
        _, L = build_chain_liouvillian(n, delta, gamma, gamma / 2.0)
        spectrum = _kernel_spectrum(L, n)
        for s in (0.0, 0.2 + 0.7j, 3.0j, 5.0 + 1.1j):
            direct = endpoint_effective_operator(L, n, s)
            spectral = _effective_from_spectrum(L, n, spectrum, s)
            self.assertLess(np.linalg.norm(direct - spectral, 2), 1e-10)

    def test_memory_kernel_is_two_by_two_and_zero_time_exact(self):
        n, delta, gamma = 5, 4.0, 0.05
        _, L = build_chain_liouvillian(n, delta, gamma, gamma / 2.0)
        K0 = endpoint_memory_kernel(L, n, 0.0)
        self.assertEqual(K0.shape, (2, 2))
        self.assertTrue(np.all(np.isfinite(K0)))
        self.assertLess(np.linalg.norm(K0 - K0.conj().T, 2), 1e-12)


if __name__ == "__main__":
    unittest.main()
