import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments" / "EXP-mfpt-projection-closure"
sys.path.insert(0, str(EXP))

from asymptotic_boundary_frequency_audit import (
    boundary_detunings, boundary_tail_side, critical_kappa_for_boundary,
    frequency_lift_case, ratio_high_gamma_coefficients, run_boundary_frequency_audit,
)


class BoundaryAsymptoticFrequencyAuditTests(unittest.TestCase):
    def test_fast_audit_assertions(self):
        result = run_boundary_frequency_audit("fast")
        self.assertTrue(all(result["assertions"].values()))
        self.assertEqual(result["summary"]["boundary_row_count"], 8)

    def test_boundary_roots_and_one_sided_rule(self):
        lo = boundary_detunings(4, 0.9)[0]
        hi = boundary_detunings(4, 1.1)[0]
        self.assertAlmostEqual(ratio_high_gamma_coefficients(4, lo, 1.0, 1.0)["R_inf"], .9, places=8)
        self.assertAlmostEqual(ratio_high_gamma_coefficients(4, hi, 1.0, 1.0)["R_inf"], 1.1, places=8)
        self.assertEqual(boundary_tail_side(.9, .2, 0.0), "INSIDE_BAND")
        self.assertEqual(boundary_tail_side(1.1, .2, 0.0), "OUTSIDE_BAND")

    def test_c1_zero_uses_c2(self):
        n, target = 4, 1.1
        delta = boundary_detunings(n, target)[0]
        roots = critical_kappa_for_boundary(n, delta, 1.0)
        self.assertEqual(len(roots), 1)
        coeff = ratio_high_gamma_coefficients(n, delta, 1.0, roots[0])
        self.assertLess(abs(coeff["c1_over_J"]), 1e-8)
        self.assertGreater(coeff["c2_over_J2"], 0.0)
        self.assertEqual(boundary_tail_side(target, coeff["c1_over_J"], coeff["c2_over_J2"]), "OUTSIDE_BAND_SECOND_ORDER")

    def test_direct_high_gamma_mfpt_matches_expansion(self):
        n, target, J, kappa = 3, .9, 1.0, 1.0
        delta = boundary_detunings(n, target)[0]
        coeff = ratio_high_gamma_coefficients(n, delta, J, kappa)
        from two_level_limit_scan import build_chain_liouvillian, feshbach_endpoint_hamiltonian
        from numpy.linalg import solve
        H, _ = build_chain_liouvillian(n, delta, 1.0, kappa, J)
        jf = abs(feshbach_endpoint_hamiltonian(H)[0,1])
        for gamma in (1e3, 1e4, 1e5):
            _, L = build_chain_liouvillian(n, delta, gamma, kappa, J)
            b = np.zeros(n*n, dtype=complex); b[0] = 1.0
            rho = solve(-L, b)
            tn = np.trace(rho.reshape((n,n), order="F")).real
            t2 = (gamma + kappa/2)/(2*jf*jf) + 2/kappa
            measured = tn/t2
            predicted = target + coeff["c1_over_J"]*J/gamma + coeff["c2_over_J2"]*(J/gamma)**2
            self.assertLess(abs(measured-predicted), 6.0*(J/gamma)**3 + 1e-12)

    def test_frequency_lift_keeps_E_and_s_independent_and_N2_exact(self):
        control = frequency_lift_case(2, 0.0, 1.0, .2, .1)
        self.assertLess(control["open_system_L_eff_relative_error_max"], 1e-10)
        self.assertLess(control["Hilbert_Feshbach_resolvent_identity_max_relative_error"], 1e-10)
        result = run_boundary_frequency_audit("fast")
        self.assertTrue(result["assertions"]["E_and_s_axes_are_kept_independent"])


if __name__ == "__main__":
    unittest.main()
