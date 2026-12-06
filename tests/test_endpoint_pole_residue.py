import sys
from pathlib import Path
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments" / "EXP-mfpt-projection-closure"
sys.path.insert(0, str(EXP))

from endpoint_pole_residue import (
    PoleResidueError,
    build_pole_residue_realization,
    direct_endpoint_effective_operator,
    direct_endpoint_memory_kernel,
    effective_operator_from_minimal_realization,
    effective_operator_from_residues,
    endpoint_pole_residue_realization,
    memory_kernel_from_residues,
    run_endpoint_pole_residue_audit,
)
from two_level_limit_scan import (
    build_chain_liouvillian,
    endpoint_effective_operator,
)


class EndpointPoleResidueTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fast = run_endpoint_pole_residue_audit("fast")

    def test_fast_pole_residue_audit_passes(self):
        self.assertTrue(all(self.fast["assertions"].values()), self.fast["assertions"])

    def test_complex_frequency_resolvent_uses_general_solve(self):
        n, delta, gamma = 3, 10.0, 0.01
        _, L = build_chain_liouvillian(n, delta, gamma, gamma / 2.0)
        for s in (0.2 + 0.7j, 3.0j, 5.0 + 1.1j):
            direct = direct_endpoint_effective_operator(L, n, s)
            endpoint = endpoint_effective_operator(L, n, s)
            self.assertLess(np.linalg.norm(direct - endpoint, 2), 1e-12)
            model = endpoint_pole_residue_realization(L, n)
            modal = effective_operator_from_residues(model, s)
            factored = effective_operator_from_minimal_realization(model, s)
            self.assertLess(np.linalg.norm(direct - modal, 2), 1e-10)
            self.assertLess(np.linalg.norm(direct - factored, 2), 1e-10)

    def test_time_kernel_and_first_four_moments(self):
        n, delta, gamma = 6, 2.0, 0.2
        _, L = build_chain_liouvillian(n, delta, gamma, gamma / 2.0)
        model = endpoint_pole_residue_realization(L, n)
        for t in (0.0, 0.1, 1.0, 3.0):
            direct = direct_endpoint_memory_kernel(L, n, t)
            modal = memory_kernel_from_residues(model, t)
            self.assertLess(
                np.linalg.norm(direct - modal, 2),
                1e-9 * max(np.linalg.norm(direct, 2), 1.0),
            )


    def test_N2_double_pole_has_one_unobservable_direction(self):
        _, L = build_chain_liouvillian(2, 6.0, 0.2, 0.1)
        model = endpoint_pole_residue_realization(L, 2)
        self.assertEqual(model.source_dimension, 2)
        self.assertEqual(len(model.poles), 1)
        self.assertEqual(model.clustered_multiplicities, (2,))
        self.assertEqual(model.residue_ranks, (1,))
        self.assertEqual(model.realization_A.shape, (1, 1))

    def test_exact_repeated_semisimple_pole_is_grouped(self):
        A = np.diag([-1.0, -1.0]).astype(complex)
        B = np.eye(2, dtype=complex)
        C = np.eye(2, dtype=complex)
        D = np.zeros((2, 2), dtype=complex)
        model = build_pole_residue_realization(A, B, C, D)
        self.assertEqual(len(model.poles), 1)
        self.assertEqual(model.clustered_multiplicities, (2,))
        self.assertEqual(model.residue_ranks, (2,))
        self.assertEqual(model.realization_A.shape, (2, 2))
        self.assertLess(
            np.linalg.norm(
                effective_operator_from_residues(model, 0.3j)
                - np.linalg.solve(0.3j * np.eye(2) - A, np.eye(2)),
                2,
            ),
            1e-12,
        )

    def test_unobservable_mode_is_removed_from_minimal_realization(self):
        A = np.diag([-1.0, -2.0]).astype(complex)
        B = np.array([[1.0], [0.0]], dtype=complex)
        C = np.array([[1.0, 0.0]], dtype=complex)
        D = np.zeros((1, 1), dtype=complex)
        model = build_pole_residue_realization(A, B, C, D)
        self.assertEqual(model.source_dimension, 2)
        self.assertEqual(model.realization_A.shape, (1, 1))
        self.assertEqual(len(model.poles), 2)
        self.assertEqual(model.residue_ranks, (0, 1))
        self.assertLess(
            abs(effective_operator_from_minimal_realization(model, 0.7 + 0.2j)[0, 0]
                - 1.0 / (0.7 + 0.2j + 1.0)),
            1e-12,
        )


    def test_defective_jordan_pole_is_rejected_not_misreported_as_simple(self):
        A = np.array([[-1.0, 1.0], [0.0, -1.0]], dtype=complex)
        B = np.eye(2, dtype=complex)
        C = np.eye(2, dtype=complex)
        D = np.zeros((2, 2), dtype=complex)
        with self.assertRaisesRegex(PoleResidueError, "pole-collision gap=0"):
            build_pole_residue_realization(A, B, C, D)


    def test_defective_jordan_pole_is_rejected_not_misreported_as_simple(self):
        A = np.array([[-1.0, 1.0], [0.0, -1.0]], dtype=complex)
        B = np.eye(2, dtype=complex)
        C = np.eye(2, dtype=complex)
        D = np.zeros((2, 2), dtype=complex)
        with self.assertRaisesRegex(PoleResidueError, "pole-collision gap=0"):
            build_pole_residue_realization(A, B, C, D)

    def test_nearby_distinct_poles_are_not_merged(self):
        A = np.diag([-1.0, -1.0 + 1e-13]).astype(complex)
        B = np.eye(2, dtype=complex)
        C = np.eye(2, dtype=complex)
        D = np.zeros((2, 2), dtype=complex)
        with self.assertRaisesRegex(PoleResidueError, "pole-collision gap=0"):
            build_pole_residue_realization(A, B, C, D)


if __name__ == "__main__":
    unittest.main()
