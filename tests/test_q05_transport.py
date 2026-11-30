"""Check the general complex-matrix test against graph Hamiltonians and exact controls."""
from fractions import Fraction
import json
from pathlib import Path
import runpy
import unittest

import numpy as np


class SectorTransport(unittest.TestCase):
    def test_witness_and_controls(self):
        packet = json.loads(Path('closure/inputs/q05_chiral_sector.json').read_bytes())
        record = json.loads(Path('closure/inputs/q05_sector_transport.json').read_bytes())
        step = runpy.run_path('experiments/EXP-q05-sector-transport/test_step.py')
        v, w = step['sector_frames'](packet)
        exact = record['exact_worst_leakage']
        # Reconstruct nearest-neighbour couplings directly from the site coordinates.
        a, b = packet['ports']['A'], packet['ports']['B']
        x, y = np.asarray(packet['sites']).T
        h = ((x[:, None]-x)**2 + 3*(y[:, None]-y)**2 == 4).astype(float)
        eye = np.eye(len(x))
        h[a, b] = h[b, a] = 1.25
        u_cayley = np.linalg.solve(eye + .5j*h, eye - .5j*h)
        p, q = v @ v.T, w @ w.T
        diff = p[:, b]/np.linalg.norm(p[:, b]) - q[:, b]/np.linalg.norm(q[:, b])
        reflection = eye - 2*np.outer(diff, diff)/(diff @ diff)
        swap = eye.copy()
        swap[[a, b]] = swap[[b, a]]
        h[a, b] = h[b, a] = 1.5
        eigen, columns = np.linalg.eigh(h)
        hold = (columns*np.exp(-1.7j*eigen)) @ columns.T
        for name, u in [('identity', eye), ('endpoint_swap', swap), ('householder', reflection),
                        ('final_H_evolution_all_times', hold), ('cayley_midpoint_dt_1', u_cayley)]:
            with self.subTest(step=name):
                result = step['evaluate'](u, v, w, 1e-12)
                self.assertAlmostEqual(result['worst_probability'], float(Fraction(exact[name])), places=12)
                self.assertLess(result['leakage_amplitudes'][1], 1e-12)
                self.assertEqual(result['status'] == 'within_tolerance', name == 'householder')
        # A generic complex step allows leakage in both directions.
        u = np.fft.fft(eye, norm='ortho')
        result = step['evaluate'](u, v, w, 1e-12)
        self.assertGreater(result['leakage_amplitudes'][1], .1)
        psi = np.array([complex(re, im) for re, im in result['worst_input_in_site_order']])
        np.testing.assert_allclose(p @ psi, psi, atol=1e-12)
        self.assertAlmostEqual(np.linalg.norm(psi), 1)
        self.assertAlmostEqual(np.linalg.norm((eye-q) @ u @ psi)**2, result['worst_probability'])
        with self.assertRaisesRegex(ValueError, 'unitarity'):
            step['evaluate'](p, v, w, 1e-12)
