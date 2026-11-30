"""Independent floating-point reconstruction of the exact Q05 producer output."""
from fractions import Fraction
import json
from pathlib import Path
import unittest

import numpy as np


class ChiralSector(unittest.TestCase):
    def test_published_spectra_and_quench(self):
        data = json.loads(Path('closure/inputs/q05_chiral_sector.json').read_bytes())
        sites = [tuple(s) for s in data['sites']]
        x, y = np.array(sites).T
        distance2 = (x[:, None]-x)**2 + 3*(y[:, None]-y)**2
        clean = (distance2 == 4).astype(float)
        a, b = sites.index((-1, -1)), sites.index((-2, 0))
        projectors = {}
        for name, case in data['cases'].items():
            with self.subTest(case=name):
                h = clean.copy()
                if name == 'bond':
                    h[a, b] = h[b, a] = 1.5
                elif name == 'isolate_A':
                    h[a, :] = h[:, a] = 0
                elif name in ('onsite_A', 'onsite_B'):
                    port = a if name == 'onsite_A' else b
                    h[port, port] = 0.25
                elif name == 'mass':
                    h += np.diag([-0.25]*10 + [0.25]*12)
                else:
                    self.assertEqual(name, 'clean')
                energy, vectors = np.linalg.eigh(h)
                zero = np.abs(energy) < 1e-10
                self.assertEqual(int(zero.sum()), case['zero_modes'])
                p = vectors[:, zero] @ vectors[:, zero].T
                expected = [float(Fraction(w)) for w in case['port_weights']]
                np.testing.assert_allclose(p.diagonal(), expected, atol=1e-12, rtol=0)
                gap = min(abs(energy[~zero]))
                lo, hi = map(Fraction, case['gap_to_nonzero_t'])
                self.assertLessEqual(float(lo)-1e-12, gap)
                self.assertLessEqual(gap, float(hi)+1e-12)
                projectors[name] = p
        for name in ('clean', 'bond'):
            v = np.array(data['sudden_bond_change'][name+'_basis'], dtype=float).T
            basis_projector = v @ np.linalg.solve(v.T @ v, v.T)
            np.testing.assert_allclose(basis_projector, projectors[name][10:, 10:], atol=1e-12, rtol=0)
        measured = np.trace(projectors['clean'] @ projectors['bond'])/2
        expected = Fraction(data['sudden_bond_change']['survival_probability'])
        self.assertAlmostEqual(measured, float(expected), places=12)
