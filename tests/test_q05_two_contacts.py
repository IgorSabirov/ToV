"""Independent spectral evolution and integer small-time check of the Q05 register."""
import json
from pathlib import Path
import unittest

import numpy as np
from scipy.linalg import eigvalsh


def packet(name):
    return json.loads((Path('closure/inputs') / (name+'.json')).read_bytes())


class RegisterSwitch(unittest.TestCase):
    def check_interval(self, value, span):
        low, high = map(float, span)
        # Independent floating-point diagonalization; the published rational intervals stand alone.
        self.assertLessEqual(low-3e-14, value)
        self.assertLessEqual(value, high+3e-14)
        self.assertLess(high-low, 2e-12)

    def test_switch_and_target(self):
        graph = packet('q05_chiral_sector')
        modes = packet('q05_sector_transport')['vectors_on_B']
        published = packet('q05_two_contact_switch')
        x, y = np.asarray(graph['sites']).T
        n = len(x)
        h = ((x[:,None]-x)**2+3*(y[:,None]-y)**2 == 4).astype(int)
        sites = list(map(tuple, graph['sites']))
        a, b, a2, b2 = map(sites.index, [(-1,-1),(-2,0),(-1,1),(-2,2)])
        int_h1 = 2*h
        int_h1[a,b] = int_h1[b,a] = 3
        target_energy, basis = np.linalg.eigh(int_h1/2)
        w = basis[:,abs(target_energy)<1e-12]
        raw_v = np.zeros((n,2),dtype=int)
        raw_v[graph['n_A']:] = np.array([modes['common'], modes['old_bright']]).T
        raw_w = raw_v.copy()
        raw_w[graph['n_A']:,1] = modes['new_bright']
        v = raw_v / np.linalg.norm(raw_v,axis=0)
        np.testing.assert_allclose(h@v,0,atol=1e-14)
        self.assertEqual(w.shape, (22,2))
        c = np.zeros_like(h)
        for key, edge, fourth in [('one_contact',(a,b),[[0,0],[0,21120]]),
                                  ('two_contacts',(a2,b2),[[128,-64],[-11008,22400]])]:
            with self.subTest(arm=key):
                i,j=edge
                c[i,j]=c[j,i]=1
                k2=np.block([[2*h,2*c],[2*c,int_h1]])
                power=np.vstack([raw_v, np.zeros_like(raw_v)])
                for order in range(1,5):
                    power=k2@power
                    np.testing.assert_array_equal(raw_w.T@power[n:], fourth if order==4 else np.zeros((2,2)))
                eigen, evec=np.linalg.eigh(k2/2)
                switched=(evec[n:]*np.exp(-1j*eigen))@(evec[:n].T@v)
                singular=np.linalg.svd(switched,compute_uv=False)[::-1]
                target=w.T@switched
                outside=switched-w@target
                s=switched.conj().T@switched
                g=target.conj().T@target
                row=published[key]
                for value, span in zip(singular,row['singular_value_intervals']):
                    self.check_interval(value,span)
                for name, mat in [('switch',s),('switch_and_target',g),
                                  ('switch_outside_target',outside.conj().T@outside)]:
                    expected=row['normalized_effects_00_01_11'][name]
                    np.testing.assert_allclose(mat[np.triu_indices(2)],expected,rtol=0,atol=2e-15)
                    for z,span in zip(np.linalg.eigvalsh(mat),row['min_max_probability_intervals'][name]):
                        self.check_interval(z,span)
                    for z,span in zip(mat.diagonal().real,row['g_and_x_probability_intervals'][name]):
                        self.check_interval(z,span)
                conditional=eigvalsh(g,s) if key=='two_contacts' else [g[1,1].real/s[1,1].real]*2
                for z,span in zip(conditional,row['conditional_target_min_max_intervals']):
                    self.check_interval(z,span)
