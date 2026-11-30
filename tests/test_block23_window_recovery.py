"""Check the archived B23 noise-index rule and path action using independent identities."""
import importlib.util
from pathlib import Path
import unittest

import numpy as np

FILE = Path(__file__).resolve().parents[1] / "experiments/EXP-fw-response-zero/original/recover_block23.py"
spec = importlib.util.spec_from_file_location("r113_recover_block23", FILE)
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)


class Block23RecoveryTests(unittest.TestCase):
    def test_exactly_these_columns_repeat_the_noise_segment(self):
        cols = np.arange(3000)
        expected = [2969, *range(2975, 3000)]
        for row in (0, 217, 299):
            rows = np.full_like(cols, row)
            times = m.noise_indices(rows, cols, 0)
            repeated = np.all(times == m.noise_indices(rows, cols, 1), axis=1)
            self.assertEqual(cols[repeated].tolist(), expected)
            np.testing.assert_array_equal(times[repeated], m.noise_indices(rows[repeated], cols[repeated], 31))
            self.assertTrue(np.all(times < 30000))
            self.assertEqual(times[-1,-1], 29999)

    def test_action_matches_telescoping_constant_force_after_reflection(self):
        qp0 = np.array([1.58, -1.59])
        qh0 = np.array([.74, -.58])
        noise = np.random.default_rng(33).normal(size=(2, 2, 250))
        fp, fh = .31, -.22
        sigma = .025
        def force(qp, qh, mode):
            return np.full_like(qp,fp), np.full_like(qh,fh)
        work = m.propagate_leg4("det_on", *noise, qp0, qh0, sigma, force)
        def end(q, eta, f, a, b):
            for step in eta.T:
                q = b - abs((q + (2/535)*f + sigma*step - a) % (2*(b-a)) - (b-a))
            return q
        qp = end(qp0.copy(), noise[0], fp, -1.6, 1.6)
        qh = end(qh0.copy(), noise[1], fh, -.6, .75)
        np.testing.assert_allclose(work, (fp*(qp-qp0) + fh*(qh-qh0))/m.KT, atol=2e-11)

    def test_full_replay_retains_period_one_with_known_force(self):
        # Exactly 400 candidate starts per band; every selected column is within the last four.
        qp = np.full((300, 3000), .3, dtype=np.float32)
        qh = np.zeros_like(qp)
        qp[:200, -2:] = .1
        qp[200:, -4:] = .7
        def force(p, h, mode):
            scale = float(mode == "det_on")
            return np.full_like(p, .1*scale), np.full_like(h, -.03*scale)
        got = m.regenerate_leg4(qp,qh,.014,force)
        self.assertEqual(set(got), {"fw_on", "fw_off", "of_on", "of_off"})
        for key, arr in got.items():
            self.assertEqual(arr.shape, (32,400))
            np.testing.assert_array_equal(arr, np.broadcast_to(arr[0], arr.shape))
            if key.endswith("_off"):
                self.assertTrue(np.all(arr == 0))
            else:
                self.assertGreater(np.std(arr[0]), .01)

    def test_pair_is_constant_only_if_both_channels_are_constant(self):
        off = np.array([[0., 0., -4.], [0., 3., -4.], [0., 4., -4.]])
        on = np.array([[1., 1., -5.], [1., 1., -5.], [1., 1., -5.]])
        stats = m.start_summary(on,off)
        self.assertEqual(stats["fixed_pairs"], 2)
        self.assertEqual(stats["varying_only"]["n"], 1)
        self.assertAlmostEqual(stats["all_starts"]["mean"], (on-off).mean())
