"""Arithmetic checks on the archived Block 24 transcript, without raw trajectories."""
import unittest

import numpy as np


class Block24Transcript(unittest.TestCase):
    def test_shell_contrasts_from_rounded_window_means(self):
        counts = np.array([50, 70, 92, 120])
        inside = np.array([0.0120, 0.0143, 0.0223, 0.0070])
        outside = np.array([-0.0178, -0.0201, -0.0249, -0.0231])
        global_means = (counts * inside + (400 - counts) * outside) / 400
        # Each printed mean has rounding error of at most 0.00005.
        self.assertLessEqual(global_means.max() - global_means.min(), 0.0001)
        shells = np.diff(counts * inside) / np.diff(counts)
        self.assertAlmostEqual(shells[1], 0.04775, places=5)
        self.assertAlmostEqual(shells[2], -0.04327, places=5)

    def test_negative_control_indices(self):
        perm = np.random.default_rng(24).permutation(400)
        cal, tst = perm[:200], perm[200:]
        # S_pass[perm][tst] selects these original row indices.
        control = perm[tst]
        self.assertEqual(np.intersect1d(cal, tst).size, 0)
        self.assertEqual(np.intersect1d(cal, control).size, 95)
        self.assertEqual(np.intersect1d(tst, control).size, 105)

    def test_mahalanobis_contrast_is_below_shuffle_interval(self):
        contrast = 1.0898 - 2.4404
        self.assertAlmostEqual(contrast, -1.3506)
        self.assertLess(contrast, -0.2721)
