"""Analytic controls for R113. These fixtures are independent of the archived force."""
import importlib.util
import itertools
from pathlib import Path
import unittest

import numpy as np

FILE = (Path(__file__).resolve().parents[1] / "experiments" /
        "EXP-fw-response-zero/original/action_response.py")
spec = importlib.util.spec_from_file_location("action_response", FILE)
work = importlib.util.module_from_spec(spec)
spec.loader.exec_module(work)

ALPHA, THETA, NOISE = .2, 1.7, .13


def spectral(r):
    return (1 / r - r) / 2, 2 * r / (1 + r**2)


def four_actions(force, start, steps, h=1.e-5, reflect=False):
    # Enumerate the entire IID symmetric noise distribution. No sampling error.
    signs = np.array(list(itertools.product((-1, 1), repeat=steps)))
    result = np.zeros((2, 2, len(signs)))
    for j, gen in enumerate((-h, h)):
        q = np.empty((len(signs), steps + 1, 1))
        q[:, 0, 0] = start
        for n in range(steps):
            state = q[:, n, 0]
            nxt = state + ALPHA * force(state, gen) + NOISE * signs[:, n]
            if reflect:
                # Periodic folding onto [-1,1] handles any overshoot.
                nxt = 1 - abs((nxt + 1) % 4 - 2)
            q[:, n + 1, 0] = nxt
        for i, read in enumerate((-h, h)):
            result[i, j] = work.left_work(q, force(q[:, :-1], read), THETA)
    return work.crossed_response(result, -h, h)


class FWActionMarkerTests(unittest.TestCase):
    def test_port_and_signed_matrix_element(self):
        for r in (.8, 1., 1.25):
            fw, slope = spectral(r)
            bright, dark = np.array([[1, r, 0], [r, -1, 0]]) / np.hypot(1, r)
            for x in (fw, fw + .07, fw - .07):
                v1, v2 = .5 * bright[:2]
                op = np.array([[x, 1, v1], [1, -x, v2], [v1, v2, .4]])
                self.assertAlmostEqual(bright @ op @ dark, slope * (x - fw))
                if x == fw:
                    np.testing.assert_allclose(op @ dark, (dark @ op @ dark) * dark, atol=1e-14)
                    self.assertEqual(dark[-1], 0)

    def test_tracking_at_three_settings(self):
        for r in (.8, 1., 1.25):
            fw, scale = spectral(r)
            spring, coupling, n = .7 * scale, .9, 4

            def force(q, u):
                return -spring * (q - fw) + coupling * u

            for x in (fw, fw + .12, fw - .12):
                got = four_actions(force, x, n)
                slope = (-2 * ALPHA * coupling * spring / THETA
                         * sum((1 - ALPHA * spring)**(2*i) for i in range(n)))
                self.assertAlmostEqual(got["total"].mean(), slope * (x - fw), places=9)
                np.testing.assert_allclose(got["read"] + got["path"], got["total"], atol=2e-11)

    def test_horizon_shifts_marker_with_zero_local_force_tangent(self):
        r = 1.25
        fw, scale = spectral(r)
        b = .35
        for n in (1, 2, 5):
            def force(q, u):
                return b + u * scale * (q - fw)
            offset = ALPHA * b * (n - 1) / 2
            for x in (fw, fw - offset, fw + .1):
                result = four_actions(force, x, n)["total"].mean()
                self.assertAlmostEqual(result, 2 * ALPHA * b * scale * n / THETA
                                       * (x - fw + offset), places=8)

    def test_action_horizon_250_without_sampling(self):
        # For an affine force F=c*y+d, F_next=(1+alpha*c)*F+c*sigma*noise.
        def mean_work(c, d, y, n):
            avg, variance, squared = c * y + d, 0., 0.
            multiplier = 1 + ALPHA * c
            for _ in range(n):
                squared += variance + avg**2
                avg *= multiplier
                variance = multiplier**2 * variance + (c * NOISE)**2
            return ALPHA * squared / THETA

        fw, scale = spectral(.8)
        n, h, b, k, g = 250, 1.e-6, .35, .7 * scale, .9
        for y in (fw, fw + .12):
            def positive(u):
                return mean_work(-k, k*fw + g*u, y, n)

            def drifting(u):
                return mean_work(u*scale, b - u*scale*fw, y, n)
            expected = (-2 * ALPHA * k * g / THETA * (y - fw)
                        * sum((1 - ALPHA * k)**(2*i) for i in range(n)))
            self.assertAlmostEqual((positive(h) - positive(-h))/(2*h), expected, places=7)
            expected_drift = (2 * ALPHA * b * scale * n / THETA
                              * (y - fw + (n - 1) * ALPHA * b / 2))
            np.testing.assert_allclose((drifting(h) - drifting(-h))/(2*h), expected_drift, rtol=2e-8)

    def test_same_endpoint_forces_different_root(self):
        r = .8
        fw, scale = spectral(r)
        for x in (0, fw, .12):
            def tracking(q, u):
                return .35 + u * scale * (q - fw)

            def stationary(q, u):
                return tracking(q, u) + u * (1 - u) * scale * fw
            for end in (0, 1):
                self.assertEqual(tracking(x, end), stationary(x, end))
            for law, expected in ((tracking, x - fw), (stationary, x)):
                got = four_actions(law, x, 1)["total"].mean()
                self.assertAlmostEqual(got, 2 * ALPHA * .35 * scale * expected / THETA)

    def test_cross_reading_after_reflection(self):
        def force(q, u):
            return .6 + .03*q + u * (1 + q)
        response = four_actions(force, .97, 3, reflect=True)
        np.testing.assert_allclose(response["read"] + response["path"], response["total"], atol=2e-11)
        for name in ("read", "path"):
            self.assertGreater(abs(response[name].mean()), .001)
        q = [[.95], [.85], [.87]]
        self.assertAlmostEqual(work.left_work(q, [[2], [-3]], .5), -.52)

    def test_invalid_inputs(self):
        for q, f, thermal in (([[0],[1]], [[1],[2]], 1), ([[0],[1]], [[1]], 0),
                               ([[0],[np.nan]], [[1]], 1)):
            with self.assertRaises(ValueError):
                work.left_work(q, f, thermal)
        with self.assertRaises(ValueError):
            work.crossed_response(np.zeros((2, 2, 4)), 1, 1)
        with self.assertRaises(ValueError):
            work.crossed_response(np.zeros((2, 4)), -1, 1)
