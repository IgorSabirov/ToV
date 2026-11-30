"""Artificial action surfaces exercise the reader; no archived trajectories enter CI."""
import importlib.util
from pathlib import Path
import unittest

FILE = Path(__file__).resolve().parents[1] / "experiments/EXP-fw-response-zero/original/analyze.py"
spec = importlib.util.spec_from_file_location("original_fw_analysis", FILE)
analysis = importlib.util.module_from_spec(spec)
spec.loader.exec_module(analysis)


def fixture(fraction, stencil="central", h=0.2, offset=0.):
    grid = [i / 100 for i in range(-50, 51)]
    levels = []
    for r in analysis.RATIOS:
        fw = analysis.fw_prediction(r)
        rows = []
        for y in grid:
            def action(u):
                return (y - fraction * fw - offset) * u + u**3 / 6
            contrasts = []
            for s in (h, h / 2, h / 4):
                if stencil == "central":
                    value = action(s) - action(-s)
                else:
                    value = -3 * action(0) + 4 * action(s) - action(2 * s)
                contrasts.append([value - 1e-8, value + 1e-8])
            rows.append(contrasts)
        levels.append(dict(r=r, fw=[fw - .001, fw + .001], contrasts=rows))
    return dict(y=grid, stencil=stencil, h=h, third_bound=1, orientation=1, levels=levels)


class OriginalFWTests(unittest.TestCase):
    def test_spectral_design(self):
        for r, expected in zip(analysis.RATIOS, (0.225, 0.0, -0.225)):
            self.assertAlmostEqual(analysis.fw_prediction(r), expected)

    def test_tracking_both_interventions(self):
        for stencil in ("central", "forward"):
            with self.subTest(stencil=stencil):
                out = analysis.analyze(fixture(1, stencil))
                self.assertEqual(out["interval_verdict"], "TRACKING_WITHIN_TOLERANCE")
                self.assertFalse(out["stationary_within_tolerance"])

    def test_absolute_marker_and_tracking_with_offset(self):
        for offset, expected in ((0., "WITHIN_TOLERANCE"), (.12, "OUTSIDE_TOLERANCE"),
                                 (.045, "INCONCLUSIVE")):
            with self.subTest(offset=offset):
                out = analysis.analyze(fixture(1, offset=offset))
                self.assertEqual(out["interval_verdict"], "TRACKING_WITHIN_TOLERANCE")
                self.assertEqual(out["absolute_marker_verdict"], expected)

    def test_stationary_partial_and_reversed(self):
        for fraction in (0, .4, -1):
            with self.subTest(fraction=fraction):
                out = analysis.analyze(fixture(fraction))
                self.assertEqual(out["interval_verdict"], "INCOMPATIBLE_WITH_TRACKING")
                self.assertEqual(out["stationary_within_tolerance"], fraction == 0)

    def test_unresolved_geometry(self):
        t = fixture(1)
        t["levels"][0]["fw"] = [-.3, .3]
        self.assertFalse(analysis.analyze(t)["calibrated_spectrum"])
        self.assertEqual(analysis.analyze(t)["interval_verdict"], "INCONCLUSIVE")

    def test_disagreeing_steps_or_wrong_branch(self):
        t = fixture(1)
        t["levels"][0]["contrasts"][10][1] = [3, 4]
        self.assertIsNone(analysis.analyze(t)["levels"][0]["root"])
        self.assertIsNone(analysis.root_band([0, 1, 2, 3], [(-2,-1), (1,2), (-1,0), (3,4)], 1))
        self.assertEqual(analysis.root_band([-1, 0, 1], [(1,1), (0,0), (-1,-1)], -1), (0,0))

    def test_coordinate_shift_and_bad_inputs(self):
        t = fixture(1)
        t["levels"][2]["fw"] = [.224, .226]
        self.assertEqual(analysis.analyze(t)["interval_verdict"], "INCONCLUSIVE")
        for rows in ([], [[0,0]] * 2, [[0,0]] * 4, [[0,0], [float("nan"), 0], [0,0]]):
            with self.assertRaises(ValueError):
                analysis.derivative_band(rows, .25, 1, "central")

    def test_nonidentifiability_with_complete_baseline(self):
        # Normalized endpoints 0,1 and the entire baseline agree for every k.
        def action(x, u, lam, k):
            return x * u - k * lam * u * (1 - u)
        for k in (-1, 0, .4, 1):
            for u in (0, .125, .5, 1):
                self.assertEqual(action(.1, u, 0, k), action(.1, u, 0, 0))
            for u in (0, 1):
                self.assertEqual(action(.1, u, .2, k), action(.1, u, .2, 0))
            root = k * .2
            self.assertAlmostEqual(action(root, .01, .2, k) - action(root, -.01, .2, k), 0)
