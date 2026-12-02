"""Synthetic checks for the profile integration kernel; not a Baker-data run."""
import math
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from recompute_baker_profile import read_grid, integrate_profile


class ProfileMomentTests(unittest.TestCase):
    def test_gaussian_profile_matches_analytic_moments(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "gaussian.dat"
            xs = np.linspace(-5.0, 5.0, 201)
            ys = np.linspace(-5.0, 5.0, 201)
            with path.open("w", encoding="utf-8") as stream:
                for y in ys:
                    for x in xs:
                        field = math.exp(-(x*x + y*y))
                        stream.write(f"{x:.12g} {y:.12g} {field:.15g}\n")
            args = SimpleNamespace(
                input=str(path), delimiter="whitespace", header=False,
                x_col="0", y_col="1", field_col="2",
                slice_col=None, slice_value=None, slice_atol=1e-10,
            )
            gx, gy, field, metadata = read_grid(args)
            measured = integrate_profile(gx, gy, field, 0.0, 0.0, [2.0, 3.0])
            self.assertEqual(metadata["nx"], 201)
            self.assertEqual(metadata["ny"], 201)
            self.assertEqual(len(metadata["sha256"]), 64)
            self.assertAlmostEqual(measured["w2_second_moment"], 1.0, delta=2e-3)
            self.assertAlmostEqual(measured["A_IPR"], 2.0 * math.pi, delta=2e-3)
            self.assertAlmostEqual(measured["sigma_eff_component"], math.pi / 4.0, delta=2e-3)

    def test_missing_grid_cell_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "missing.dat"
            path.write_text("0 0 1\n1 0 1\n0 1 1\n", encoding="utf-8")
            args = SimpleNamespace(
                input=str(path), delimiter="whitespace", header=False,
                x_col="0", y_col="1", field_col="2",
                slice_col=None, slice_value=None, slice_atol=1e-10,
            )
            with self.assertRaisesRegex(ValueError, "complete rectangular grid"):
                read_grid(args)


if __name__ == "__main__":
    unittest.main()
