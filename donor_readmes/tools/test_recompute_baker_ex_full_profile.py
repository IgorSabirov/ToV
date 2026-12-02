"""Synthetic tests only; these are not a run on Baker ancillary data."""
import math
import tempfile
import unittest
from pathlib import Path

import numpy as np

from recompute_baker_ex_full_profile import (
    interpolate_longitudinal_midplane,
    make_even_radial_profile,
    integrate_radial_profile,
    read_baker_table,
    recompute,
    tail_cutoff_sensitivity,
    HBARC_GEV_FM,
)


class BakerExFullProfileTests(unittest.TestCase):
    def test_native_four_column_layout(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "EX_FULL-3d.dat"
            path.write_text(
                "# x_l [fm] x_t [fm] E_x [GeV^2] ERR E_x [GeV^2]\n"
                "0.25 -1 0.5 0.01\n0.25 0 1.0 0.02\n0.25 1 0.5 0.01\n"
                "0.75 -1 0.5 0.01\n0.75 0 1.0 0.02\n0.75 1 0.5 0.01\n",
                encoding="utf-8",
            )
            xl, xt, field, error, meta = read_baker_table(path)
            self.assertEqual(field.shape, (2, 3))
            self.assertEqual(meta["numeric_rows"], 6)
            self.assertEqual(len(meta["sha256"]), 64)
            self.assertTrue(np.all(error >= 0))

    def test_rejects_incomplete_grid(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "bad.dat"
            path.write_text(
                "# x_l [fm] x_t [fm] E_x [GeV^2] ERR E_x [GeV^2]\n"
                "0.25 -1 0.5 0.01\n0.25 0 1.0 0.02\n0.75 1 0.5 0.01\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "incomplete"):
                read_baker_table(path)

    def test_midplane_interpolation_and_half_difference(self):
        xl = np.array([0.38, 0.53])
        field = np.array([[1.0, 2.0], [3.0, 4.0]])
        err = np.full_like(field, 0.1)
        mid, mid_err, info = interpolate_longitudinal_midplane(xl, field, err, 0.455)
        np.testing.assert_allclose(mid, [2.0, 3.0])
        np.testing.assert_allclose(info["bracketing_half_difference_field"], [1.0, 1.0])
        self.assertAlmostEqual(mid_err[0], math.sqrt(0.005))

    def test_transverse_odd_component_is_reported(self):
        xt = np.array([-2.0, -1.0, 0.0, 1.0, 2.0])
        field = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
        err = np.ones(5) * 0.1
        r, even, even_err, odd, diag = make_even_radial_profile(xt, field, err)
        np.testing.assert_allclose(r, [0.0, 1.0, 2.0])
        np.testing.assert_allclose(even, [3.0, 3.0, 3.0])
        np.testing.assert_allclose(odd, [0.0, 1.0, 2.0])
        self.assertAlmostEqual(diag["odd_component_max_abs_GeV2"], 2.0)

    def test_gaussian_radial_profile_analytic_moments(self):
        # E(r)=exp(-r^2): I1=pi, I2=pi/2, Ir2=pi, w^2=1,
        # A_IPR=2*pi and (I2/2)_full = pi/4 in GeV^4 fm^2 units.
        r = np.linspace(0.0, 8.0, 4001)
        e = np.exp(-r**2)
        err = np.zeros_like(r)
        result = integrate_radial_profile(r, e, err)
        self.assertAlmostEqual(result["I1_integral_E_d2x_GeV2_fm2"], math.pi, delta=2e-5)
        self.assertAlmostEqual(result["I2_integral_E2_d2x_GeV4_fm2"], math.pi / 2, delta=2e-5)
        self.assertAlmostEqual(result["w2_second_moment_fm2"], 1.0, delta=3e-5)
        self.assertAlmostEqual(result["A_IPR_fm2"], 2 * math.pi, delta=5e-5)
        self.assertAlmostEqual(
            result["sigma_half_I2_full_E_x_GeV2"],
            (math.pi / 4) / HBARC_GEV_FM**2,
            delta=2e-4,
        )


    def test_tail_scan_reports_undefined_signed_moment(self):
        r = np.array([0.0, 1.0, 2.0])
        e = np.array([0.0, 1.0, -1.0])
        err = np.zeros_like(r)
        result = tail_cutoff_sensitivity(r, e, err, [2.0])
        self.assertEqual(
            result["2"]["status"],
            "undefined_for_signed_profile_at_cutoff",
        )
        self.assertIn("zero", result["2"]["reason"])

    def test_recompute_keeps_full_field_label_and_tail_scan(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "EX_FULL-3d.dat"
            rows = ["# x_l [fm] x_t [fm] E_x [GeV^2] ERR E_x [GeV^2]"]
            for xl in (0.25, 0.75):
                for xt in (-2.0, -1.0, 0.0, 1.0, 2.0):
                    rows.append(f"{xl} {xt} {math.exp(-xt*xt)} 0.01")
            path.write_text("\n".join(rows) + "\n", encoding="utf-8")
            result = recompute(path, 1.0, tail_cutoffs_fm=[1.0, 2.0])
            self.assertIn("full E_x", result["source"]["field_component"])
            self.assertEqual(result["geometry"]["longitudinal_midplane_x_l_fm"], 0.5)
            self.assertIn("1", result["tail_cutoff_sensitivity"])
            self.assertIn("2", result["tail_cutoff_sensitivity"])


if __name__ == "__main__":
    unittest.main()
