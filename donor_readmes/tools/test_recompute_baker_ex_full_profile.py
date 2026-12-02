"""Synthetic tests, plus one audit of the committed EX_FULL-3d.dat. Not a ToV run."""
import json
import hashlib
import math
import tempfile
import unittest
from pathlib import Path

import numpy as np

from analyze_baker_integrated_grace import summarize
from integrate_baker_scaling_midplane import compare_scaling_directory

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

    def test_committed_table_audit_does_not_reproduce_published_rows(self):
        dat = Path(__file__).resolve().parents[1] / "ancillary/arxiv-2409.20168v1/EX_FULL-3d.dat"
        audit_path = dat.with_name("EX_FULL-3d.AUDIT.json")
        result = recompute(dat, 0.91218)
        obs = result["observables_full_E_x"]
        sqrt_sigma = math.sqrt(obs["sigma_half_I2_full_E_x_GeV2"])
        w = obs["w_second_moment_fm"]
        self.assertEqual(result["source"]["sha256"], "9a9951ddfee7cfd921f8b51a628698d0fa63163377cd8587b031aae2ab0ed87f")
        self.assertEqual(result["source"]["source_bytes"], 20504)
        self.assertEqual(result["transverse_symmetry_diagnostic"]["odd_component_max_abs_GeV2"], 0.0)
        audit = json.loads(audit_path.read_text(encoding="utf-8"))
        published = audit["closures"]["published_table_comparison"]
        self.assertEqual(published["status"], "CLOSED_NOT_REPRODUCED")
        self.assertEqual(audit["closures"]["full_covariance_model"]["status"], "CLOSED_NOT_AVAILABLE")
        self.assertEqual(audit["closures"]["tail_extrapolation"]["status"], "CLOSED_REFUSED")
        self.assertTrue(audit["not_a_tov_scientific_run"])
        stored = published["computed_cylindrical_midplane_full_E_x"]
        self.assertAlmostEqual(sqrt_sigma, stored["sqrt_half_I2_GeV"], delta=1e-12)
        self.assertAlmostEqual(w, stored["w_fm"], delta=1e-12)
        full = published["paper_full_field"]
        self.assertGreater(abs(sqrt_sigma - full["sqrt_sigma_eff_GeV"]), full["sqrt_sigma_eff_uncertainty_GeV"])
        self.assertGreater(abs(w - full["w_fm"]), full["w_uncertainty_fm"])
        self.assertEqual(published["np_row_comparison"]["status"], "AUTHOR_INTEGRATED_ROW_VERIFIED; RAW_PROFILE_NOT_COMPARABLE")
        self.assertEqual(published["author_grace_integrals"]["status"], "AUTHOR_OUTPUTS_VERIFIED_FROM_COMMITTED_GRACE_FILES")
        self.assertEqual(set(published["outside_quoted_uncertainty"]), {"full_sqrt_sigma", "full_w"})
        self.assertTrue(all(published["outside_quoted_uncertainty"].values()))

    def test_width_dip_is_in_the_author_grace_file(self):
        anc = Path(__file__).resolve().parents[1] / "ancillary/arxiv-2409.20168v1"
        width = (anc / "width_from_integral.agr").read_text(encoding="latin-1")
        sigma = (anc / "sqrtstring_from_integral.agr").read_text(encoding="latin-1")
        full_w = _grace_set(width, "G0.S2")
        np_w = _grace_set(width, "G0.S0")
        full_s = _grace_set(sigma, "G0.S2")
        np_s = _grace_set(sigma, "G0.S0")
        self.assertEqual(hashlib.sha256((anc / "width_from_integral.agr").read_bytes()).hexdigest(), "eb6cde15b32f2454c8a7dafdfd6f7f2cc9613c6fe81d3c51a1bab2cf7414ffc3")
        self.assertEqual(hashlib.sha256((anc / "sqrtstring_from_integral.agr").read_bytes()).hexdigest(), "b9c775a7b754e7ff1d0ba8aeaebfea22a923a61304ad3f861e900ab4c2dd8ee6")
        self.assertIn("INTEGRALS_EVALUATION-ExFULL/width_from_integral.dat", width)
        self.assertIn("s2 symbol color 2", width)
        self.assertIn("s0 symbol color 4", width)
        row = full_w[0.912182]
        self.assertAlmostEqual(row[0], 0.158464, delta=1e-9)
        self.assertAlmostEqual(row[1], 0.05371, delta=1e-9)
        self.assertAlmostEqual(np_w[0.912182][0], 0.564672, delta=1e-9)
        self.assertAlmostEqual(full_s[0.912182][0], 0.464997, delta=1e-9)
        self.assertAlmostEqual(full_s[0.912182][1], 0.000124, delta=1e-9)
        self.assertAlmostEqual(np_s[0.912182][0], 0.354552, delta=1e-9)
        self.assertAlmostEqual(np_s[0.912182][1], 0.000319, delta=1e-9)
        # Table rounding 0.16(5) and 0.46500(12), not a one-digit PDF slip.
        self.assertEqual(round(row[0], 2), 0.16)
        self.assertEqual(round(row[1], 2), 0.05)
        self.assertEqual(round(full_s[0.912182][0], 5), 0.46500)
        # Only full-field width whose whole one-sigma interval is below 0.30 fm.
        lows = [v + e for v, e in full_w.values() if v + e < 0.30]
        self.assertEqual(lows, [row[0] + row[1]])

    def test_integrated_grace_series_diagnostics(self):
        anc = Path(__file__).resolve().parents[1] / "ancillary/arxiv-2409.20168v1"
        result = summarize(anc)
        full = result["full_width"]
        self.assertEqual(full["all_20"]["n"], 20)
        self.assertAlmostEqual(full["all_20"]["weighted_mean_fm"], 0.43442010086855637, places=12)
        self.assertAlmostEqual(full["leave_target_out_19"]["weighted_mean_fm"], 0.4452976868621384, places=12)
        self.assertAlmostEqual(full["median_all_20_fm"], 0.4553045, places=12)
        self.assertAlmostEqual(full["median_without_target_19_fm"], 0.459008, places=12)
        self.assertAlmostEqual(full["target_vs_leave_one_out_pull_if_independent"], -5.2381740557204814, places=10)
        self.assertAlmostEqual(full["target_inverse_variance_weight_fraction"], 0.037922972411570874, places=12)
        self.assertEqual(result["np_width"]["all_17"]["n"], 17)
        pair = result["full_vs_np_at_target"]
        self.assertAlmostEqual(pair["independent_error_diagnostic"]["z_if_independent"], 2.6455260759935793, places=10)
        self.assertAlmostEqual(pair["bonferroni_p_if_marginal_p_valid"], 0.1386588005168253, places=10)
        sigma = result["sqrt_sigma_eff_neighbor_diagnostic"]
        self.assertAlmostEqual(sigma["next"]["error_GeV"], 0.000957, places=12)
        scale = result["fixed_flux_self_similar_check"]
        self.assertAlmostEqual(scale["squared_width_ratio_previous_over_target"], 4.106208735142711, places=10)
        self.assertAlmostEqual(scale["sigma_eff_ratio_target_over_previous"], 1.0556574579454463, places=10)

    def test_scaling_midplane_reproduces_published_sigma(self):
        anc = Path(__file__).resolve().parents[1] / "ancillary/arxiv-2409.20168v1"
        report = compare_scaling_directory(anc)
        full = report["fields"]["full"]["sets"]["G0.S0"]
        nonperturbative = report["fields"]["np"]["sets"]["G0.S0"]
        self.assertAlmostEqual(full["integrated"]["sqrt_sigma_eff_GeV"], 0.464997, delta=2e-5)
        self.assertLess(abs(full["sqrt_sigma_pull_if_independent"]), 0.05)
        self.assertGreater(abs(full["integrated"]["w_fm"] - full["published_w_fm"]), 0.05)
        self.assertLess(abs(full["w_pull_if_independent"]), 1.05)
        published_lo = full["published_w_fm"] - full["published_w_error_fm"]
        published_hi = full["published_w_fm"] + full["published_w_error_fm"]
        reconstructed_lo = full["integrated"]["w_fm"] - full["integrated"]["w_diagonal_error_fm"]
        reconstructed_hi = full["integrated"]["w_fm"] + full["integrated"]["w_diagonal_error_fm"]
        self.assertLess(reconstructed_lo, published_hi)
        self.assertGreater(reconstructed_hi, published_lo)
        self.assertAlmostEqual(nonperturbative["integrated"]["sqrt_sigma_eff_GeV"], 0.354552, delta=1e-6)
        self.assertLess(abs(nonperturbative["w_pull_if_independent"]), 0.1)
        for kind in ("full", "np"):
            for row in report["fields"][kind]["sets"].values():
                self.assertLess(abs(row["sqrt_sigma_pull_if_independent"]), 0.5)
                self.assertLess(abs(row["w_pull_if_independent"]), 1.05)
                self.assertEqual(row["integrated"]["odd_component_max_abs_GeV2"], 0.0)
        self.assertLess(
            report["ex_full_3d_versus_scaling_midplane"]["max_abs_relative_residual"],
            0.002,
        )


def _grace_set(text, target):
    rows = {}
    capture = False
    for line in text.splitlines():
        if line.startswith("@target"):
            capture = line.split()[-1] == target
            continue
        if not capture:
            continue
        if line.strip() == "&":
            break
        parts = line.split()
        if len(parts) == 3:
            x, y, dy = map(float, parts)
            rows[round(x, 6)] = (y, dy)
    if not rows:
        raise AssertionError(f"no Grace rows for {target}")
    return rows


if __name__ == "__main__":
    unittest.main()
