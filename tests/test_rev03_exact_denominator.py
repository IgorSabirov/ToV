"""Regression tests for ToV#122 REV-03."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "research" / "TV122"))
from rev03_exact_denominator import (
    exact_trajectory, multiplicative_order, recover_from_period,
    reconstruct_numerator, residue_only_digit_cycle, run_exhaustive, verify_case,
)


class REV03Tests(unittest.TestCase):
    def test_exact_denominator_and_orientation(self):
        r = verify_case(2, 21, 5)
        self.assertEqual((r["preperiod"], r["period"]), (1, 6))
        self.assertEqual(r["period_digits"], [2, 0, 3, 2, 4, 1])
        self.assertEqual((r["S_low_order_first"], r["p_power_minus_1"], r["gcd"]), (5952, 15624, 744))
        self.assertEqual((r["recovered_q"], r["A_j"]), (21, -8))

    def test_preperiod_p2_q3(self):
        r = verify_case(1, 3, 2)
        self.assertEqual((r["preperiod"], r["period"]), (1, 2))
        self.assertEqual(r["states_unique"], [1, -1, -2])
        self.assertEqual(r["digits_unique"], [1, 1, 0])

    def test_period_does_not_encode_valuation(self):
        rs = [verify_case(a, 5, 2) for a in (1, 2, 4)]
        self.assertEqual([r["preperiod"] for r in rs], [1, 2, 3])
        self.assertEqual([r["period_digits"] for r in rs], [[0, 1, 1, 0]]*3)

    def test_residue_cycle_not_exact_digit_stream(self):
        exact = verify_case(1, 3, 2)
        residue = residue_only_digit_cycle(1, 3, 2)
        self.assertEqual((residue["preperiod"], residue["period"]), (0, 2))
        self.assertNotEqual(exact["digits_unique"][:2], residue["digits_unique"])

    def test_reverse_order_false_control(self):
        D = [2, 0, 3, 2, 4, 1]
        good, bad = recover_from_period(D, 5), recover_from_period(list(reversed(D)), 5)
        self.assertEqual((good["S"], good["q"]), (5952, 21))
        self.assertEqual((bad["S"], bad["q"]), (6696, 7))

    def test_corrected_invariant_bound(self):
        p, q, A, d = 5, 21, -16, 4
        x = A-q*d
        self.assertEqual(x, -100)
        self.assertLess(x, -q*(p-1))
        self.assertGreater(x, -p*q)
        self.assertTrue(-q < x//p < 0)

    def test_numerator_requires_valuation(self):
        r = verify_case(2, 21, 5)
        z = reconstruct_numerator(5, 21, r["A_j"], 0)
        self.assertEqual((z["A_v"], z["d_v"], z["a"]), (2, 2, 2))
        self.assertEqual((2-21*2)//5, -8)

    def test_exact_period_minimality(self):
        tr = exact_trajectory(2, 21, 5)
        self.assertEqual(multiplicative_order(5, 21), 6)
        self.assertEqual(tr["period"], 6)
        self.assertEqual(tr["states"][tr["preperiod"]], -8)

    def test_full_exhaustive_regression(self):
        r = run_exhaustive()
        self.assertEqual(r["case_count"], 259736)
        self.assertEqual(r["counts_by_p"], {
            "2":12632,"3":14213,"5":15791,"7":16659,"11":17503,
            "13":17571,"17":17999,"19":17979,"23":18319,"29":18407,
            "31":18363,"37":18591,"41":18543,"43":18603,"47":18563})
        self.assertEqual(r["max_preperiod"]["value"], 8)
        self.assertEqual(r["max_period"]["value"], 240)


if __name__ == "__main__":
    unittest.main()
