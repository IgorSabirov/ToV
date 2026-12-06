import json
from pathlib import Path
import sys
import unittest


ROOT = Path(__file__).resolve().parents[1]
EXPERIMENT = ROOT / "experiments" / "EXP-mfpt-projection-closure"
sys.path.insert(0, str(EXPERIMENT))

from projection_contracts import (  # noqa: E402
    r135_cyclic_word_observables,
    r135_operator_trace_N2121,
)
from r135_add_engine import run_lengths as r135_engine_run_lengths  # noqa: E402


REFERENCE = json.loads(
    (EXPERIMENT / "prior" / "R135_REFERENCE.json").read_text(encoding="utf-8")
)


class R135CyclicCounting(unittest.TestCase):
    def test_r131_24_exact_L2_and_Mplus(self):
        expected = REFERENCE["R131_24"]["rows"]
        for row in expected:
            with self.subTest(word=row["word"]):
                obs = r135_cyclic_word_observables(row["word"])
                self.assertEqual(obs["L0"], 24)
                self.assertEqual(obs["L2"], row["L2"])
                self.assertEqual(obs["M_plus"], row["M_plus"])
                self.assertEqual(obs["M_minus"], row["M_minus"])
                self.assertEqual(
                    [obs[k] for k in ("N12", "N21", "N212", "N121", "N2121", "N1212")],
                    [row["counts"][k] for k in
                     ("N12", "N21", "N212", "N121", "N2121", "N1212")]
                )

    def test_short_pair_fixes_direction_sign_convention(self):
        rows = REFERENCE["short_directional_control"]["rows"]
        values = [r135_cyclic_word_observables(row["word"]) for row in rows]
        self.assertEqual([x["n_right"] for x in values], [1, 0])
        self.assertEqual([x["n_left"] for x in values], [0, 1])
        self.assertEqual([x["M_plus"] for x in values], [1, 1])
        self.assertEqual([x["M_minus"] for x in values], [1, -1])

    def test_four_projector_trace_is_N2121(self):
        for row in REFERENCE["R131_24"]["rows"]:
            with self.subTest(word=row["word"]):
                obs = r135_cyclic_word_observables(row["word"])
                trace = r135_operator_trace_N2121(row["word"])
                self.assertAlmostEqual(trace.real, obs["N2121"], places=12)
                self.assertAlmostEqual(trace.imag, 0.0, places=12)

    def test_pinned_add_engine_reproduces_second_step_L2(self):
        for row in REFERENCE["R131_24"]["rows"]:
            with self.subTest(word=row["word"]):
                observed = r135_engine_run_lengths(
                    row["word"], eps=(1, -1), steps=2
                )
                self.assertEqual(observed, row["lengths"])
                self.assertEqual(observed[2], r135_cyclic_word_observables(row["word"])["L2"])

    def test_pinned_add_engine_reproduces_short_directional_paths(self):
        for row in REFERENCE["short_directional_control"]["rows"]:
            with self.subTest(word=row["word"]):
                observed = r135_engine_run_lengths(
                    row["word"], eps=(1,), steps=4
                )
                self.assertEqual(observed, row["lengths"])

    def test_cyclic_rotation_preserves_all_word_statistics(self):
        for row in REFERENCE["R131_24"]["rows"]:
            word = tuple(map(int, row["word"]))
            original = r135_cyclic_word_observables(word)
            rotated = r135_cyclic_word_observables(word[7:] + word[:7])
            self.assertEqual(original, rotated)

    def test_reversal_preserves_Mplus_and_reverses_Mminus(self):
        for row in REFERENCE["short_directional_control"]["rows"]:
            word = tuple(map(int, row["word"]))
            original = r135_cyclic_word_observables(word)
            reversed_word = r135_cyclic_word_observables(tuple(reversed(word)))
            self.assertEqual(original["M_plus"], reversed_word["M_plus"])
            self.assertEqual(original["M_minus"], -reversed_word["M_minus"])
            self.assertEqual(original["n_right"], reversed_word["n_left"])
            self.assertEqual(original["n_left"], reversed_word["n_right"])

    def test_empty_or_non_ternary_word_is_rejected(self):
        with self.assertRaises(ValueError):
            r135_cyclic_word_observables(())
        with self.assertRaises(ValueError):
            r135_cyclic_word_observables((0, 1, 3))


if __name__ == "__main__":
    unittest.main()
