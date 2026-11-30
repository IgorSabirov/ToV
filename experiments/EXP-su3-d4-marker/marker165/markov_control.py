"""Ancillary exact control on a stationary three-colour Markov chain."""
from fractions import Fraction
from itertools import product
from math import prod
import json

from graph_test import ROOT, k4


def run():
    result = {}
    for p in (Fraction(1, 3), Fraction(2, 3)):
        probabilities = {
            word: Fraction(1, 3) * prod(p if a == b else (1-p)/2 for a, b in zip(word, word[1:]))
            for word in product(range(3), repeat=4)
        }
        assert sum(probabilities.values()) == 1
        result[str(p)] = {"H6": str(p**5), "K4": str(k4(probabilities))}
    return result


if __name__ == "__main__":
    (ROOT / "markov_results.json").write_text(json.dumps(run(), indent=2) + "\n")
