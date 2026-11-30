"""Reproduce named-ring, distance and neighbourhood controls for Q-03."""
import argparse
from collections import Counter
from itertools import product
import json
from pathlib import Path
import runpy

import numpy as np
import scipy
from scipy.optimize import linprog


ROOT = Path(__file__).resolve().parents[2]
REFERENCE = ROOT / "experiments/EXP-r130-crosscheck/r130_reference.py"
WORDS = ("111111221212222222112121", "111112111121222221222212")


def named_orbits():
    ref = runpy.run_path(str(REFERENCE))
    lengths = {}
    reversible = True
    growing_words = []
    for word in ("12-mask", "1200", "1020", *WORDS):
        growing = word == "12-mask"
        labels = (12,) if growing else tuple(map(int, word))
        state = ref["named"](labels)
        history = [len(state)]
        for _ in range(6 if growing else 2):
            successor = ref["forward"](state, (1, -1))
            reversible &= ref["equal"](ref["backward"](successor, (1, -1)), state)
            state = successor
            history.append(len(state))
            if growing:
                growing_words.append(ref["cyclic"](ref["word"](state)))
        lengths[word] = history
    growth_ok = all(w == (0,) * n + (12,) for n, w in enumerate(growing_words, 1))
    return lengths, reversible, growth_ok


def higher_order_counts():
    n = len(WORDS[0])
    unequal = 0
    for d, e in product(range(n), repeat=2):
        counts = [
            Counter((w[i], w[(i+d) % n], w[(i+e) % n]) for i in range(n))
            for w in WORDS
        ]
        unequal += sum(counts[0][key] != counts[1][key]
                       for key in product("12", repeat=3))
    motifs = [sum((w+w)[i:i+4] == "2121" for i in range(n)) for w in WORDS]
    return {"tested_counts": n*n*8, "unequal": unequal, "motif_2121": motifs}


def cycle_distances(sizes):
    """Maximize f(j)-f(0) over the commutator unit ball of the cited triple."""
    pairs = 0
    largest_error = 0.0
    for n in sizes:
        inc = np.roll(np.eye(n), -1, axis=0) - np.eye(n)
        for j in range(1, n):
            obj = np.zeros(n)
            obj[0], obj[j] = 1, -1
            fit = linprog(obj, A_ub=np.vstack((inc, -inc)), b_ub=np.ones(2*n),
                          bounds=[(0, 0)] + [(None, None)]*(n-1), method="highs")
            if not fit.success:
                raise RuntimeError(f"distance LP failed for {n=}, {j=}: {fit.message}")
            largest_error = max(largest_error, abs(-fit.fun - min(j, n-j)))
            pairs += 1
    return {"sizes": sizes, "pairs_from_origin": pairs, "maximum_error": largest_error}


def ball_sizes(origin, neighbours, radius):
    seen = {origin}
    frontier = {origin}
    sizes = [1]
    for _ in range(radius):
        frontier = {q for p in frontier for q in neighbours(p)} - seen
        seen.update(frontier)
        sizes.append(len(seen))
    return sizes


def networks(radius):
    side = 21
    n = side**3

    def cube_neighbours(p):
        for axis, shift in product(range(3), (-1, 1)):
            point = list(p)
            point[axis] = (point[axis] + shift) % side
            yield tuple(point)

    def cycle_neighbours(i):
        return ((i+step) % n for step in (-3, -2, -1, 1, 2, 3))

    def ladder_neighbours(vertex):
        i, row = vertex
        return (((i-1) % n, row), ((i+1) % n, row), (i, 1-row))

    return {
        "cycle_order": n, "torus_side": side, "ladder_longitudinal_size": n,
        "cycle": ball_sizes(0, cycle_neighbours, radius),
        "torus": ball_sizes((0, 0, 0), cube_neighbours, radius),
        "ladder": ball_sizes((0, 0), ladder_neighbours, radius),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=("fast", "deep"), required=True)
    profile = parser.parse_args().profile
    lengths, reversible, growth_ok = named_orbits()
    counts = higher_order_counts()
    metric = cycle_distances([3, 4, 8, 17, 24] if profile == "deep" else [3, 4, 8])
    balls = networks(8 if profile == "deep" else 4)
    radius = range(len(balls["cycle"]))
    assertions = {
        "named_inverse": reversible,
        "one_new_empty_site": growth_ok and lengths["12-mask"] == list(range(1, 8)),
        "separation_matters": lengths["1200"] == [4, 3, 2] and lengths["1020"] == [4, 4, 4],
        "equal_triples_different_future": counts["unequal"] == 0 and counts["motif_2121"] == [2, 1]
            and [lengths[w] for w in WORDS] == [[24, 19, 23], [24, 19, 24]],
        "metric_agrees": metric["maximum_error"] < 1e-10,
        "longitudinal_cycle_growth": balls["cycle"] == [6*r+1 for r in radius],
        "cubic_ball_growth": balls["torus"] == [(4*r**3+6*r*r+8*r+3)//3 for r in radius],
        "finite_width_growth": balls["ladder"] == [1] + [4*r for r in list(radius)[1:]],
    }
    print(json.dumps({"profile": profile, "named_lengths": lengths, "counts": counts,
                      "cycle_distances": metric, "ball_sizes": balls, "assertions": assertions,
                      "dependencies": {"numpy": np.__version__, "scipy": scipy.__version__}},
                     indent=2, sort_keys=True))
    return all(assertions.values())


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
