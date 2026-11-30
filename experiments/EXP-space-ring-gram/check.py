"""Test Euclidean tetrahedron reconstruction from four intrinsic cycle distances."""
import argparse
from collections import Counter
from itertools import combinations
import json
from math import comb

import numpy as np


def twice_gram_from_cycle(n, vertices):
    x = np.asarray(vertices)
    delta = np.abs(x[:, None] - x)
    squared = np.minimum(delta, n - delta) ** 2
    return squared[0, 1:, None] + squared[0, None, 1:] - squared[1:, 1:]


def exact_inertia(h):
    """Use signs of principal minors for our 3x3 integer matrices with positive diagonal."""
    a, b, c = map(int, h[0])
    _, d, e = map(int, h[1])
    f = int(h[2, 2])
    minors = (a*d-b*b, a*f-c*c, d*f-e*e)
    if min(a, d, f) <= 0 or min(minors) < 0:
        raise ValueError("Invalid face distances or repeated vertices")
    det = a*d*f + 2*b*c*e - a*e*e - d*c*c - f*b*b
    if det < 0:
        return (2, 1, 0)
    if det > 0:
        return (3, 0, 0)
    return (2, 0, 1) if max(minors) > 0 else (1, 0, 2)


def run(max_n):
    counts = Counter()
    matches_spectrum = True
    for n in range(4, max_n + 1):
        matrices = np.stack([twice_gram_from_cycle(n, v) for v in combinations(range(n), 4)])
        exact = [exact_inertia(h) for h in matrices]
        values = np.linalg.eigvalsh(matrices / 2.)
        measured = np.stack([(values > 1e-8).sum(1), (values < -1e-8).sum(1),
                             (np.abs(values) <= 1e-8).sum(1)], axis=1)
        matches_spectrum &= np.array_equal(exact, measured)
        counts.update(exact)
    regular = np.eye(3, dtype=int) + np.ones((3, 3), dtype=int)
    checks = {
        "all_unordered_quadruples": sum(counts.values()) == comb(max_n + 1, 5),
        "no_positive_definite_cycle_tetrahedron": counts[(3, 0, 0)] == 0,
        "exact_matches_eigensolver": bool(matches_spectrum),
        "regular_unit_tetrahedron_positive": exact_inertia(regular) == (3, 0, 0),
    }
    return {"max_ring": max_n, "quadruples": sum(counts.values()),
            "inertia_positive_negative_zero": {str(k): v for k, v in sorted(counts.items())},
            "assertions": checks, "dependencies": {"numpy": np.__version__}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=["fast", "deep"], default="fast")
    args = parser.parse_args()
    result = run(8 if args.profile == "fast" else 16)
    print(json.dumps(result, indent=2))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
