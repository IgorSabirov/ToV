"""Independent finite-word scope audit for the R135 counting observables.

This supplements (and does not replace) the pinned upstream R135 verify.py.
It recomputes the count identities and the selected structural/null controls
from the pinned ToV-side R135_REFERENCE.json.
"""
from __future__ import annotations

import json
from collections import Counter
from itertools import product
from pathlib import Path

import numpy as np


def window_counts(word, offsets):
    """Directed cyclic windows; every start is counted, overlaps retained."""
    w = tuple(int(x) for x in word)
    if not w:
        raise ValueError("cyclic word must be non-empty")
    return Counter(
        tuple(w[(i + d) % len(w)] for d in offsets)
        for i in range(len(w))
    )


def consecutive_counts(word, width):
    if width < 1:
        raise ValueError("width must be positive")
    return window_counts(word, tuple(range(width)))


def word_observables(word):
    w = tuple(int(x) for x in word)
    if not w or any(x not in (0, 1, 2) for x in w):
        raise ValueError("R135 word must be non-empty over {0,1,2}")
    pairs = consecutive_counts(w, 2)
    triples = consecutive_counts(w, 3)
    four = consecutive_counts(w, 4)

    n_right = sum(
        four[(a, (a + 1) % 3, a, (a + 1) % 3)]
        for a in range(3)
    )
    n_left = sum(
        four[((a + 1) % 3, a, (a + 1) % 3, a)]
        for a in range(3)
    )
    n2121 = four[(2, 1, 2, 1)]
    n1212 = four[(1, 2, 1, 2)]
    n12, n21 = pairs[(1, 2)], pairs[(2, 1)]
    n212, n121 = triples[(2, 1, 2)], triples[(1, 2, 1)]
    l0 = len(w)
    l2 = l0 - 2*n12 + n21 + n212 + n121 - n2121
    return {
        "L0": l0,
        "N12": n12,
        "N21": n21,
        "N212": n212,
        "N121": n121,
        "N2121": n2121,
        "N1212": n1212,
        "n_right": n_right,
        "n_left": n_left,
        "M_plus": n_right + n_left,
        "M_minus": n_right - n_left,
        "L2": l2,
    }


def graph_invariants(word):
    """Evaluate the matrix-trace J_w and occupation-only I_w."""
    w = tuple(int(x) for x in word)
    n = len(w)
    omega = np.exp(2j * np.pi / 3)
    A = np.diag(omega ** np.asarray(w))
    S = np.roll(np.eye(n), 1, axis=0)
    Jw = np.trace(A @ S @ np.linalg.inv(A) @ np.linalg.inv(S)).imag / n
    ell = np.trace(A) / n
    Iw = (ell ** 3).imag
    return {"J_w": float(Jw), "I_w": float(Iw),
            "mean_trace": [float(ell.real), float(ell.imag)]}


def four_positive_shift_trace(word):
    """Trace with four forward shifts and no S^-3 closing factor."""
    w = tuple(int(x) for x in word)
    n = len(w)
    S = np.roll(np.eye(n), 1, axis=0)
    P1 = np.diag(np.asarray(w) == 1).astype(complex)
    P2 = np.diag(np.asarray(w) == 2).astype(complex)
    return np.trace(P1 @ S @ P2 @ S @ P1 @ S @ P2 @ S)


def _all_equal_displacements(a, b, n, width):
    offsets = product(range(n), repeat=width - 1)
    equal = 0
    total = n ** (width - 1)
    for ds in offsets:
        pattern = (0,) + tuple(ds)
        if window_counts(a, pattern) == window_counts(b, pattern):
            equal += 1
    return {"equal": equal, "total": total, "all_equal": equal == total}


def run_audit(reference_path):
    """Return deterministic supplemental audit values for the pinned R135 witnesses."""
    ref = json.loads(Path(reference_path).read_text(encoding="utf-8"))
    short_rows = ref["short_directional_control"]["rows"]
    long_rows = ref["R131_24"]["rows"]
    short = [tuple(map(int, row["word"])) for row in short_rows]
    long = [tuple(map(int, row["word"])) for row in long_rows]

    short_obs = [word_observables(w) for w in short]
    long_obs = [word_observables(w) for w in long]
    short_n = len(short[0])
    long_n = len(long[0])

    short_triples = _all_equal_displacements(short[0], short[1], short_n, 3)
    long_triples = _all_equal_displacements(long[0], long[1], long_n, 3)
    long_four = _all_equal_displacements(long[0], long[1], long_n, 4)
    contiguous = {
        str(k): consecutive_counts(long[0], k) == consecutive_counts(long[1], k)
        for k in (1, 2, 3, 4)
    }

    relabelled = []
    for shift in range(3):
        relabelled_word = tuple((x + shift) % 3 for x in long[0])
        m = word_observables(relabelled_word)
        relabelled.append([m["M_plus"], m["M_minus"]])

    binary = tuple(map(int, "11212122"))
    binary_obs = word_observables(binary)
    binary_reduction = {
        "M_plus_equals_N1212_plus_N2121": (
            binary_obs["M_plus"] == binary_obs["N1212"] + binary_obs["N2121"]
        ),
        "M_minus_equals_N1212_minus_N2121": (
            binary_obs["M_minus"] == binary_obs["N1212"] - binary_obs["N2121"]
        ),
    }

    period_two_counter = tuple(map(int, "012012"))
    period_two_obs = word_observables(period_two_counter)
    period_two_graph = graph_invariants(period_two_counter)

    long_graph = [graph_invariants(w) for w in long]
    reversal = tuple(reversed(short[0]))
    short_reflection_rotation = any(
        tuple(reversal[i:] + reversal[:i]) == short[1]
        for i in range(short_n)
    )

    positive_shift = {
        "L4_word_2121": float(four_positive_shift_trace(tuple(map(int, "2121"))).real),
        "L8_word_21210000": float(four_positive_shift_trace(tuple(map(int, "21210000"))).real),
        "L24_first_witness": float(four_positive_shift_trace(long[0]).real),
    }

    return {
        "audit": "R135_COUNTING_SCOPE_AND_STRUCTURAL_NULLS",
        "source": ref["upstream"],
        "long_pair": {
            "words": ["".join(map(str, w)) for w in long],
            "observables": long_obs,
            "displaced_three_point": long_triples,
            "displaced_four_point": long_four,
            "contiguous_kgram_equality": contiguous,
            "graph_invariants": long_graph,
        },
        "short_pair": {
            "words": ["".join(map(str, w)) for w in short],
            "observables": short_obs,
            "displaced_three_point": short_triples,
            "N011_offsets_013": [
                window_counts(w, (0, 1, 3))[(0, 1, 1)] for w in short
            ],
            "reflection_plus_cyclic_rotation": short_reflection_rotation,
        },
        "binary_Mminus_counterexample": {
            "word": "11212122",
            "observables": binary_obs,
            "binary_reduction_identities": binary_reduction,
        },
        "Mplus_period_two_scope_control": {
            "word": "012012",
            "observables": period_two_obs,
            "graph_invariants": period_two_graph,
        },
        "cyclic_relabel_M_controls": {
            "relabelled_Mplus_Mminus": relabelled,
            "all_three_relabels_equal": all(x == relabelled[0] for x in relabelled),
        },
        "four_forward_shift_trace_without_closure": positive_shift,
        "scope_notes": [
            "M_plus counts only the cyclic orbit of period-two motifs ab ab with b=a+/-1 mod 3; it is not a count of arbitrary alternation.",
            "On a binary {1,2} word M_minus need not vanish; the value zero on both R131_24 witnesses is witness-specific.",
            "L2 is the stated two-step length functional on the declared raw-word domain, not another local counter and not a recurrence on arbitrary later states.",
            "J_w and I_w are structurally blind on the R131_24 pair for different reasons: the absent third label forces J_w=0, while equal occupations fix I_w.",
            "Four forward shifts have net displacement +4; their trace is structurally zero when 4 is not divisible by L, but this is not an unconditional identity.",
            "The audit checks selected finite witnesses and does not rerun the upstream 9840-word R135 sweep or perform a physical SU(3) ensemble measurement."
        ],
    }


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--reference", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(run_audit(args.reference), indent=2, ensure_ascii=False, sort_keys=True))
