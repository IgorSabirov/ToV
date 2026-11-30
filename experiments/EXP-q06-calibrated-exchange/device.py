"""Four qubits with a fixed two-site Hamiltonian. This module takes no exchange forecast."""
import math
from functools import lru_cache

LAWS = {"uniform_0": (0, 0, 0, 0), "uniform_2": (2, 2, 2, 2),
        "uniform_1": (1, 1, 1, 1), "bond_12": (2, 0, 2, 2)}


@lru_cache(maxsize=None)
def gate(coupling):
    # Basis |00>, |10>, |01>, |11>; columns computed by the exponential series.
    matrix = [[0j]*4 for _ in range(4)]
    for col in range(4):
        term = [complex(i == col) for i in range(4)]
        total = term.copy()
        for order in range(1, 65):
            a, b, c, d = term
            h_term = (0, c-b, b-c, (coupling-2)*d)
            term = [(-0.5j*math.pi/order)*v for v in h_term]
            total = [v+w for v, w in zip(total, term)]
            if max(map(abs, term)) < 1e-17:
                break
        for row, val in enumerate(total):
            matrix[row][col] = val
    return matrix


def sweep(sites, gates, start):
    for j in range(start, start+3):
        left, right = 1 << (j%4), 1 << ((j+1)%4)
        matrix = gates[j%4]
        for mask in range(16):
            if mask & (left | right):
                continue
            indices = (mask, mask|left, mask|right, mask|left|right)
            before = [sites[i] for i in indices]
            for i, row in zip(indices, matrix):
                sites[i] = sum(x*y for x, y in zip(row, before))


def prepare(entries):
    return [entries.get(i, 0j) for i in range(16)]


VAC = prepare({0: 1})
SITE0 = prepare({1: 1})
SITE2 = prepare({4: 1})
PAIR = prepare({5: 1})
X = prepare({1: math.sqrt(0.5), 4: math.sqrt(0.5)})
Y = prepare({1: math.sqrt(0.5), 4: 1j*math.sqrt(0.5)})


def read(ket, repeats, phases, couplings, start):
    reference, at0, at2 = phases
    wave = ket.copy()
    gates = [gate(value) for value in couplings]
    for _ in range(repeats):
        sweep(wave, gates, start)
        sweep(wave, gates, start)
        for mask in range(16):
            if mask & 1:
                wave[mask] *= at0
            if mask & 4:
                wave[mask] *= at2
    assert abs(sum(abs(a)**2 for a in wave)-1) < 1e-12
    return [sum(abs(r + shift*reference*w)**2 for r, w in zip(ket, wave))/4
            for shift in (1, -1j)]
