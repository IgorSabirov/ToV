"""Finite Hubbard control in the full fixed-particle Fock basis, with site-major spin orbitals."""
from itertools import combinations
import numpy as np


def ground_spin(sites, edges):
    configs = [sum(1 << i for i in occupied)
               for occupied in combinations(range(2*sites), sites)]
    index = {state: n for n, state in enumerate(configs)}
    h = np.zeros((len(configs), len(configs)))
    for column, state in enumerate(configs):
        h[column, column] = 4 * sum((state >> (2*s)) & (state >> (2*s+1)) & 1
                                    for s in range(sites))
        for a, b in edges:
            for spin in (0, 1):
                left, right = sorted((2*a+spin, 2*b+spin))
                if ((state >> left) ^ (state >> right)) & 1:
                    middle = state & ((1 << right) - (1 << (left+1)))
                    target = state ^ (1 << left) ^ (1 << right)
                    h[index[target], column] = -(-1)**middle.bit_count()
    # S_z blocks identify each member of the ground multiplet, including multiplicity.
    twom = np.array([2*sum((state >> (2*s)) & 1 for s in range(sites))-sites
                     for state in configs])
    energies = {int(m): np.linalg.eigvalsh(h[np.ix_(twom == m, twom == m)])
                for m in np.unique(twom)}
    ground = min(v[0] for v in energies.values())
    ground_sectors = [m for m, v in energies.items() for e in v if abs(e-ground) < 1e-9]
    return dict(ground_energy=float(ground), ground_twice_sz=ground_sectors,
                spin=max(ground_sectors)/2)
