"""Measure named arcs and scalar levels on the same frozen R130 snapshots."""
import argparse
from collections import deque
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import runpy

import numpy as np
import scipy
from scipy.linalg import eigh


ROOT = Path(__file__).resolve().parents[2]
R130 = runpy.run_path(str(ROOT/'experiments/EXP-r130-crosscheck/r130_reference.py'))
Q03 = runpy.run_path(str(ROOT/'experiments/EXP-q03-marked-circle/check.py'))
ARCHIVE = ROOT/'results/RUN-20261130-84de9057405f/stdout.txt'
EPS = (1, -1)
U, H = 2, 0.5
CONTACTS = (1, 2)


def prepare(n, placement=None):
    words = [0] * n
    # b1 and b2 are read by material ancestry, including when other b1 bits exist.
    words[0], words[n//3] = 2, 8
    if placement:
        if n % 6:
            raise ValueError('Split experiment requires a multiple of six')
        start = 1 if placement == 'inside' else n//2 + 1
        for j in range(n//6):
            words[start + 2*j] = 3
    state = R130['named'](words)
    return state, (state[0][0], state[n//3][0])


def step(state, markers):
    intermediate = R130['interact'](state, EPS)
    next_site = dict(zip([v for v, _ in intermediate],
                         [v for v, _ in intermediate[1:] + intermediate[:1]], strict=True))
    carried = tuple(R130['join'](R130['right'](v), R130['left'](next_site[v])) for v in markers)
    final = R130['forward'](state, EPS)
    intermediate_bits, final_bits = dict(intermediate), dict(final)
    for v, w, bit in zip(markers, carried, (2, 8), strict=True):
        if not (intermediate_bits[v] & bit and final_bits[w] & bit):
            raise ValueError('Lost a named b half-port')
    if not R130['equal'](state, R130['backward'](final, EPS)):
        raise ValueError('Named inverse failed')
    return final, carried


def walk(neighbours, start, stop):
    current = start
    for count in range(1, len(neighbours)+1):
        current = neighbours[current]
        if current == stop:
            return count
    raise ValueError('Unreachable named target')


def read_arcs(state, markers):
    # No contact, spectral data, lengths convention or prescribed output arc as inputs.
    vertices = [v for v, _ in state]
    fwd = dict(zip(vertices, vertices[1:] + vertices[:1], strict=True))
    back = {v: k for k, v in fwd.items()}
    p, b = markers
    forward, backward = walk(fwd, p, b), walk(back, p, b)
    lap = walk(fwd, p, p)
    # A shortest path and a dual Lipschitz witness for the unit-edge R132 metric.
    distance = {b: 0}
    queue = deque([b])
    while queue:
        v = queue.popleft()
        for w in (fwd[v], back[v]):
            if w not in distance:
                distance[w] = distance[v]+1
                queue.append(w)
    if (distance[p] != min(forward, backward) or forward+backward != lap
            or max(abs(distance[v]-distance[fwd[v]]) for v in vertices) != 1):
        raise ValueError('Arc count or Lipschitz certificate failed')
    return dict(forward=forward, backward=backward, lap=lap, shortest=distance[p],
                fraction=str(Fraction(distance[p], lap)))


def read_spectrum(state, port, edge_unit, g):
    # Build on the named cycle directly. The readout has no second marker or arc data.
    index = {v: j for j, (v, _) in enumerate(state)}
    n = len(index)
    mark = index[port]
    matrix = np.zeros((n+1, n+1))
    hopping = edge_unit**-2
    for j in range(n):
        k = (j+1) % n
        matrix[j, j] = 2*hopping
        matrix[j, k] = matrix[k, j] = hopping if k == mark else -hopping
    matrix[mark, mark] -= g/edge_unit
    matrix[-1, -1] = -U
    matrix[mark, -1] = matrix[-1, mark] = H/edge_unit**0.5
    energies, vectors = eigh(matrix, subset_by_index=(0, 6))
    weight = vectors[mark]**2 + vectors[-1]**2
    nodes = weight < 1e-12
    if nodes.sum() != 3 or weight[~nodes].min() <= 1e-6:
        raise ValueError('Unresolved active or nodal level')
    return float(Q03['gap_ratio'](energies[~nodes], energies[nodes]))


def snapshot(state, markers, edge_unit):
    j = next(i for i, pair in enumerate(state) if pair[0] == markers[0])
    raw = json.dumps([state[j:] + state[:j], markers], separators=(',', ':')).encode()
    return dict(state_and_markers_sha256=hashlib.sha256(raw).hexdigest(),
                geometry=read_arcs(state, markers),
                ratios=[read_spectrum(state, markers[0], edge_unit, g) for g in CONTACTS])


def continuum_ratios(length):
    # Change variable x=L*y and multiply the whole Hamiltonian by L².
    limits = []
    for g in CONTACTS:
        active, nodes = Q03['continuum'](U*length**2, g*length, H*length**1.5)
        limits.append(Q03['gap_ratio'](active, nodes))
    return limits


def experiment(profile):
    archive = json.loads(ARCHIVE.read_bytes())
    sizes = [24, 48] if profile == 'fast' else archive['regular_sizes']+archive['independent_sizes']
    dynamical_sizes = [n for n in sizes if n % 6 == 0]
    original, trajectories = [], []
    max_archive_error = 0.0
    for n in sizes:
        state, marks = prepare(n)
        joint = snapshot(state, marks, 1/n)
        for preparation, ratio in zip(archive['preparations'], joint['ratios'], strict=True):
            old = next(v for v in preparation['matrices'] if v['N'] == n)
            max_archive_error = max(max_archive_error, abs(old['ratio']-ratio))
        original.append(dict(N=n, **joint))
    checks = {'same finite preparations as archived spectrum': max_archive_error < 1e-9}
    for n in dynamical_sizes:
        for placement in ('quiet', 'inside', 'outside'):
            state, marks = prepare(n, None if placement == 'quiet' else placement)
            before = snapshot(state, marks, 1/n)
            final, carried = step(state, marks)
            after = snapshot(final, carried, 1/n)
            # A cyclic change of representation before F must preserve both readouts.
            offset = n//4
            rotated, floated = step(state[offset:]+state[:offset], marks)
            rotated_read = snapshot(rotated, floated, 1/n)
            same = (after['state_and_markers_sha256'] == rotated_read['state_and_markers_sha256']
                    and after['geometry'] == rotated_read['geometry']
                    and np.allclose(after['ratios'], rotated_read['ratios'], rtol=0, atol=1e-9))
            if not same:
                raise ValueError('Readout changed under cyclic presentation')
            trajectories.append(dict(N0=n, placement=placement, before=before, after=after))
    control, positive, negative = 'quiet', 'inside', 'outside'
    degeneracies, geometry_checks, same_initial, spectral_change = [], [], [], []
    for n in dynamical_sizes:
        rows = {t['placement']: t for t in trajectories if t['N0'] == n}
        for key, row in rows.items():
            before, after = row['before']['geometry'], row['after']['geometry']
            expected = (n, n//3) if key == control else (7*n//6, n//2 if key == positive else n//3)
            geometry_checks.append((before['lap'], before['shortest']) == (n, n//3)
                                   and (after['lap'], after['shortest']) == expected)
            same_initial.append(np.allclose(row['before']['ratios'], rows[control]['before']['ratios'],
                                            rtol=0, atol=1e-9))
        spectra = [np.array(rows[key]['after']['ratios']) for key in (control, positive, negative)]
        degeneracies.append(float(max(abs(spectra[1]-spectra[2]))))
        spectral_change.append(bool(np.all(abs(spectra[1]-spectra[0]) > 1e-4)))
    before_limit, after_limit = continuum_ratios(1), continuum_ratios(7/6)
    rows = [r for r in trajectories if r['placement'] == 'inside']
    deviations = [np.abs(np.array(r['after']['ratios'])-after_limit) for r in rows]
    factors = [list(x/y) for x,y in zip(deviations, deviations[1:])]
    checks.update({
        'initial geometric and spectral coincidence': bool(all(same_initial)) and all(
            r['geometry']['lap'] == r['N'] and r['geometry']['shortest'] == r['N']//3 for r in original),
        'exact named arc predictions for all three placements': all(geometry_checks),
        'equal spectra with unequal named distances': max(degeneracies) < 1e-9,
        'response at fixed microscopic coefficients for both contacts': all(spectral_change),
        'extended ring agrees with continuum at second order': all(
            3.7 < f < 4.3 for pair in factors for f in pair),
    })
    return dict(profile=profile, u=U, h=H, g_order=CONTACTS, original=original,
                trajectories=trajectories, max_archive_error=max_archive_error,
                max_ratio_difference_equal_circumference=max(degeneracies),
                initial_continuum_ratios=before_limit, extended_continuum_ratios=after_limit,
                extended_error_reduction=factors, assertions=checks,
                dependencies={'numpy': np.__version__, 'scipy': scipy.__version__})


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', choices=('fast', 'deep'), required=True)
    report = experiment(parser.parse_args().profile)
    print(json.dumps(report, indent=2, allow_nan=False))
    raise SystemExit(0 if all(report['assertions'].values()) else 1)
