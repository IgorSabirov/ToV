"""Compare a boundary current and a named geometric ruler after the same R130 splits."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import runpy

import numpy as np
import scipy
from scipy.linalg import solve


ROOT = Path(__file__).resolve().parents[2]
PAIR = runpy.run_path(str(ROOT/'experiments/EXP-q03-paired-distance/check.py'))
REF = PAIR['R130']
FORECAST = json.loads(Path(__file__).with_name('forecast.json').read_text())


def prepare(n, starts):
    k = n // FORECAST['base_size']
    bits = [0]*n
    bits[0], bits[n//3] = 2, 8
    for start in starts:
        for i in range(start*k, (start+1)*k):
            if bits[i]:
                raise ValueError('Overlapping split sites or markers')
            bits[i] = 3
    return REF['named'](bits)


def route_links(initial):
    # R140: left daughter keeps the parent frame; Q carries each outgoing link with its frame.
    middle = REF['interact'](initial, PAIR['EPS'])
    mid_names = [v for v, _ in middle]
    moved = {v: REF['join'](REF['right'](v), REF['left'](w))
             for v, w in zip(mid_names, mid_names[1:]+mid_names[:1], strict=True)}
    final = REF['forward'](initial, PAIR['EPS'])
    if [moved[v] for v in mid_names] != [v for v, _ in final]:
        raise ValueError('Frame routing disagrees with R130')
    if not REF['equal'](REF['backward'](final, PAIR['EPS']), initial):
        raise ValueError('Named inverse failed')
    boundaries, split_edge_starts = [], set()
    for u, mask in initial:
        if mask == 3:
            left, right = moved[REF['left'](u)], moved[REF['right'](u)]
            boundaries.append(left)
            split_edge_starts.update((left, right))
        else:
            boundaries.append(moved[u])
    return final, boundaries, split_edge_starts


def geometry(final, boundaries):
    # Neither conductances nor the locations of input splits enter the instrument.
    lengths = [PAIR['read_arcs'](final, (v, w))['forward']
               for v, w in zip(boundaries, boundaries[1:]+boundaries[:1], strict=True)]
    arc = PAIR['read_arcs'](final, (boundaries[0], boundaries[len(boundaries)//3]))
    if sum(lengths) != arc['lap'] or sum(lengths[:len(lengths)//3]) != arc['forward']:
        raise ValueError('Inconsistent named arc readout')
    return lengths, arc


def fine_laplacian(final, mark, split_starts, law):
    # Common unit of bond stiffness: the initial unfissioned bond. No length input.
    order = [v for v, _ in final]
    index = {v: j for j, v in enumerate(order)}
    matrix = np.zeros((len(order), len(order)))
    for i, v in enumerate(order):
        j = (i+1) % len(order)
        stiffness = 2.0 if law == 'preserved_response' and v in split_starts else 1.0
        sign = -1 if order[j] == mark else 1
        matrix[i, i] += stiffness
        matrix[j, j] += stiffness
        matrix[i, j] = matrix[j, i] = -sign*stiffness
    return matrix, index


def schur(matrix, keep):
    removed = sorted(set(range(len(matrix))) - set(keep))
    block = matrix[np.ix_(keep, keep)].copy()
    if removed:
        cross = matrix[np.ix_(removed, keep)]
        block -= cross.T @ solve(matrix[np.ix_(removed, removed)], cross, assume_a='pos')
    return block


def port_reading(laplacian, p, b, n_initial, g):
    # a=1/N_initial is the single pre-existing energy normalization of the Q03 preparation.
    n = len(laplacian)
    matrix = np.zeros((n+1, n+1))
    matrix[:n, :n] = n_initial**2 * laplacian
    matrix[p, p] -= g*n_initial
    matrix[n, n] = -PAIR['U']
    matrix[p, n] = matrix[n, p] = PAIR['H']*np.sqrt(n_initial)
    drive = np.zeros(n+1)
    drive[-1] = 1.0
    psi = solve(matrix, drive, assume_a='sym')
    if abs(psi[p]) < 1e-10:
        raise ValueError('Unresolved reference amplitude')
    amplitude = abs(psi[b]/psi[p])
    return dict(P=float(psi[p]), B=float(psi[b]), X=float(amplitude),
                fraction=float((1-amplitude)/2), residual=float(max(abs(matrix@psi-drive))))


def experiment(profile):
    rows, checks = [], {}
    tol = FORECAST['tolerance']
    for n in FORECAST['sizes'][profile]:
        for prep in FORECAST['placements']:
            initial = prepare(n, prep['starts'])
            final, boundaries, split_starts = route_links(initial)
            lengths, arc = geometry(final, boundaries)
            expected_lengths = [2 if bits == 3 else 1 for _, bits in initial]
            key = f"{n}/{prep['name']}"
            checks[key+'/ruler'] = lengths == expected_lengths and arc['fraction'] == prep['geometry_fraction']
            measured = {}
            for law, predictions in FORECAST['coarse_coefficients_in_units_of_initial_bond'].items():
                matrix, index = fine_laplacian(final, boundaries[0], split_starts, law)
                keep = [index[v] for v in boundaries]
                reduced = schur(matrix, keep)
                coeff = np.abs(reduced[np.arange(n), (np.arange(n)+1) % n])
                predicted = np.array([predictions['split' if bits == 3 else 'intact'] for _, bits in initial])
                # Full predicted Dirichlet-to-Neumann map, including diagonal and twist signs.
                incidence = np.roll(np.eye(n), -1, axis=0) - np.eye(n)
                incidence[-1, 0] = -1
                model_map = incidence.T @ (predicted[:, None]*incidence)
                matrix_error = float(np.max(np.abs(reduced-model_map)))
                readings = []
                for g in FORECAST['g_values']:
                    fine = port_reading(matrix, keep[0], keep[n//3], n, g)
                    coarse = port_reading(reduced, 0, n//3, n, g)
                    if law == 'unit_link':
                        old, _ = PAIR['scalar_matrix'](final, boundaries[0], 1/n, g)
                        drive = np.zeros(len(old)); drive[-1] = 1
                        old_field = solve(old, drive, assume_a='sym')
                        if abs(old_field[keep[n//3]]-fine['B']) > tol:
                            raise ValueError('Different baseline probe')
                    expected = float(Fraction(prep[law+'_fraction']))
                    checks[f'{key}/{law}/g={g}'] = bool(
                        matrix_error < tol and max(fine['residual'], coarse['residual']) < tol
                        and abs(fine['fraction']-expected) < tol
                        and max(abs(fine[k]-coarse[k]) for k in ('P','B','X')) < tol)
                    readings.append(dict(g=g, fine=fine, coarse=coarse))
                measured[law] = dict(conductances=coeff.tolist(), matrix_error=matrix_error, readings=readings)
            rows.append(dict(N0=n, placement=prep['name'], split_positions=[i for i, (_, s) in enumerate(initial) if s==3],
                             fine_order=len(final), length_in_edge_units=lengths, geometry=arc, scalar=measured))
    return dict(profile=profile, rows=rows, assertions=checks, dependencies={'numpy':np.__version__,'scipy':scipy.__version__})


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', choices=('fast', 'deep'), required=True)
    result = experiment(parser.parse_args().profile)
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(0 if all(result['assertions'].values()) else 1)
