"""Carry the original b particles through F² and interrogate the scalar field at B."""
import argparse
import json
from pathlib import Path
import runpy

import numpy as np
import scipy
from scipy.linalg import solve


ROOT = Path(__file__).resolve().parents[2]
PAIRED = runpy.run_path(str(ROOT/'experiments/EXP-q03-paired-distance/check.py'))
REF = PAIRED['R130']
EPS = PAIRED['EPS']
ARCHIVE = ROOT/'results/RUN-20261130-d136a32e2d2c/stdout.txt'


def second_step(state, marks):
    intermediate = REF['interact'](state, EPS)
    final = REF['forward'](state, EPS)
    names = [u for u, _ in intermediate]
    marker_bits = (2, 8)
    input_bits = dict(state)
    final_bits = dict(final)
    carried, events = [], []
    for u, bit in zip(marks, marker_bits, strict=True):
        if u in names:
            v, event = u, 'intact'
        elif bit == 2 and input_bits[u] == 3 and REF['right'](u) in names:
            v, event = REF['right'](u), 'split_to_right'
            if dict(intermediate)[REF['left'](u)] & bit:
                raise ValueError('The other daughter also carries b1')
        else:
            raise ValueError('Interaction outside the registered second-step preparations')
        j = names.index(v)
        w = REF['join'](REF['right'](v), REF['left'](names[(j+1) % len(names)]))
        if not (dict(intermediate)[v] & bit and final_bits[w] & bit):
            raise ValueError('Missing marked b particle')
        carried.append(w)
        events.append(event)
    if not REF['equal'](REF['backward'](final, EPS), state):
        raise ValueError('Named inverse failed')
    return final, tuple(carried), events


def field_readout(state, marks, edge_unit, g):
    # Unit drive on the auxiliary port. B is a passive sample of the solution.
    matrix, index = PAIRED['scalar_matrix'](state, marks[0], edge_unit, g)
    drive = np.zeros(len(matrix))
    drive[-1] = 1.0
    field = solve(matrix, drive, assume_a='sym')
    p, b = (field[index[m]] for m in marks)
    if abs(p) <= 1e-10:
        raise ValueError('Unresolved field at P')
    amplitude = abs(b/p)
    return dict(P=float(p), B=float(b), amplitude=float(amplitude),
                inferred_fraction=float((1-amplitude)/2),
                equation_residual=float(np.linalg.norm(matrix@field-drive, ord=np.inf)))


def experiment(profile):
    archive = json.loads(ARCHIVE.read_bytes())['trajectories']
    sizes = [24, 54] if profile == 'fast' else [24, 48, 54, 60, 96, 120, 192]
    rows = []
    checks = {key: True for key in (
        'continued from published first step', 'predicted material events',
        'predicted second geometry', 'recovered distance from scalar field',
        'source equation solved', 'contact independent response', 'cyclic presentation')}
    for n in sizes:
        for placement in ('quiet', 'inside', 'outside'):
            initial, marks = PAIRED['prepare'](n, None if placement == 'quiet' else placement)
            first, marks1 = PAIRED['step'](initial, marks)
            second, marks2, events = second_step(first, marks1)
            k = n//2 if placement == 'inside' else n//3
            lap = n if placement == 'quiet' else 7*n//6 + int(placement == 'inside')
            expected_events = ['split_to_right' if placement == 'inside' else 'intact', 'intact']
            checks['predicted material events'] &= events == expected_events
            previous = next(r['after'] for r in archive if r['N0'] == n and r['placement'] == placement)
            snapshots = []
            for state, anchors in ((first, marks1), (second, marks2)):
                snap = PAIRED['snapshot'](state, anchors, 1/n)
                fields = [field_readout(state, anchors, 1/n, g) for g in PAIRED['CONTACTS']]
                fraction = snap['geometry']['shortest']/snap['geometry']['lap']
                for f in fields:
                    checks['recovered distance from scalar field'] &= abs(f['inferred_fraction']-fraction) < 1e-9
                    checks['source equation solved'] &= f['equation_residual'] < 1e-9
                checks['contact independent response'] &= abs(fields[0]['amplitude']-fields[1]['amplitude']) < 1e-9
                snapshots.append(dict(**snap, fields=fields))
            one, two = snapshots
            checks['continued from published first step'] &= (
                one['state_and_markers_sha256'] == previous['state_and_markers_sha256']
                and one['geometry'] == previous['geometry']
                and np.allclose(one['ratios'], previous['ratios'], rtol=0, atol=1e-9))
            checks['predicted second geometry'] &= (two['geometry']['forward'], two['geometry']['lap']) == (k, lap)
            offset = len(first)//3
            rotated, carried, rotated_events = second_step(first[offset:]+first[:offset], marks1)
            checks['cyclic presentation'] &= REF['equal'](rotated, second) and carried == marks2 and rotated_events == events
            for g, f in zip(PAIRED['CONTACTS'], two['fields'], strict=True):
                other = field_readout(rotated, carried, 1/n, g)
                checks['cyclic presentation'] &= abs(other['amplitude']-f['amplitude']) < 1e-9
            rows.append(dict(N0=n, placement=placement, events_I2=events, first=one, second=two))
    max_error = max(abs(f['inferred_fraction']-row[t]['geometry']['shortest']/row[t]['geometry']['lap'])
                    for row in rows for t in ('first', 'second') for f in row[t]['fields'])
    return dict(sizes=sizes, rows=rows, g_order=PAIRED['CONTACTS'], max_fraction_error=max_error,
                assertions={k: bool(v) for k,v in checks.items()},
                dependencies={'numpy': np.__version__, 'scipy': scipy.__version__})


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', choices=('fast','deep'), required=True)
    result = experiment(parser.parse_args().profile)
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(0 if all(result['assertions'].values()) else 1)
