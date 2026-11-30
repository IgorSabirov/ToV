"""Read the R151 event order in the three-stage Hellen model (paper, Eq. 1)."""
import argparse
from itertools import pairwise, product
import json
from math import isclose

import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


ORBIT = ('010', '110', '100', '101', '001', '011')
PHASE_PAIRS = tuple(pairwise((*ORBIT, ORBIT[0])))
# Each transition identifies the switching node and the sign of its front.
FRONTS = tuple((i, int(b) - int(a)) for left, right in PHASE_PAIRS
               for i, (a, b) in enumerate(zip(left, right)) if a != b)
FRONT_PAIRS = set(pairwise((*FRONTS, FRONTS[0])))
# alpha, Hill exponent, beta of node 1, crossing count, period in R_C C_0
CASES = (
    (50, 6.6, 1., 22, 10.788), (50, 6.6, 3., 30, 7.821),
    (50, 6.6, .3, 16, 17.260), (100, 3.3, 1., 22, 10.662),
    (100, 3.3, 3., 35, 6.894), (100, 3.3, .3, 18, 14.266),
)


def successors(state, targets):
    return {(i, state[:i] + (v,) + state[i+1:])
            for i, v in enumerate(targets) if state[i] != v}


def change_polarity(x):
    return (x[0], 1-x[1], x[2])


def compare_graphs():
    edges = 0
    same = True
    for x in product((0, 1), repeat=3):
        y = change_polarity(x)
        original = successors(x, (1-x[2], x[0], x[1]))
        inverted = successors(y, (1-y[2], 1-y[0], 1-y[1]))
        same &= {(i, change_polarity(z)) for i, z in original} == inverted
        edges += len(original)
    return {'states': 8, 'edges': edges, 'identical': same}


def crossing(node, level):
    def event(t, z):
        return z[node] - level
    return event


def read_events(sol, flow, times, level):
    events = sorted((t, node) for node, series in enumerate(times)
                    for t in series if 40 < t < 80)
    signed = [(i, int(np.sign(flow(t, sol.sol(t))[i]))) for t, i in events]
    words = []
    for (first, _), (second, _) in pairwise(events):
        if first >= second:
            raise ValueError('Coincident fronts require a separate readout rule')
        midpoint = sol.sol((first + second) / 2)
        words.append(''.join('1' if v > level else '0' for v in midpoint))
    if any(direction == 0 for _, direction in signed):
        raise ValueError('Nontransverse threshold crossing')
    event_pairs = list(pairwise(signed))
    phase_pairs = list(pairwise(words))
    rising = [t for (t, _), front in zip(events, signed) if front == (0, +1)]
    return {
        'crossings': len(events), 'gaps': len(words),
        'event_pairs': len(event_pairs), 'phase_pairs': len(phase_pairs),
        'off_orbit': sum(word not in ORBIT for word in words),
        'bad_events': sum(pair not in FRONT_PAIRS for pair in event_pairs),
        'bad_phases': sum(pair not in PHASE_PAIRS for pair in phase_pairs),
        'words': sorted(set(words)),
        'period': float(np.mean(np.diff(rising))) if len(rising) > 1 else None,
    }


def assess(alpha, hill, rate, threshold, step, tolerance):
    beta = np.array([rate, 1., 1.])

    def flow(t, z):
        return beta * (-z + alpha / (1 + np.roll(z, 1)**hill))

    levels = (threshold, 1.)
    sol = solve_ivp(flow, (0, 80), [3., 0.5, 1.], method='DOP853',
                    rtol=tolerance, atol=tolerance*0.01, max_step=step,
                    events=[crossing(i, h) for h in levels for i in range(3)],
                    dense_output=True)
    if not sol.success:
        raise RuntimeError(sol.message)
    return [read_events(sol, flow, sol.t_events[3*j:3*j+3], h)
            for j, h in enumerate(levels)]


def agrees(left, right):
    for a, b in zip(left, right):
        if any(a[k] != b[k] for k in a if k != 'period'):
            return False
        p, q = a['period'], b['period']
        if p != q and (p is None or q is None or not isclose(p, q, rel_tol=0., abs_tol=1e-6)):
            return False
    return True


def run(profile):
    graph = compare_graphs()
    checks = {'graph': graph['identical'] and graph['edges'] == 12}
    totals = dict(crossings=0, gaps=0, event_pairs=0, phase_pairs=0)
    cases = []
    for alpha, hill, rate, expected_count, expected_period in CASES:
        h = brentq(lambda z: z * (1 + z**hill) - alpha, 1., alpha)
        result = assess(alpha, hill, rate, h, 0.08, 1e-10)
        readout, control = result
        label = f'{alpha}/{hill}/{rate}'
        checks[label+' order'] = (
            readout['crossings'] == expected_count and readout['words'] == sorted(ORBIT)
            and readout['off_orbit'] == readout['bad_events'] == readout['bad_phases'] == 0)
        checks[label+' threshold control'] = '111' in control['words']
        checks[label+' period'] = readout['period'] is not None and isclose(
            readout['period'], expected_period, abs_tol=0.0005, rel_tol=0.)
        if profile == 'deep':
            checks[label+' refinement'] = agrees(result, assess(alpha, hill, rate, h, 0.04, 1e-12))
        for key in totals:
            totals[key] += readout[key]
        cases.append(dict(alpha=alpha, n=hill, beta1=rate, h=h, readout=readout, control_z1=control))
    checks['counts'] = totals == dict(crossings=143, gaps=137, event_pairs=137, phase_pairs=131)
    return dict(assertions=checks, graph=graph, totals=totals, cases=cases,
                dependencies={'numpy': np.__version__, 'scipy': scipy.__version__},
                evidence='model_equation_only')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profile', choices=('fast', 'deep'), default='fast')
    diagnostics = run(parser.parse_args().profile)
    print(json.dumps(diagnostics, ensure_ascii=False, indent=2))
    raise SystemExit(0 if all(diagnostics['assertions'].values()) else 1)
