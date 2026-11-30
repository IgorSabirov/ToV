"""Spectral gaps of one marked antiperiodic ring, at fixed circumference."""
import argparse
import cmath
import json
import math
from pathlib import Path

import numpy as np
import scipy
from scipy.linalg import eigh
from scipy.optimize import brentq


def continuum_equation(energy, u, g, h):
    # Entire real determinant for the contact-active sector, including E = -u, 0.
    k = math.sqrt(abs(energy))
    if energy < 0:
        cosine, sine = math.cosh(k / 2), math.sinh(k / 2)
    else:
        cosine, sine = math.cos(k / 2), math.sin(k / 2)
    sinc_term = sine / (2 * k) if k else 0.25
    return (energy + u) * cosine - (g * (energy + u) - h * h) * sinc_term


def continuum(u, g, h):
    nodes = [(m * math.pi) ** 2 for m in (1, 3, 5)]
    brackets = [(-8, -u), (0, nodes[0]), (nodes[0], nodes[1]), (nodes[1], nodes[2])]
    active = [brentq(continuum_equation, lo, hi, args=(u, g, h), xtol=2e-14)
              for lo, hi in brackets]
    return active, nodes


def finite(n, u, g, h):
    # Positions 0,...,n-1 are on the ring. Position n is the port.
    matrix = np.zeros((n + 1, n + 1))
    sites = np.arange(n)
    matrix[sites, sites] = 2 * n**2
    matrix[sites[:-1], sites[1:]] = -n**2
    matrix[sites[1:], sites[:-1]] = -n**2
    matrix[0, n-1] = matrix[n-1, 0] = n**2
    matrix[0, 0] -= g * n
    matrix[n, n] = -u
    matrix[0, n] = matrix[n, 0] = h * math.sqrt(n)
    energies, modes = eigh(matrix, subset_by_index=(0, 6))
    weight = modes[0]**2 + modes[n]**2
    dark = weight < 1e-12
    if dark.sum() != 3 or np.min(weight[~dark]) <= 1e-6:
        raise ArithmeticError(f'Ambiguous branch classification at N={n}, g={g}')
    expected = [4*n*n*math.sin(m*math.pi/(2*n))**2 for m in (1, 3, 5)]
    residual = float(np.max(np.abs(energies[dark] - expected)))
    return energies[~dark].tolist(), energies[dark].tolist(), residual


def gap_ratio(active, nodes):
    return (active[1] - active[0]) / (nodes[1] - nodes[0])



def active_coefficient(energy, u, g, h):
    # Differentiate 1-a(E)G(E) and perturb its simple root to first order in N^-2.
    k = cmath.sqrt(energy)
    tan = cmath.tan(k/2)
    sec_sq = 1 / cmath.cos(k/2)**2
    green = tan / (2*k)
    green_prime = sec_sq / (8*k**2) - tan / (4*k**3)
    green_correction = energy * (green/8 + sec_sq/96)
    a = g - h*h/(energy+u)
    a_prime = h*h/(energy+u)**2
    return (a * green_correction / (-a_prime*green - a*green_prime)).real


def ratio_coefficient(active, nodes, u, g, h):
    lower, upper = [active_coefficient(e, u, g, h) for e in active[:2]]
    denominator_correction = -(nodes[1]**2 - nodes[0]**2)/12
    return (upper-lower-gap_ratio(active, nodes)*denominator_correction)/(nodes[1]-nodes[0])


def evaluate(config, profile):
    sizes = config['regular_sizes'][profile]
    holdouts = config['independent_sizes'][profile]
    u, h = config['u'], config['h']
    checks = {}
    preparations = []
    for g in config['g_values']:
        active, nodes = continuum(u, g, h)
        limit = gap_ratio(active, nodes)
        coefficient = ratio_coefficient(active, nodes, u, g, h)
        rows, ratios, raw_errors, corr_errors = [], {}, [], []
        for n in sorted(sizes + holdouts):
            levels, dark, residual = finite(n, u, g, h)
            ratio = gap_ratio(levels, dark)
            ratios[n] = ratio
            row = dict(N=n, active=levels, nodal=dark, nodal_max_residual=residual,
                       ratio=ratio, ratio_minus_limit=ratio-limit,
                       scaled_error=n**2*(ratio-limit),
                       coefficient_residual=n**2*(ratio-limit)-coefficient)
            if g == config['reference_g'] and n in holdouts:
                predicted = [a + b/n**2 + c/n**4 for a, b, c in config['reference_e_A_B']]
                row['active_minus_prediction'] = [v-w for v, w in zip(levels, predicted)]
                raw_errors.extend(abs(v-w) for v, w in zip(levels, active))
                corr_errors.extend(abs(v) for v in row['active_minus_prediction'])
            rows.append(row)
        rich = {n: (4*ratios[2*n]-ratios[n])/3 for n in sizes if 2*n in sizes}
        n = sizes[-3]
        raw_factor = (ratios[n]-limit)/(ratios[2*n]-limit)
        rich_factor = (rich[n]-limit)/(rich[2*n]-limit)
        label = f'g={g}'
        checks[f'{label} nodal levels'] = max(r['nodal_max_residual'] for r in rows) < 2e-8
        checks[f'{label} gap ratio convergence'] = 3.8 < raw_factor < 4.2
        checks[f'{label} Richardson convergence'] = 14 < rich_factor < 18
        checks[f'{label} predicted error coefficient on new sizes'] = all(
            abs(row['coefficient_residual']) < 0.01 for row in rows if row['N'] in holdouts)
        if g == config['reference_g']:
            checks['archived continuum levels'] = all(
                abs(v-ref[0]) < 2e-11 for v, ref in zip(active, config['reference_e_A_B']))
            checks['archived correction predicts independent matrices'] = all(
                err < 0.002*uncorrected for err, uncorrected in zip(corr_errors, raw_errors))
        preparations.append(dict(g=g, continuum_active=active, continuum_nodal=nodes,
                                 continuum_ratio=limit, predicted_coefficient=coefficient, matrices=rows, richardson=rich,
                                 raw_error_factor=raw_factor, richardson_error_factor=rich_factor))
    ref, changed = preparations
    difference = changed['continuum_ratio'] - ref['continuum_ratio']
    finite_difference = changed['matrices'][-1]['ratio'] - ref['matrices'][-1]['ratio']
    checks['contact shift at fixed geometry'] = (
        difference < -0.01 and abs(finite_difference - difference) < 2e-4)
    return dict(profile=profile, u=u, h=h, regular_sizes=sizes, independent_sizes=holdouts,
                preparations=preparations, contact_shift=difference,
                finite_contact_shift_at_largest_N=finite_difference,
                dependencies=dict(numpy=np.__version__, scipy=scipy.__version__), assertions=checks)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', choices=['fast', 'deep'], required=True)
    args = parser.parse_args()
    config = json.loads(Path(__file__).with_name('preparations.json').read_text())
    result = evaluate(config, args.profile)
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(0 if all(result['assertions'].values()) else 1)
