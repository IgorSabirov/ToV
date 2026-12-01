"""Bound the connected 99% joint-transfer window of the full 44-state register."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, lcm, prod
from operator import mul
from pathlib import Path
import json
import runpy

ROOT = Path(__file__).resolve().parents[2]
weak = runpy.run_path(str(ROOT / 'experiments/EXP-q05-weak-contact/check.py'))
read = weak['control']['read']
dot = weak['solver']['dot']
outward = weak['outward']
Z = weak['SCALE']
ORDER = weak['ORDER']
Q = F(99, 100)
KNOTS = tuple(F(j, 32) for j in range(11))
ANCHOR_ERROR = F(1, 10**22)  # operator norm, in the normalized source basis


def evolution(h, d, theta, u):
    """Return fixed-point real and imaginary parts in the original physical basis.

    h contains twice the positive hoppings, before multiplication by d on each
    sheet. The scalar part of the detuning only changes the overall phase.
    """
    n = len(h)
    half = n // 2
    mid = F((theta[0] + theta[1]) * Z // 2, Z)
    denom = 2 * lcm(mid.denominator, u.denominator)
    hop = int(mid * denom / 2)
    shift = int(u * denom / 2)
    rows = []
    bnorm = 0
    for i, row in enumerate(h):
        weights = [(j, w * (d if (i < half) == (j < half) else 1)) for j, w in row]
        bnorm = max(bnorm, sum(abs(w) for _, w in weights))
        rows.append([(j, w * hop) for j, w in weights] + [(i, -shift if i < half else shift)])
    norm_num = max(sum(abs(w) for _, w in row) for row in rows)
    levels = 0
    while 2 * norm_num > denom * 2**levels:
        levels += 1
    step_den = denom * 2**levels
    term = [[Z * int(i == j) for j in range(n)] for i in range(n)]
    re = [row[:] for row in term]
    im = [[0]*n for _ in range(n)]
    for k in range(1, ORDER + 1):
        term = [[sum(w * term[p][j] for p, w in row) // (k * step_den)
                 for j in range(n)] for row in rows]
        total = im if k % 2 else re
        sign = -1 if k % 4 in (1, 2) else 1
        for i in range(n):
            total[i] = [a + sign*b for a, b in zip(total[i], term[i])]
    # Round the transpose average. The exact complex exponential is symmetric.
    for part in (re, im):
        for i in range(n):
            for j in range(i):
                part[i][j] = part[j][i] = (part[i][j] + part[j][i]) // 2
    for _ in range(levels):
        real = [[0]*n for _ in range(n)]
        imag = [[0]*n for _ in range(n)]
        for i in range(n):
            a, b = re[i], im[i]
            for j in range(i+1):
                c, e = re[j], im[j]
                real[i][j] = real[j][i] = (sum(map(mul,a,c)) - sum(map(mul,b,e))) // Z
                imag[i][j] = imag[j][i] = (sum(map(mul,a,e)) + sum(map(mul,b,c))) // Z
        re, im = real, imag
    rounding = F(2*n, Z)
    tail = F(2, 2**(ORDER+1) * factorial(ORDER+1))
    error = tail + (2*ORDER+1)*rounding
    for _ in range(levels):
        assert error < 1
        error = 3*error + rounding
    error += max(abs(mid - t) for t in theta) * bnorm/2
    assert error < F(1, 10**24)
    assert 2*error + error**2 < ANCHOR_ERROR
    return re, im


def gram(h, d, theta, u, source, target):
    re, im = evolution(h, d, theta, u)
    n = len(h)//2
    # Integer source and target columns keep all subsequent entries rational.
    def overlap(part, w, v):
        return F(sum(wi * dot(row[:n], v) for wi, row in zip(w, part[n:]) if wi), Z)
    aa = rr = ii = bb = 0
    for w in target:
        a, b = [overlap(re, w, v) for v in source]
        c, e = [overlap(im, w, v) for v in source]
        norm2 = dot(w, w)
        aa += (a*a+c*c)/norm2
        rr += (a*b+c*e)/norm2
        ii += (a*e-c*b)/norm2
        bb += (b*b+e*e)/norm2
    return aa, rr, ii, bb


def lowest(form, metric):
    a, re, im, b = form
    m, n = metric
    a, b = a/m, b/n
    lo, hi = weak['sqrt_bounds']((a-b)**2 + 4*(re*re+im*im)/(m*n))
    return (a+b-hi)/2, (a+b-lo)/2


def interpolation(samples, metric):
    den = [prod(x-y for y in KNOTS if x != y) for x in KNOTS]

    @lru_cache(maxsize=None)
    def bounds(u):
        assert KNOTS[0] <= u <= KNOTS[-1]
        weights = [prod(u-y for y in KNOTS if y != x)/t for x,t in zip(KNOTS, den)]
        form = [dot(weights, column) for column in zip(*samples)]
        lo, hi = lowest(form, metric)
        # Scalar Lagrange remainder for each unit vector in the old sector.
        # All derivatives of its joint probability in u have modulus <= 1.
        err = abs(prod(u-x for x in KNOTS))/factorial(len(KNOTS))
        err += sum(map(abs, weights)) * ANCHOR_ERROR
        return lo-err, hi+err

    return bounds


def cover(bounds, a, b, depth=0):
    """Certify all complex input vectors on every closed subinterval."""
    lower = min(bounds(a)[0], bounds(b)[0]) - (b-a)**2/8
    if lower >= Q:
        return 1, depth, lower
    assert depth < 45, 'Interior threshold not certified'
    mid = (a+b)/2
    left, right = cover(bounds, a, mid, depth+1), cover(bounds, mid, b, depth+1)
    return left[0]+right[0], max(left[1], right[1]), min(left[2], right[2])


def window(d, theta, h, source, target, baseline):
    metric = [dot(v,v) for v in source]
    s = tuple(t*d for t in theta)
    at_zero = gram(h, d, theta, F(0), source, target)
    lo, hi = lowest(at_zero, metric)
    zero = (lo-ANCHOR_ERROR, hi+ANCHOR_ERROR)
    old_lo, old_hi = map(F, baseline['min_joint_target'])
    assert zero[0] <= old_hi and zero[1] >= old_lo
    row = dict(epsilon=f'1/{d}', s=outward(s), resonance_min_joint=outward(zero))
    if zero[1] < Q:
        return dict(row, status='empty_at_resonance', halfwidth_bracket=None)
    assert zero[0] > Q
    samples = [at_zero] + [gram(h, d, theta, u, source, target) for u in KNOTS[1:]]
    bounds = interpolation(samples, metric)
    hi = next(x for x in KNOTS if bounds(x)[1] < Q)
    lo = hi - KNOTS[1]
    assert bounds(lo)[0] > Q
    while hi-lo > F(1, 10**9):
        mid = (hi+lo)/2
        below, above = bounds(mid)
        if below > Q:
            lo = mid
        elif above < Q:
            hi = mid
        else:
            raise ArithmeticError('Indeterminate threshold comparison')
    pad = F(1, 10**9)
    inner, outer = outward(((lo-pad)/s[1], (hi+pad)/s[0]))
    assert F(outer)-F(inner) <= F(1, 10**10)
    # Certify the exact *published* decimal endpoints for all allowed timings.
    inside_u = F(inner)*s[1]
    cells, depth, lower = cover(bounds, F(0), inside_u)
    def endpoint(delta):
        a,b = [F(delta)*time for time in s]
        lo,hi = bounds((a+b)/2)
        return outward((lo-(b-a)/2, hi+(b-a)/2))  # |f(u)-f(v)| <= |u-v|
    inside_prob, outside_prob = endpoint(inner), endpoint(outer)
    assert F(inside_prob[0]) >= Q > F(outside_prob[1])
    return dict(row, status='contains_resonance', halfwidth_bracket=[inner,outer],
                min_joint_at_inner=inside_prob, min_joint_at_outer=outside_prob,
                certified_interior_cells=cells, max_bisection_depth=depth,
                interior_probability_lower=outward((lower,lower))[0])


def run():
    graph = read('q05_chiral_sector')
    modes = read('q05_sector_transport')['vectors_on_B']
    edges = [tuple(pair) for pair in read('q05_squared_contact')['control']['contacts']]
    na = graph['n_A']
    theta, _, _, _ = weak['timing'](modes, tuple(b-na for _,b in edges))
    signed = weak['control']['squared_contact_generator'](graph,edges)
    h = [[(j,abs(w)) for j,w in row] for row in signed]
    n = len(graph['sites'])
    grade = ([-1]*na + [1]*(n-na))*2
    grade[n:] = [-x for x in grade[n:]]
    assert all(grade[i] == -grade[j] for i,row in enumerate(h) for j,_ in row)
    g,x,y = [[0]*na+modes[key] for key in ('common','old_bright','new_bright')]
    assert dot(g,x) == dot(g,y) == 0
    ref = read('q05_weak_contact')['row_results']
    rows = []
    for d, base in zip(weak['DENOMINATORS'], ref, strict=True):
        assert base['epsilon'] == f'1/{d}'
        rows.append(window(d,theta,h,(g,x),(g,y),base))
    output = dict(producer='Q-05', recipient='Q10', interface='IF-Q05-Q10-CHIRAL',
                  reference_input='q05_weak_contact', threshold='0.99',
                  observable='min_joint_probability_register_1_and_new_kernel',
                  time_rule='s=t*tau/hbar=Theta/epsilon', theta=outward(theta),
                  detuning='branch 1 uniform energy increment delta*t; Pprime fixed',
                  symmetry='f(delta)=f(-delta)', interpolation_coordinate='u=s*delta',
                  valid_interval='closed [-inner,+inner]; f(+/-outer)<threshold',
                  anchor_gram_error_upper=str(ANCHOR_ERROR), row_results=rows)
    return dict(assertions=dict(previous_resonances_reproduced=True, evenness_verified=True,
                                continuum_and_exterior_certified=True),
                outputs={'q05_detuning_window':output})


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', choices=('fast','deep'), required=True)
    parser.parse_args()
    print(json.dumps(run(), ensure_ascii=False))
