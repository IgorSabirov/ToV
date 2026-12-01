"""Exact trace over the neutral, flat-sheet subsector of a periodic Z3 lattice."""
from fractions import Fraction
from itertools import product

import numpy as np

SIDE = 3
RECTANGLES = [(1, 1), (2, 1), (2, 2)]


def build_links(f):
    # f[state, y, x] = hx(y,x) + vy(y,x+1) - hx(y+1,x) - vy(y,x).
    hx = np.zeros_like(f)
    vy = np.zeros_like(f)
    hx[:, 1:, -1] = -np.cumsum(f[:, :-1].sum(axis=2), axis=1)
    vy[:, :, 1:] = np.cumsum(f[:, :, :-1], axis=2)
    return hx % 3, vy % 3


def shift(a, dx, dy):
    return np.roll(a, (-dy, -dx), axis=(1, 2))


def loop(hx, vy, width, height):
    side_x = sum(shift(hx, j, 0) for j in range(width))
    side_y = sum(shift(vy, 0, j) for j in range(height))
    return (side_x + shift(side_y, width, 0) - shift(side_x, 0, height) - side_y) % 3


def average_loop(phase, weight):
    # Twice the real part of a Z3 phase is 2 or -1, so this sum is integral.
    twice_sum = np.where(phase == 0, 2, -1).sum(axis=(1, 2))
    return Fraction(int(weight @ twice_sum), 2 * SIDE**2 * int(weight.sum()))


def check_transitions(f, weight):
    # Compare unnormalized transition masses in units of 1/16 of the proposal.
    # Each move changes at most two plaquettes, so all acceptance factors are k/16.
    flat = f.reshape(-1, 9)
    powers = 3**np.arange(7, -1, -1)
    count = 0
    for y, x in product(range(SIDE), repeat=2):
        for dy, dx in [(0,1),(1,0)]:
            a = SIDE*y+x
            b = SIDE*((y+dy) % SIDE)+(x+dx) % SIDE
            for sign in [-1,1]:
                new = flat.copy()
                new[:,a] = (new[:,a] + sign) % 3
                new[:,b] = (new[:,b] - sign) % 3
                idx = new[:,:8] @ powers
                assert np.array_equal(flat[idx], new)
                changed_zeros = (new[:, [a,b]] == 0).sum(axis=1) - (flat[:, [a,b]] == 0).sum(axis=1)
                accept = 16 // (4**np.maximum(-changed_zeros, 0))
                reverse = 16 // (4**np.maximum(changed_zeros, 0))
                if not np.array_equal(weight * accept, weight[idx] * reverse):
                    raise ArithmeticError('Metropolis detailed balance failed')
                count += len(idx)
    return count


def measure():
    independent = np.array(list(product(range(3), repeat=8)), dtype=np.int64)
    flat = np.column_stack((independent, -independent.sum(axis=1) % 3))
    f = flat.reshape(-1, SIDE, SIDE)
    hx, vy = build_links(f)
    zeros = (flat == 0).sum(axis=1)
    weight = 4**zeros
    # Ensembles with a single neutral pair, uniformly translated, rotated and charge conjugated.
    pair = zeros == 7
    neighbours = np.any(((f == 1) & ((shift(f,1,0)==2) | (shift(f,-1,0)==2)
                                       | (shift(f,0,1)==2) | (shift(f,0,-1)==2))), axis=(1,2))
    ensembles = {'sheet_action':weight, 'uniform':np.ones_like(weight), 'empty':(zeros == 9).astype(int),
                 'axial_pair':(pair & neighbours).astype(int), 'diagonal_pair':(pair & ~neighbours).astype(int)}
    observables = {key:{} for key in ensembles}
    stokes = True
    characters = True
    q = Fraction(1, 2)
    for width, height in RECTANGLES:
        phase = loop(hx, vy, width, height)
        flux = sum(shift(f, x, y) for x, y in product(range(width), range(height))) % 3
        stokes &= np.array_equal(phase, flux)
        area = width * height
        for key, w in ensembles.items():
            observables[key][str(area)] = str(average_loop(phase, w))
        expected = (q**area + q**(9-area) + q**9) / (1 + 2*q**9)
        characters &= Fraction(observables['sheet_action'][str(area)]) == expected
    # Coboundary of an arbitrary periodic gauge function gives the same loops for every state.
    gauge = (np.arange(len(f))[:,None,None] * np.arange(9).reshape(1,3,3)
             + np.arange(9).reshape(1,3,3)**2) % 3
    gx, gy = hx + gauge - shift(gauge,1,0), vy + gauge - shift(gauge,0,1)
    invariant = all(np.array_equal(loop(gx,gy,w,h), loop(hx,vy,w,h)) for w,h in RECTANGLES)
    transitions = check_transitions(f, weight)
    checks = dict(neutral_sector=len(flat)==3**8 and np.all(flat.sum(axis=1)%3==0),
                  Stokes_all_states_all_origins=stokes, link_gauge_invariance=invariant,
                  character_sum_matches=characters, detailed_balance=transitions==3**8*36,
                  uniform_and_empty=all(x=='0' for x in observables['uniform'].values())
                                    and all(x=='1' for x in observables['empty'].values()),
                  matched_pairs=all(ensembles[k].sum()==36 for k in ['axial_pair','diagonal_pair'])
                        and observables['axial_pair']['1']==observables['diagonal_pair']['1']=='2/3'
                        and observables['axial_pair']['2']=='1/2' and observables['diagonal_pair']['2']=='1/3')
    result = dict(group='Z3', periodic_shape_xyzt=[3,3,2,2], lattice_spacing=1,
                  restricted_sector='f_xy(x,y) constant in z,t; other components zero; sum f_xy=0 mod 3',
                  geometry='held fixed by preparation', states=len(flat), weight='4^(number of zero xy fluxes on 3x3)',
                  local_update='one xy link shifted by +/-1 on every z,t copy, Metropolis correction',
                  oriented_proposals_verified=transitions,
                  matched_pair_density='2/9', W_real_by_transverse_area=observables,
                  W_area_2_axial_minus_diagonal='1/6', physical_geometry_response=None)
    return result, dict(normalization=int(weight.sum()), configurations={k:int(np.count_nonzero(v))
                        for k,v in ensembles.items()}), checks
