"""One frozen-geometry Metropolis proposal between two mechanical impulses."""
from fractions import Fraction as F
from math import exp
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'EXP-q09-sheet-area'))
from mesh import CELLS, PATCH, corners, lifted, loop, polygon, vertex


def cell_polygon(positions, site):
    return polygon(lifted(positions, corners(*site)))


def virtual_kick(positions, momenta, links, g):
    # The unit coordinate shift gives the exact virtual derivative of area.
    phases = loop(*links, 1, 1)[0]
    after = {site: list(value) for site,value in momenta.items()}
    for cell in PATCH:
        x, y = cell
        if phases[y,x] == 0:
            continue
        initial_area = cell_polygon(positions, cell)
        for site in map(vertex, corners(*cell)):
            for axis in range(2):
                shifted = positions.copy()
                p = list(positions[site])
                p[axis] += 1
                shifted[site] = tuple(p)
                after[site][axis] += g * (cell_polygon(shifted, cell)-initial_area)
    momentum = {site:tuple(p) for site,p in after.items()}
    drifted = {site:tuple(a+b for a,b in zip(positions[site], momentum[site])) for site in CELLS}
    return drifted, momentum


def send_right(links):
    hx, vy = (part.copy() for part in links)
    vy[0,0,1] = (vy[0,0,1] - 1) % 3
    return hx, vy


def weight_change(initial, proposed, areas, coupling):
    before, after = (loop(*links,1,1)[0] != 0 for links in (initial, proposed))
    extra_zeros = int(before.sum()) - int(after.sum())
    gain = sum(coupling*(a-1)*(int(after[y,x])-int(before[y,x]))
               for (x,y),a in zip(PATCH,areas))
    ratio = 4.0**extra_zeros * exp(float(gain))
    return extra_zeros, gain, min(1.0, ratio)


def read_field(links):
    plaquette = loop(*links,1,1)[0]
    def locations(label):
        return [[x,y] for x,y in CELLS if plaquette[y,x]==label]
    def real(phase):
        return '1' if int(phase)==0 else '-1/2'
    return dict(positive=locations(1),negative=locations(2),Re_W_left=real(plaquette[0,0]),
                Re_W_right=real(plaquette[0,1]),Re_W_patch=real(loop(*links,2,1)[0,0,0]))


def balance_at_snapshot(areas, g):
    # Full weights from scratch; acceptance uses changes on just the two touched cells.
    from itertools import product
    eight = np.array(list(product(range(3), repeat=8)), dtype=np.int64)
    fields = np.column_stack((eight, -eight.sum(axis=1)%3))
    occupied = (fields!=0).astype(np.int64)
    coefficients = np.zeros(9)
    for (x,y), area in zip(PATCH, areas):
        coefficients[3*y+x] = float(g*(area-1))
    weights = 4.0**(9-occupied.sum(axis=1)) * np.exp((occupied*coefficients).sum(axis=1))
    powers = 3**np.arange(7,-1,-1)
    worst, count = 0., 0
    for x,y in CELLS:
        first = 3*y+x
        for dx,dy in [(1,0),(0,1)]:
            second = 3*((y+dy)%3)+(x+dx)%3
            idx = [first,second]
            for sign in (-1,1):
                candidate = fields.copy()
                candidate[:,first] = (candidate[:,first]+sign)%3
                candidate[:,second] = (candidate[:,second]-sign)%3
                target = candidate[:,:8] @ powers
                if not np.array_equal(fields[target], candidate):
                    raise ArithmeticError('Neutral field indexing failed')
                de = (candidate[:,idx]!=0).astype(np.int64) - occupied[:,idx]
                ratio = 4.0**(-de.sum(axis=1)) * np.exp((de*coefficients[idx]).sum(axis=1))
                forward = weights * np.minimum(1.,ratio)
                reverse = weights[target] * np.minimum(1.,1/ratio)
                worst = max(worst,float(np.max(abs(forward-reverse)/np.maximum(forward,reverse))))
                count += len(target)
    return dict(directed_proposals=count, worst_relative_error=worst)
