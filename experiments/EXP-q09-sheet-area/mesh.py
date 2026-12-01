"""A single pressure impulse and free readout time on a periodic unit mesh."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'EXP-q09-gauge-controls'))
from sheets import SIDE, build_links, loop

CELLS = tuple(product(range(SIDE), repeat=2))
PATCH = ((0, 0), (1, 0))
RIM = ((0, 0), (1, 0), (2, 0), (2, 1), (1, 1), (0, 1))
IMPULSE = F(1, 4)


def corners(x, y):
    return ((x,y), (x+1,y), (x+1,y+1), (x,y+1))


def vertex(site):
    return tuple(q % SIDE for q in site)


def neutral_links(plus, minus):
    if plus == minus:
        raise ValueError('The neutral pair must occupy distinct plaquettes')
    flux = np.zeros((1, SIDE, SIDE), dtype=np.int64)
    flux[0, plus[1], plus[0]] = 1
    flux[0, minus[1], minus[0]] = 2
    return build_links(flux)


def kick_and_drift(links, impulse=IMPULSE, x_mobility=F(1)):
    # -grad of the impulse potential -g sum(q_p A_p) on the initial grid.
    # Unit mass, unit elapsed time, initially at rest, with coupling in PATCH.
    phases = loop(*links, 1, 1)[0]
    momenta = {site: [F(0), F(0)] for site in CELLS}
    for x, y in PATCH:
        energy = int(phases[y,x] != 0)
        square = corners(x,y)
        for i, site in enumerate(square):
            before, after = square[i-1], square[(i+1) % 4]
            px, py = momenta[vertex(site)]
            load = impulse * energy / 2
            momenta[vertex(site)] = [px + load * (after[1]-before[1]),
                                     py + load * (before[0]-after[0])]
    positions = {}
    for site, (px, py) in momenta.items():
        mobility = x_mobility if site == (1,1) else 1
        positions[site] = (site[0] + mobility*px, site[1] + py)
    return positions


def lifted(positions, sites):
    # Retain the periodic winding of the original cell when measuring its edges.
    points = []
    for x, y in sites:
        vx, vy = vertex((x,y))
        px, py = positions[vx,vy]
        points.append((px+x-vx, py+y-vy))
    return points


def polygon(points):
    twice_area = sum(x*v-y*u for (x,y),(u,v) in zip(points, points[1:]+points[:1]))
    return F(twice_area, 2)


def read_rim(positions):
    return polygon(lifted(positions, RIM))
