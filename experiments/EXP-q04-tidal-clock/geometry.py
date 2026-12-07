"""Held named slices and a candidate static metric. Distances are in native half-edges."""
from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'EXP-contact-recoil'))
from model import R, State, contact, forward, transport


def prepare(momentum, rotation=0, labels=None):
    atoms = R['named']((1, 1, 13, 2, 13, 2))
    if labels is not None:
        atoms = tuple((('atom', labels[i]), w) for i, (_, w) in enumerate(atoms))
    ring = atoms[rotation:] + atoms[:rotation]
    initial = State(ring, {atoms[3][0]: (3, momentum), atoms[5][0]: (3, -momentum)})
    first = forward(initial)
    middle = contact(first)
    held = transport(middle)
    seam = R['join'](atoms[3][0], atoms[4][0])
    parents = [u for u, _ in middle.ring]
    source = seam if seam in parents else R['left'](seam)
    i = parents.index(source)
    station = R['join'](R['right'](source), R['left'](parents[(i+1) % len(parents)]))
    if initial.totals() != held.totals() or not held.same(forward(first)):
        raise ValueError('Preparation violates the two-step history')
    return held.ring, station


def survey(ring, station):
    # Construct stationary receiver names from incidence alone, with no moving marker.
    mesh = []
    for i, (u, _) in enumerate(ring):
        v = ring[(i+1) % len(ring)][0]
        mesh.extend([u, R['join'](R['right'](u), R['left'](v))])
    if len(set(mesh)) != len(mesh) or len(mesh) <= 4:
        raise ValueError('Ambiguous address or winding')
    zero = (mesh.index(station) + 4) % len(mesh)
    distances = {name: (zero-i) % len(mesh) for i, name in enumerate(mesh)}
    gates = {r: name for name, r in distances.items() if r in (4, 2, 1)}
    return mesh, distances, gates


def levels(ring):
    return [1 + (bits >> 2 & 1) + (bits >> 3 & 1) for _, bits in ring]


def analytic_tide(values, half_index):
    i, half = divmod(half_index, 2)
    l, c, r, rr = (values[(i+k) % len(values)] for k in (-1, 0, 1, 2))
    if half:
        return F(24 * (l-c-r+rr), l+23*c+23*r+rr)
    return F(6 * (l-2*c+r), l+4*c+r)


def spline_lapse(values, x):
    i = x // 1
    t = x-i
    weights = ((1-t)**3, 3*t**3-6*t*t+4,
               -3*t**3+3*t*t+3*t+1, t**3)
    return sum(w * values[(i+k) % len(values)]
               for k, w in zip((-1, 0, 1, 2), weights)) / 6


def local_tide(values, half_index):
    # Slope jump from a local lapse scan. Richardson removes the knot's |h| term.
    x, h = F(half_index, 2), F(1, 8)
    center = spline_lapse(values, x)
    def second(d):
        return (spline_lapse(values, x+d) - 2*center + spline_lapse(values, x-d)) / d**2
    return (2*second(h/2) - second(h)) / center
